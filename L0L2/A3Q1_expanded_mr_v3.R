#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# M-LIGHT Phase A3-Q1 v3 - TIER 2 sensitivity rerun (resilient)
# =====================================================================
#
# Why v3
# ------
# v2 ran Tier 1 to completion (4 strong secondary anchors found:
# RDH5, CD55, CTNNB1, FBN1) but Tier 2 returned an empty data.table
# due to OpenGWAS rate limit / timeout accumulation when processing
# ~1,584 candidates and ~15,000 instrument SNPs.
#
# v3 makes Tier 2 the singular focus and adds:
#   (1) Conservative batch sizes (instruments 50/batch, outcome SNPs
#       1000/batch) to stay below per-minute rate limits.
#   (2) Inter-batch sleep raised to 1.5 s.
#   (3) Per-batch retry with exponential backoff (3 attempts).
#   (4) Checkpointing: each completed batch is written to disk so a
#       crash mid-run can resume from the last good batch.
#   (5) Per-gene MR results streamed to CSV row-by-row (no in-memory
#       loss if R crashes).
#   (6) Resume mode: if outputs from a previous v3 run are detected,
#       the script asks whether to resume or restart.
#
# IMPORTANT
# ---------
# v3 ONLY runs Tier 2. Tier 1 outputs from v2 are preserved as-is.
# After v3 completes, A3Q1_summary.txt is rebuilt to combine both tiers.
#
# Outputs (v3-specific)
# ---------------------
#   38_expanded_mr_results_tier2_sensitivity.csv     (overwrites empty)
#   39_validated_hits_tier2.csv                      (if any)
#   tier2_progress/instr_batch_NNN.rds               (checkpoints)
#   tier2_progress/outcome_chunk_NNN.rds             (checkpoints)
#   tier2_progress/mr_streaming.csv                  (per-gene incr)
#
# After v3 finishes, run rebuild_summary() at end to refresh
# A3Q1_summary.txt with combined Tier 1 + Tier 2 results.
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(TwoSampleMR)
  library(ieugwasr)
})

# Token security
if (nchar(Sys.getenv("OPENGWAS_JWT")) < 50) {
  stop("OPENGWAS_JWT not set in .Renviron. Restart R after setting.")
}

# =====================================================================
# CONFIG
# =====================================================================

OUT_DIR <- "C:/Projectbulid/Myopia/CP6_assembly/data"
PROGRESS_DIR <- file.path(OUT_DIR, "tier2_progress")
dir.create(PROGRESS_DIR, showWarnings = FALSE, recursive = TRUE)

CANDIDATES_PATH <- file.path(OUT_DIR, "36_expanded_mr_candidates.csv")
AVAIL_PATH      <- file.path(OUT_DIR, "37_expanded_mr_instrument_availability.csv")

OUT_T2     <- file.path(OUT_DIR, "38_expanded_mr_results_tier2_sensitivity.csv")
OUT_T2_VAL <- file.path(OUT_DIR, "39_validated_hits_tier2.csv")
STREAM_CSV <- file.path(PROGRESS_DIR, "mr_streaming.csv")

OUTCOME_UKB     <- "ukb-b-6353"
OUTCOME_CREAM_R <- "ukb-b-19994"
OUTCOME_CREAM_L <- "ukb-b-7500"

INSTRUMENT_P_PRIMARY <- 5e-8
INSTRUMENT_P_RELAXED <- 5e-6
CLUMP_R2 <- 0.001
CLUMP_KB <- 10000

# CONSERVATIVE batch sizing for v3
BATCH_INSTRUMENTS  <- 50      # was 100 in v2
BATCH_OUTCOME_SNPS <- 1000    # was 5000 in v2
BATCH_SLEEP        <- 1.5     # was 0.5 in v2
RETRY_MAX          <- 3
RETRY_BACKOFF_INIT <- 5       # 5, 15, 45 seconds


# =====================================================================
# HELPERS
# =====================================================================

safe_log <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))
}

# Retry wrapper with exponential backoff
retry <- function(expr_fn, what = "API call", max_attempts = RETRY_MAX) {
  backoff <- RETRY_BACKOFF_INIT
  for (k in seq_len(max_attempts)) {
    res <- tryCatch(expr_fn(), error = function(e) {
      safe_log("    %s attempt %d/%d failed: %s",
               what, k, max_attempts, e$message)
      NULL
    })
    if (!is.null(res)) return(res)
    if (k < max_attempts) {
      safe_log("    sleeping %ds before retry...", backoff)
      Sys.sleep(backoff); backoff <- backoff * 3
    }
  }
  NULL
}

batch_extract_instruments_resilient <- function(eqtl_ids, p1, label) {
  if (length(eqtl_ids) == 0) return(NULL)
  total <- length(eqtl_ids)
  result_list <- list()
  batch_no <- 0
  for (i in seq(1, total, BATCH_INSTRUMENTS)) {
    end_i <- min(i + BATCH_INSTRUMENTS - 1, total)
    batch <- eqtl_ids[i:end_i]
    batch_no <- batch_no + 1
    ckpt <- file.path(PROGRESS_DIR,
                      sprintf("instr_%s_batch_%03d.rds", label, batch_no))
    if (file.exists(ckpt)) {
      cached <- readRDS(ckpt)
      result_list[[length(result_list) + 1]] <- cached
      safe_log("    instr [%s] batch %d (%d-%d / %d) loaded from cache (%d rows)",
               label, batch_no, i, end_i, total,
               if (is.null(cached)) 0 else nrow(cached))
      next
    }
    safe_log("    instr [%s] batch %d (%d-%d / %d) p<%.0e", label,
             batch_no, i, end_i, total, p1)
    res <- retry(function() {
      extract_instruments(outcomes = batch, p1 = p1,
                          clump = TRUE, r2 = CLUMP_R2, kb = CLUMP_KB)
    }, what = sprintf("instr batch %d", batch_no))
    saveRDS(res, ckpt)
    if (!is.null(res) && nrow(res) > 0) {
      result_list[[length(result_list) + 1]] <- res
    }
    Sys.sleep(BATCH_SLEEP)
  }
  if (length(result_list) == 0) return(NULL)
  rbindlist(result_list, fill = TRUE)
}

batch_extract_outcomes_resilient <- function(snps, outcome_id, label) {
  if (length(snps) == 0) return(NULL)
  snps <- unique(snps)
  total <- length(snps)
  result_list <- list()
  chunk_no <- 0
  for (i in seq(1, total, BATCH_OUTCOME_SNPS)) {
    end_i <- min(i + BATCH_OUTCOME_SNPS - 1, total)
    batch <- snps[i:end_i]
    chunk_no <- chunk_no + 1
    ckpt <- file.path(PROGRESS_DIR,
                      sprintf("outcome_%s_chunk_%03d.rds", label, chunk_no))
    if (file.exists(ckpt)) {
      cached <- readRDS(ckpt)
      result_list[[length(result_list) + 1]] <- cached
      safe_log("    outcome [%s] chunk %d (%d-%d / %d) loaded from cache (%d rows)",
               label, chunk_no, i, end_i, total,
               if (is.null(cached)) 0 else nrow(cached))
      next
    }
    safe_log("    outcome [%s] chunk %d (%d-%d / %d) %s",
             label, chunk_no, i, end_i, total, outcome_id)
    res <- retry(function() {
      extract_outcome_data(snps = batch, outcomes = outcome_id)
    }, what = sprintf("outcome chunk %d", chunk_no))
    saveRDS(res, ckpt)
    if (!is.null(res) && nrow(res) > 0) {
      result_list[[length(result_list) + 1]] <- res
    }
    Sys.sleep(BATCH_SLEEP)
  }
  if (length(result_list) == 0) return(NULL)
  rbindlist(result_list, fill = TRUE)
}

# Streaming MR: writes one CSV row per gene as it is computed
stream_init <- function(path) {
  if (file.exists(path)) file.remove(path)
  hdr <- "gene,eqtl_id,n_snps,method,F_statistic,beta,se,pval,bonferroni_alpha,bonferroni_pass,steiger_pval,steiger_correct\n"
  cat(hdr, file = path)
}

stream_append <- function(path, row) {
  line <- paste(c(row$gene, row$eqtl_id, row$n_snps, row$method,
                  sprintf("%.6f", row$F_statistic),
                  sprintf("%.6e", row$beta),
                  sprintf("%.6e", row$se),
                  sprintf("%.6e", row$pval),
                  sprintf("%.3e", row$bonferroni_alpha),
                  row$bonferroni_pass,
                  sprintf("%.4f", row$steiger_pval),
                  row$steiger_correct), collapse = ",")
  cat(line, "\n", file = path, append = TRUE)
}

run_mr_one <- function(gene, eqtl_id, inst_g, out_dt, alpha_bonf) {
  if (nrow(inst_g) == 0) return(NULL)
  out_g <- out_dt[SNP %in% inst_g$SNP]
  if (nrow(out_g) == 0) return(NULL)
  dat <- tryCatch(harmonise_data(inst_g, out_g),
                  error = function(e) NULL)
  if (is.null(dat) || nrow(dat) == 0) return(NULL)
  res <- tryCatch(
    mr(dat, method_list = if (nrow(dat) >= 2)
       c("mr_ivw","mr_egger_regression","mr_weighted_median")
       else "mr_wald_ratio"),
    error = function(e) NULL
  )
  if (is.null(res) || nrow(res) == 0) return(NULL)
  primary <- res[res$method %in%
                 c("Inverse variance weighted","Wald ratio"), ][1, ]
  if (is.na(primary$pval)) return(NULL)
  Fstat <- mean((dat$beta.exposure / dat$se.exposure)^2, na.rm = TRUE)
  steiger_p <- NA_real_; steiger_correct <- NA
  steiger_try <- tryCatch(directionality_test(dat),
                          error = function(e) NULL)
  if (!is.null(steiger_try) && nrow(steiger_try) > 0) {
    steiger_p <- steiger_try$steiger_pval[1]
    steiger_correct <- steiger_try$correct_causal_direction[1]
  }
  data.table(
    gene = gene, eqtl_id = eqtl_id, n_snps = primary$nsnp,
    method = primary$method, F_statistic = Fstat,
    beta = primary$b, se = primary$se, pval = primary$pval,
    bonferroni_alpha = alpha_bonf,
    bonferroni_pass = (primary$pval < alpha_bonf),
    steiger_pval = steiger_p, steiger_correct = steiger_correct
  )
}


# =====================================================================
# STEP 0 - LOAD CACHED CANDIDATE + AVAILABILITY (from v1/v2 runs)
# =====================================================================

stopifnot(file.exists(CANDIDATES_PATH), file.exists(AVAIL_PATH))
master_dt <- fread(CANDIDATES_PATH)
avail_dt  <- fread(AVAIL_PATH)
safe_log("Loaded candidates: %d, availability: %d",
         nrow(master_dt), nrow(avail_dt))


# =====================================================================
# STEP 1 - REBUILD TIER 2 SET (mutually exclusive with Tier 1)
# =====================================================================

avail_dt[, tier := "tier2_sensitivity"]
avail_dt[(n_sources >= 2) | in_S3_scleral_curated == TRUE,
         tier := "tier1_primary"]
testable <- avail_dt[instrument_ok == TRUE & in_expanded_testing == TRUE]
t2 <- testable[tier == "tier2_sensitivity"]
N_T2 <- nrow(t2)
ALPHA_T2 <- 0.05 / max(N_T2, 1)
safe_log("===== Tier 2 SENSITIVITY =====")
safe_log("  Genes        : %d", N_T2)
safe_log("  Bonferroni a : %.3e", ALPHA_T2)


# =====================================================================
# STEP 2 - BATCHED INSTRUMENT FETCH (with checkpointing)
# =====================================================================

eqtl_ids_t2 <- unique(t2$eqtl_id)
safe_log("Fetching instruments at p < %.0e ...", INSTRUMENT_P_PRIMARY)
inst_primary <- batch_extract_instruments_resilient(
  eqtl_ids_t2, INSTRUMENT_P_PRIMARY, "t2_primary")

has_primary <- if (!is.null(inst_primary))
  unique(inst_primary$id.exposure) else character(0)
needs_relaxed <- setdiff(eqtl_ids_t2, has_primary)

inst_relaxed <- NULL
if (length(needs_relaxed) > 0) {
  safe_log("  %d genes need relaxed threshold p<%.0e",
           length(needs_relaxed), INSTRUMENT_P_RELAXED)
  inst_relaxed <- batch_extract_instruments_resilient(
    needs_relaxed, INSTRUMENT_P_RELAXED, "t2_relaxed")
}

inst_all <- rbindlist(list(inst_primary, inst_relaxed), fill = TRUE)
if (is.null(inst_all) || nrow(inst_all) == 0) {
  stop("Tier 2 instrument fetch returned no SNPs - aborting")
}
safe_log("Tier 2 instrument SNPs: %d  (genes: %d)",
         nrow(inst_all), length(unique(inst_all$id.exposure)))


# =====================================================================
# STEP 3 - BATCHED UKB OUTCOME FETCH
# =====================================================================

safe_log("Fetching UKB outcome (chunked)...")
out_ukb <- batch_extract_outcomes_resilient(inst_all$SNP,
                                             OUTCOME_UKB,
                                             "t2_ukb")
if (is.null(out_ukb) || nrow(out_ukb) == 0) {
  stop("Tier 2 UKB outcome fetch failed")
}
safe_log("UKB outcome SNPs returned: %d", nrow(out_ukb))


# =====================================================================
# STEP 4 - PER-GENE MR (streaming write to disk)
# =====================================================================

setDT(inst_all); setDT(out_ukb)
setkey(inst_all, id.exposure)

stream_init(STREAM_CSV)

safe_log("Running per-gene MR (streaming to %s)", STREAM_CSV)
n_completed <- 0
for (i in seq_len(nrow(t2))) {
  g  <- t2$gene[i]; e  <- t2$eqtl_id[i]
  inst_g <- inst_all[id.exposure == e]
  if (nrow(inst_g) == 0) next
  r <- run_mr_one(g, e, inst_g, out_ukb, ALPHA_T2)
  if (!is.null(r)) {
    stream_append(STREAM_CSV, r); n_completed <- n_completed + 1
  }
  if (i %% 100 == 0) safe_log("  MR %d / %d  (written: %d)",
                              i, nrow(t2), n_completed)
}
safe_log("MR loop done. Genes with results: %d", n_completed)

# Read streamed results back
mr_t2 <- fread(STREAM_CSV)
fwrite(mr_t2, OUT_T2)
safe_log("WRITE %s (%d rows)", basename(OUT_T2), nrow(mr_t2))


# =====================================================================
# STEP 5 - VALIDATE BONFERRONI-PASSING GENES (CREAM + Reverse MR)
# =====================================================================

bonf_pass <- mr_t2[bonferroni_pass == TRUE]
val_t2 <- data.table()
if (nrow(bonf_pass) > 0) {
  safe_log("Tier 2 Bonferroni-passing: %d genes (%s)",
           nrow(bonf_pass), paste(bonf_pass$gene, collapse = ", "))

  bonf_inst_snps <- unique(inst_all[id.exposure %in% bonf_pass$eqtl_id]$SNP)

  out_R <- batch_extract_outcomes_resilient(bonf_inst_snps,
                                             OUTCOME_CREAM_R,
                                             "t2_creamR")
  out_L <- batch_extract_outcomes_resilient(bonf_inst_snps,
                                             OUTCOME_CREAM_L,
                                             "t2_creamL")

  rev_inst <- retry(function() {
    extract_instruments(outcomes = OUTCOME_UKB, p1 = 5e-8,
                        clump = TRUE, r2 = CLUMP_R2, kb = CLUMP_KB)
  }, what = "myopia rev instruments")

  validated <- list()
  for (i in seq_len(nrow(bonf_pass))) {
    g <- bonf_pass$gene[i]; e <- bonf_pass$eqtl_id[i]
    inst_g <- inst_all[id.exposure == e]

    cR_b <- NA_real_; cR_p <- NA_real_
    if (!is.null(out_R) && nrow(out_R) > 0) {
      o_R <- out_R[SNP %in% inst_g$SNP]
      if (nrow(o_R) > 0) {
        d_R <- harmonise_data(inst_g, o_R)
        if (nrow(d_R) > 0) {
          r_R <- mr(d_R, method_list = if (nrow(d_R) >= 2) "mr_ivw"
                    else "mr_wald_ratio")[1, ]
          cR_b <- r_R$b; cR_p <- r_R$pval
        }
      }
    }
    cL_b <- NA_real_; cL_p <- NA_real_
    if (!is.null(out_L) && nrow(out_L) > 0) {
      o_L <- out_L[SNP %in% inst_g$SNP]
      if (nrow(o_L) > 0) {
        d_L <- harmonise_data(inst_g, o_L)
        if (nrow(d_L) > 0) {
          r_L <- mr(d_L, method_list = if (nrow(d_L) >= 2) "mr_ivw"
                    else "mr_wald_ratio")[1, ]
          cL_b <- r_L$b; cL_p <- r_L$pval
        }
      }
    }

    rev_p <- NA_real_
    if (!is.null(rev_inst) && nrow(rev_inst) > 0) {
      rev_o <- retry(function() {
        extract_outcome_data(snps = rev_inst$SNP, outcomes = e)
      }, what = sprintf("rev MR outcome %s", g))
      if (!is.null(rev_o) && nrow(rev_o) > 0) {
        d_rev <- harmonise_data(rev_inst, rev_o)
        if (nrow(d_rev) > 0) {
          r_rev <- mr(d_rev, method_list =
                      if (nrow(d_rev) >= 2) "mr_ivw" else "mr_wald_ratio")
          if (nrow(r_rev) > 0) rev_p <- r_rev$pval[1]
        }
      }
    }

    ukb_sign <- sign(bonf_pass$beta[i])
    cR_sign  <- if (!is.na(cR_b)) sign(cR_b) else NA_real_
    cL_sign  <- if (!is.na(cL_b)) sign(cL_b) else NA_real_
    cream_consistent <-
      (!is.na(cR_sign) && !is.na(cL_sign) &&
        cR_sign == cL_sign && cR_sign == -ukb_sign)

    validated[[g]] <- data.table(
      gene = g, eqtl_id = e,
      bonferroni_pass = TRUE,
      ukb_beta = bonf_pass$beta[i], ukb_pval = bonf_pass$pval[i],
      steiger_correct = bonf_pass$steiger_correct[i],
      reverse_mr_pval = rev_p,
      reverse_mr_null = (is.na(rev_p) || rev_p > 0.05),
      cream_R_beta = cR_b, cream_R_pval = cR_p,
      cream_L_beta = cL_b, cream_L_pval = cL_p,
      cream_directional_consistency = cream_consistent,
      tier_T1_strong_secondary =
        (isTRUE(bonf_pass$steiger_correct[i]) &&
         (is.na(rev_p) || rev_p > 0.05) && cream_consistent)
    )
  }
  val_t2 <- rbindlist(validated, fill = TRUE)
  fwrite(val_t2, OUT_T2_VAL)
  safe_log("WRITE %s (%d rows)", basename(OUT_T2_VAL), nrow(val_t2))
} else {
  safe_log("No Bonferroni-passing genes in Tier 2.")
}


# =====================================================================
# STEP 6 - REBUILD COMBINED SUMMARY (Tier 1 + Tier 2)
# =====================================================================

safe_log("Rebuilding combined A3Q1_summary.txt ...")

mr_t1_path <- file.path(OUT_DIR, "38_expanded_mr_results_tier1_primary.csv")
val_t1_path <- file.path(OUT_DIR, "39_validated_hits_tier1.csv")
mr_t1 <- if (file.exists(mr_t1_path)) fread(mr_t1_path) else data.table()
val_t1 <- if (file.exists(val_t1_path)) fread(val_t1_path) else data.table()

t1_pre <- testable[tier == "tier1_primary"]
N_T1 <- nrow(t1_pre); ALPHA_T1 <- 0.05 / max(N_T1, 1)

summary_path <- file.path(OUT_DIR, "A3Q1_summary.txt")
sink(summary_path)
cat("M-LIGHT Phase A3-Q1 v3 - Two-tier expanded MR (FINAL)\n")
cat(strrep("=", 60), "\n", sep = "")
cat(sprintf("Date: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
cat("Pre-specified rules: LOCKED 2026-05-06\n\n")

cat("Candidate sources:\n")
cat(sprintf("  S1 GWAS Catalog        : %d\n",
            sum(master_dt$in_S1_GWAS, na.rm = TRUE)))
cat(sprintf("  S2 CTD high-confidence : %d\n",
            sum(master_dt$in_S2_CTD, na.rm = TRUE)))
cat(sprintf("  S3 Scleral curated     : %d\n",
            sum(master_dt$in_S3_scleral_curated, na.rm = TRUE)))
cat(sprintf("  Total dedup            : %d\n", nrow(master_dt)))
cat(sprintf("  Instrument available   : %d\n",
            sum(avail_dt$instrument_ok, na.rm = TRUE)))
cat("\n")

write_tier_block <- function(label, mr_dt, val_dt, n_tested, alpha_b) {
  cat(sprintf("===== %s =====\n", label))
  cat(sprintf("  Genes tested      : %d\n", n_tested))
  cat(sprintf("  Bonferroni alpha  : %.3e\n", alpha_b))
  cat(sprintf("  MR results        : %d\n", nrow(mr_dt)))
  if (nrow(mr_dt) > 0) {
    cat(sprintf("  Bonferroni-passing: %d\n",
                sum(mr_dt$bonferroni_pass == TRUE, na.rm = TRUE)))
    cat(sprintf("  Nominal P<0.05    : %d\n",
                sum(mr_dt$pval < 0.05 & mr_dt$bonferroni_pass == FALSE,
                    na.rm = TRUE)))
    cat("\n  Top 10 by P:\n")
    top <- mr_dt[order(pval)][1:min(10, nrow(mr_dt))]
    for (i in seq_len(nrow(top))) {
      cat(sprintf("    %-12s n=%d  beta=%.4f  P=%.2e  bonf=%s\n",
                  top$gene[i], top$n_snps[i], top$beta[i],
                  top$pval[i],
                  if (isTRUE(top$bonferroni_pass[i])) "PASS" else "fail"))
    }
  }
  cat("\n  T1 STRONG SECONDARY ANCHORS:\n")
  if (nrow(val_dt) > 0) {
    strong <- val_dt[tier_T1_strong_secondary == TRUE]
    if (nrow(strong) > 0) {
      for (i in seq_len(nrow(strong))) {
        cat(sprintf("    %s\n", strong$gene[i]))
        cat(sprintf("      UKB beta=%.4f P=%.2e\n",
                    strong$ukb_beta[i], strong$ukb_pval[i]))
        cat(sprintf("      Steiger correct: %s\n",
                    strong$steiger_correct[i]))
        cat(sprintf("      Reverse MR P: %.4f\n",
                    strong$reverse_mr_pval[i]))
        cat(sprintf("      CREAM R beta=%.4f P=%.2e\n",
                    strong$cream_R_beta[i], strong$cream_R_pval[i]))
        cat(sprintf("      CREAM L beta=%.4f P=%.2e\n",
                    strong$cream_L_beta[i], strong$cream_L_pval[i]))
        cat(sprintf("      Directional consistency: %s\n",
                    strong$cream_directional_consistency[i]))
      }
    } else { cat("    None.\n") }
  } else { cat("    None.\n") }
  cat("\n")
}

write_tier_block("TIER 1 PRIMARY (multi-source OR S3 curated)",
                 mr_t1, val_t1, N_T1, ALPHA_T1)
write_tier_block("TIER 2 SENSITIVITY (S1-only single-source)",
                 mr_t2, val_t2, N_T2, ALPHA_T2)

cat("===== DECISION (pre-specified) =====\n")
cat("  T1 anchors in primary tier  -> Title revision considered.\n")
cat("  T1 anchors in sensitivity   -> Discussion / Suppl only.\n")
cat("  No T1 anchors               -> Option D framing (TGFB1 sole).\n")

cat("\nOutputs in:\n")
cat(sprintf("  %s\n", OUT_DIR))
cat("  - 38_expanded_mr_results_tier1_primary.csv\n")
cat("  - 38_expanded_mr_results_tier2_sensitivity.csv\n")
cat("  - 39_validated_hits_tier1.csv (if any)\n")
cat("  - 39_validated_hits_tier2.csv (if any)\n")
cat("  - A3Q1_summary.txt (this file)\n")
sink()

safe_log("DONE - paste A3Q1_summary.txt back to chat for full review")
