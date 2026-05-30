#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# M-LIGHT Phase A3-Q1 v2 - Expanded MR (BATCHED + TWO-TIER framework)
# =====================================================================
#
# Supersedes A3Q1_expanded_mr.R (v1) which had a critical performance
# bottleneck: per-gene sequential extract_outcome_data() calls scaled
# to ~8 hours for 1,701 candidates. This v2 implements:
#
#  1. Reuses existing 36_..candidates.csv + 37_..availability.csv
#     (skips STEP 1, STEP 2 if both already exist on disk)
#  2. Two-tier framework for separate Bonferroni families:
#       Tier 1 PRIMARY:    multi-source (n_sources >= 2) OR S3 curated
#                          (~150-300 candidates expected)
#       Tier 2 SENSITIVITY: GWAS Catalog single-source MAPPED genes only
#                          (the larger, noisier panel, ~1,400 candidates)
#  3. Batched API calls: extract_instruments() and extract_outcome_data()
#     accept multiple outcomes / many SNPs in a single request, reducing
#     N_GENES API roundtrips to O(N_GENES / chunk_size).
#  4. Token security: reads OPENGWAS_JWT from .Renviron only;
#     no hard-coded secrets in this file.
#
# Pre-specified rules (unchanged from v1, still LOCKED 2026-05-06)
# ----------------------------------------------------------------
# Tier 1 and Tier 2 each receive their own Bonferroni correction:
#   alpha_T1 = 0.05 / N_TESTED_TIER1
#   alpha_T2 = 0.05 / N_TESTED_TIER2
#
# Interpretation tiers (per panel):
#   T1 STRONG SECONDARY ANCHOR: Bonferroni-passing AND Steiger correct
#     AND reverse MR null AND CREAM directional consistency
#   T2 MR-supported, not colocalization-supported (when applicable)
#   T3 SUGGESTIVE: nominal P < 0.05 only (excluded from main claims)
#   T4 GENETICALLY UNTESTED: no usable cis-eQTL instrument
#
# Outputs
# -------
#   38_expanded_mr_results_tier1_primary.csv
#   38_expanded_mr_results_tier2_sensitivity.csv
#   39_validated_hits_tier1.csv  (only if Bonf-passing genes exist)
#   39_validated_hits_tier2.csv
#   A3Q1_summary.txt
#
# Security
# --------
# Set OPENGWAS_JWT in .Renviron, NOT in this script:
#   usethis::edit_r_environ()
#   add line:  OPENGWAS_JWT=eyJ...your_token...
#   then restart R session.
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(TwoSampleMR)
  library(ieugwasr)
})

# ---- Token security check (no hard-coded JWT in this script) ----
if (nchar(Sys.getenv("OPENGWAS_JWT")) < 50) {
  stop(paste0(
    "OPENGWAS_JWT not set or invalid.\n",
    "Add this line to your .Renviron (no quotes, no spaces):\n",
    "  OPENGWAS_JWT=eyJ0eXAi...your_full_token...\n",
    "Then restart R session and verify with:\n",
    "  ieugwasr::user()\n"
  ))
}

# =====================================================================
# CONFIG
# =====================================================================

OUT_DIR <- "C:/Projectbulid/Myopia/CP6_assembly/data"

CANDIDATES_PATH <- file.path(OUT_DIR, "36_expanded_mr_candidates.csv")
AVAIL_PATH      <- file.path(OUT_DIR, "37_expanded_mr_instrument_availability.csv")

# UKB self-reported myopia (primary outcome)
OUTCOME_UKB     <- "ukb-b-6353"
# CREAM dual-eye spherical equivalent (validation)
OUTCOME_CREAM_R <- "ukb-b-19994"
OUTCOME_CREAM_L <- "ukb-b-7500"

INSTRUMENT_P_PRIMARY <- 5e-8
INSTRUMENT_P_RELAXED <- 5e-6
CLUMP_R2 <- 0.001
CLUMP_KB <- 10000

EIGHT_GENE_PANEL <- c("TGFB1","LATS2","HIF1A","COMT",
                     "CHRM3","ADRA2A","LOX","VEGFA")
HIPPO_8GENE      <- c("LATS1","LATS2","YAP1","WWTR1",
                     "TEAD1","TEAD2","TEAD3","TEAD4")

BATCH_INSTRUMENTS <- 100  # max outcomes per extract_instruments batch
BATCH_OUTCOME_SNPS <- 5000  # max SNPs per extract_outcome_data batch
BATCH_SLEEP <- 0.5  # seconds between batches

# =====================================================================
# HELPERS
# =====================================================================

safe_log <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))
}

batch_extract_instruments <- function(eqtl_ids, p1) {
  if (length(eqtl_ids) == 0) return(NULL)
  result_list <- list()
  total <- length(eqtl_ids)
  for (i in seq(1, total, BATCH_INSTRUMENTS)) {
    end_i <- min(i + BATCH_INSTRUMENTS - 1, total)
    batch <- eqtl_ids[i:end_i]
    safe_log("    instr batch %d-%d / %d (p<%.0e)", i, end_i, total, p1)
    res <- tryCatch(
      extract_instruments(outcomes = batch, p1 = p1,
                          clump = TRUE, r2 = CLUMP_R2, kb = CLUMP_KB),
      error = function(e) {
        safe_log("    batch error: %s", e$message); NULL
      }
    )
    if (!is.null(res) && nrow(res) > 0) {
      result_list[[length(result_list) + 1]] <- res
    }
    Sys.sleep(BATCH_SLEEP)
  }
  if (length(result_list) == 0) return(NULL)
  rbindlist(result_list, fill = TRUE)
}

batch_extract_outcomes <- function(snps, outcome_id) {
  if (length(snps) == 0) return(NULL)
  snps <- unique(snps)
  result_list <- list()
  total <- length(snps)
  for (i in seq(1, total, BATCH_OUTCOME_SNPS)) {
    end_i <- min(i + BATCH_OUTCOME_SNPS - 1, total)
    batch <- snps[i:end_i]
    safe_log("    outcome batch %d-%d / %d (%s)", i, end_i, total, outcome_id)
    res <- tryCatch(
      extract_outcome_data(snps = batch, outcomes = outcome_id),
      error = function(e) {
        safe_log("    outcome batch error: %s", e$message); NULL
      }
    )
    if (!is.null(res) && nrow(res) > 0) {
      result_list[[length(result_list) + 1]] <- res
    }
    Sys.sleep(BATCH_SLEEP)
  }
  if (length(result_list) == 0) return(NULL)
  rbindlist(result_list, fill = TRUE)
}

# Run MR for one (gene, eqtl_id) pair given pre-fetched instrument and
# outcome data (BOTH already in memory). Returns a 1-row data.table.
run_mr_one <- function(gene, eqtl_id, inst_g, out_dt, alpha_bonf) {
  if (nrow(inst_g) == 0) return(NULL)
  out_g <- out_dt[SNP %in% inst_g$SNP]
  if (nrow(out_g) == 0) return(NULL)

  dat <- tryCatch(harmonise_data(inst_g, out_g),
                  error = function(e) NULL)
  if (is.null(dat) || nrow(dat) == 0) return(NULL)

  # MR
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

  # F-statistic (mean over SNPs)
  Fstat <- mean((dat$beta.exposure / dat$se.exposure)^2, na.rm = TRUE)

  # Steiger directionality
  steiger_p <- NA_real_
  steiger_correct <- NA
  steiger_try <- tryCatch(directionality_test(dat),
                          error = function(e) NULL)
  if (!is.null(steiger_try) && nrow(steiger_try) > 0) {
    steiger_p <- steiger_try$steiger_pval[1]
    steiger_correct <- steiger_try$correct_causal_direction[1]
  }

  data.table(
    gene = gene, eqtl_id = eqtl_id,
    n_snps = primary$nsnp,
    method = primary$method,
    F_statistic = Fstat,
    beta = primary$b, se = primary$se, pval = primary$pval,
    bonferroni_alpha = alpha_bonf,
    bonferroni_pass = (primary$pval < alpha_bonf),
    steiger_pval = steiger_p,
    steiger_correct = steiger_correct
  )
}

# =====================================================================
# STEP 0 - LOAD CACHED CANDIDATE + INSTRUMENT AVAILABILITY
# =====================================================================

if (!file.exists(CANDIDATES_PATH))
  stop(sprintf("Missing: %s. Run v1 STEP 1 first.", CANDIDATES_PATH))
if (!file.exists(AVAIL_PATH))
  stop(sprintf("Missing: %s. Run v1 STEP 2 first.", AVAIL_PATH))

master_dt <- fread(CANDIDATES_PATH)
avail_dt  <- fread(AVAIL_PATH)

safe_log("Loaded master candidates: %d genes", nrow(master_dt))
safe_log("Loaded availability:      %d rows (instrument_ok=%d)",
         nrow(avail_dt), sum(avail_dt$instrument_ok, na.rm = TRUE))

# =====================================================================
# STEP 1 - TIER ASSIGNMENT
# =====================================================================

# Tier 1 PRIMARY: high-confidence
#   (n_sources >= 2) OR S3 scleral curated
# Tier 2 SENSITIVITY: instrument_ok genes NOT in Tier 1
# (So Tier 1 and Tier 2 are mutually exclusive --> separate Bonferroni
#  families with no double counting.)

avail_dt[, tier := "tier2_sensitivity"]
avail_dt[(n_sources >= 2) | in_S3_scleral_curated == TRUE,
         tier := "tier1_primary"]

# Restrict to (a) instrument-OK and (b) in_expanded_testing (excludes
# previously tested 8-gene + Hippo set per pre-specified plan)
testable <- avail_dt[instrument_ok == TRUE & in_expanded_testing == TRUE]

t1 <- testable[tier == "tier1_primary"]
t2 <- testable[tier == "tier2_sensitivity"]

N_T1 <- nrow(t1); N_T2 <- nrow(t2)
ALPHA_T1 <- 0.05 / max(N_T1, 1)
ALPHA_T2 <- 0.05 / max(N_T2, 1)

safe_log("===== Tier assignment =====")
safe_log("  Tier 1 (primary)    : %d genes  Bonferroni alpha = %.3e",
         N_T1, ALPHA_T1)
safe_log("  Tier 2 (sensitivity): %d genes  Bonferroni alpha = %.3e",
         N_T2, ALPHA_T2)

if (N_T1 == 0)
  stop("Tier 1 empty - check tier filter logic.")

# =====================================================================
# STEP 2 - BATCHED INSTRUMENT FETCH (per tier)
# =====================================================================
# Strategy: fetch at primary p < 5e-8 first; for genes with no SNPs,
# retry at relaxed 5e-6. Combine.

run_tier_mr <- function(tier_dt, alpha_bonf, label) {
  safe_log("===== %s : N=%d =====", toupper(label), nrow(tier_dt))

  eqtl_ids <- unique(tier_dt$eqtl_id)
  safe_log("  fetching instruments at p < %.0e (batched)...",
           INSTRUMENT_P_PRIMARY)
  inst_primary <- batch_extract_instruments(eqtl_ids,
                                            p1 = INSTRUMENT_P_PRIMARY)

  has_primary <- if (!is.null(inst_primary))
    unique(inst_primary$id.exposure) else character(0)
  needs_relaxed <- setdiff(eqtl_ids, has_primary)

  inst_relaxed <- NULL
  if (length(needs_relaxed) > 0) {
    safe_log("  %d genes lack p<5e-8 SNPs; retrying at p<5e-6...",
             length(needs_relaxed))
    inst_relaxed <- batch_extract_instruments(needs_relaxed,
                                              p1 = INSTRUMENT_P_RELAXED)
  }

  inst_all <- rbindlist(list(inst_primary, inst_relaxed), fill = TRUE)
  if (is.null(inst_all) || nrow(inst_all) == 0) {
    safe_log("  WARNING: no instruments fetched in this tier")
    return(list(mr_dt = data.table(), inst_all = data.table()))
  }
  safe_log("  total instrument SNPs collected: %d  (genes covered: %d)",
           nrow(inst_all), length(unique(inst_all$id.exposure)))

  # ---- Batched outcome fetch (primary outcome: UKB myopia) ----
  safe_log("  fetching UKB outcome data (batched)...")
  out_ukb <- batch_extract_outcomes(inst_all$SNP, OUTCOME_UKB)
  if (is.null(out_ukb) || nrow(out_ukb) == 0) {
    safe_log("  WARNING: no outcome data fetched")
    return(list(mr_dt = data.table(), inst_all = inst_all))
  }
  safe_log("  outcome SNPs returned: %d", nrow(out_ukb))

  # ---- Per-gene local MR (no API calls in this loop) ----
  safe_log("  running per-gene MR (local computation)...")
  setDT(inst_all); setDT(out_ukb)
  setkey(inst_all, id.exposure)

  results_list <- list()
  for (i in seq_len(nrow(tier_dt))) {
    g  <- tier_dt$gene[i]
    e  <- tier_dt$eqtl_id[i]
    inst_g <- inst_all[id.exposure == e]
    if (nrow(inst_g) == 0) next

    r <- run_mr_one(g, e, inst_g, out_ukb, alpha_bonf)
    if (!is.null(r)) results_list[[length(results_list) + 1]] <- r

    if (i %% 50 == 0)
      safe_log("    MR completed: %d / %d", i, nrow(tier_dt))
  }
  mr_dt <- if (length(results_list) > 0)
    rbindlist(results_list, fill = TRUE) else data.table()

  list(mr_dt = mr_dt, inst_all = inst_all, out_ukb = out_ukb)
}

# ---- Run Tier 1 ----
t1_run <- run_tier_mr(t1, ALPHA_T1, "Tier 1 primary")
mr_t1  <- t1_run$mr_dt
fwrite(mr_t1, file.path(OUT_DIR, "38_expanded_mr_results_tier1_primary.csv"))
safe_log("WRITE 38_expanded_mr_results_tier1_primary.csv (%d rows)", nrow(mr_t1))

# ---- Run Tier 2 ----
t2_run <- run_tier_mr(t2, ALPHA_T2, "Tier 2 sensitivity")
mr_t2  <- t2_run$mr_dt
fwrite(mr_t2, file.path(OUT_DIR, "38_expanded_mr_results_tier2_sensitivity.csv"))
safe_log("WRITE 38_expanded_mr_results_tier2_sensitivity.csv (%d rows)", nrow(mr_t2))


# =====================================================================
# STEP 3 - VALIDATE BONFERRONI-PASSING GENES (CREAM + Reverse MR)
# =====================================================================

validate_tier <- function(mr_dt, tier_run, alpha_bonf, label) {
  bonf_pass <- mr_dt[bonferroni_pass == TRUE]
  if (nrow(bonf_pass) == 0) {
    safe_log("%s: No Bonferroni-passing genes.", label)
    return(data.table())
  }
  safe_log("%s: Bonferroni-passing (%d): %s", label, nrow(bonf_pass),
           paste(bonf_pass$gene, collapse = ", "))

  inst_all <- tier_run$inst_all
  bonf_inst_snps <- inst_all[id.exposure %in% bonf_pass$eqtl_id]$SNP

  safe_log("%s: fetching CREAM R outcome (batched)...", label)
  out_R <- batch_extract_outcomes(bonf_inst_snps, OUTCOME_CREAM_R)
  safe_log("%s: fetching CREAM L outcome (batched)...", label)
  out_L <- batch_extract_outcomes(bonf_inst_snps, OUTCOME_CREAM_L)

  # Reverse MR: extract UKB myopia instruments (one batch, shared)
  safe_log("%s: fetching myopia genome-wide instruments for reverse MR...", label)
  rev_inst <- tryCatch(
    extract_instruments(outcomes = OUTCOME_UKB, p1 = 5e-8,
                        clump = TRUE, r2 = CLUMP_R2, kb = CLUMP_KB),
    error = function(e) NULL
  )
  rev_out <- NULL
  if (!is.null(rev_inst) && nrow(rev_inst) > 0) {
    safe_log("%s: fetching reverse outcome (batched)...", label)
    rev_out <- batch_extract_outcomes(rev_inst$SNP, bonf_pass$eqtl_id[1])
    # Note: for full multi-gene reverse MR we'd batch outcome IDs too.
    # For simplicity here we run per-gene reverse below.
  }

  validated <- list()
  for (i in seq_len(nrow(bonf_pass))) {
    g <- bonf_pass$gene[i]; e <- bonf_pass$eqtl_id[i]
    inst_g <- inst_all[id.exposure == e]

    # CREAM R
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
    # CREAM L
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

    # Reverse MR (per-gene, since outcomes differ)
    rev_p <- NA_real_
    if (!is.null(rev_inst) && nrow(rev_inst) > 0) {
      rev_o <- tryCatch(
        extract_outcome_data(snps = rev_inst$SNP, outcomes = e),
        error = function(ee) NULL
      )
      if (!is.null(rev_o) && nrow(rev_o) > 0) {
        d_rev <- harmonise_data(rev_inst, rev_o)
        if (nrow(d_rev) > 0) {
          r_rev <- mr(d_rev, method_list =
                      if (nrow(d_rev) >= 2) "mr_ivw" else "mr_wald_ratio")
          if (nrow(r_rev) > 0) rev_p <- r_rev$pval[1]
        }
      }
      Sys.sleep(BATCH_SLEEP)
    }

    # Directional consistency:
    # UKB: binary myopia (1 = myopia). Protective => beta < 0.
    # CREAM: spherical equivalent. More positive = less myopic.
    #  Consistent protection => CREAM beta > 0  (opposite sign of UKB).
    ukb_sign <- sign(bonf_pass$beta[i])
    cR_sign <- if (!is.na(cR_b)) sign(cR_b) else NA_real_
    cL_sign <- if (!is.na(cL_b)) sign(cL_b) else NA_real_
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
  rbindlist(validated, fill = TRUE)
}

val_t1 <- validate_tier(mr_t1, t1_run, ALPHA_T1, "Tier 1")
if (nrow(val_t1) > 0)
  fwrite(val_t1, file.path(OUT_DIR, "39_validated_hits_tier1.csv"))

val_t2 <- validate_tier(mr_t2, t2_run, ALPHA_T2, "Tier 2")
if (nrow(val_t2) > 0)
  fwrite(val_t2, file.path(OUT_DIR, "39_validated_hits_tier2.csv"))


# =====================================================================
# SUMMARY
# =====================================================================

summary_path <- file.path(OUT_DIR, "A3Q1_summary.txt")
sink(summary_path)
cat("M-LIGHT Phase A3-Q1 v2 - Two-tier expanded MR summary\n")
cat(strrep("=", 60), "\n", sep = "")
cat(sprintf("Date: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
cat("Pre-specified rules: LOCKED 2026-05-06 (unchanged)\n\n")

cat("Candidate sources:\n")
cat(sprintf("  S1 GWAS Catalog        : %d\n",
            sum(master_dt$in_S1_GWAS, na.rm = TRUE)))
cat(sprintf("  S2 CTD high-confidence : %d\n",
            sum(master_dt$in_S2_CTD, na.rm = TRUE)))
cat(sprintf("  S3 Scleral curated     : %d\n",
            sum(master_dt$in_S3_scleral_curated, na.rm = TRUE)))
cat(sprintf("  Total dedup            : %d\n", nrow(master_dt)))
cat(sprintf("  Previously tested      : %d (excluded from new tests)\n",
            sum(master_dt$previously_tested_8gene_panel |
                master_dt$previously_tested_hippo_8gene)))
cat(sprintf("  Instrument available   : %d\n",
            sum(avail_dt$instrument_ok, na.rm = TRUE)))
cat("\n")

cat("===== TIER 1 PRIMARY (multi-source OR S3 curated) =====\n")
cat(sprintf("  Genes tested      : %d\n", N_T1))
cat(sprintf("  Bonferroni alpha  : %.3e\n", ALPHA_T1))
cat(sprintf("  MR results obtained: %d\n", nrow(mr_t1)))
if (nrow(mr_t1) > 0) {
  cat(sprintf("  Bonferroni-passing: %d\n",
              sum(mr_t1$bonferroni_pass, na.rm = TRUE)))
  cat(sprintf("  Nominal P<0.05    : %d\n",
              sum(mr_t1$pval < 0.05 & !mr_t1$bonferroni_pass,
                  na.rm = TRUE)))
  cat("\n  Top 10 by P-value:\n")
  top1 <- mr_t1[order(pval)][1:min(10, nrow(mr_t1))]
  for (i in seq_len(nrow(top1))) {
    cat(sprintf("    %-12s n=%d  beta=%.4f  P=%.2e  bonf=%s\n",
                top1$gene[i], top1$n_snps[i], top1$beta[i],
                top1$pval[i],
                if (isTRUE(top1$bonferroni_pass[i])) "PASS" else "fail"))
  }
}
cat("\n  T1 STRONG SECONDARY ANCHORS (validated):\n")
if (nrow(val_t1) > 0) {
  t1_strong <- val_t1[tier_T1_strong_secondary == TRUE]
  if (nrow(t1_strong) > 0) {
    for (i in seq_len(nrow(t1_strong))) {
      cat(sprintf("    %s\n", t1_strong$gene[i]))
      cat(sprintf("      UKB beta=%.4f P=%.2e\n",
                  t1_strong$ukb_beta[i], t1_strong$ukb_pval[i]))
      cat(sprintf("      Steiger correct: %s\n",
                  t1_strong$steiger_correct[i]))
      cat(sprintf("      Reverse MR P: %.4f\n",
                  t1_strong$reverse_mr_pval[i]))
      cat(sprintf("      CREAM R beta=%.4f P=%.2e\n",
                  t1_strong$cream_R_beta[i], t1_strong$cream_R_pval[i]))
      cat(sprintf("      CREAM L beta=%.4f P=%.2e\n",
                  t1_strong$cream_L_beta[i], t1_strong$cream_L_pval[i]))
      cat(sprintf("      Directional consistency: %s\n",
                  t1_strong$cream_directional_consistency[i]))
    }
  } else { cat("    None.\n") }
} else { cat("    None.\n") }

cat("\n===== TIER 2 SENSITIVITY (S1-only mapped genes) =====\n")
cat(sprintf("  Genes tested      : %d\n", N_T2))
cat(sprintf("  Bonferroni alpha  : %.3e\n", ALPHA_T2))
cat(sprintf("  MR results obtained: %d\n", nrow(mr_t2)))
if (nrow(mr_t2) > 0) {
  cat(sprintf("  Bonferroni-passing: %d\n",
              sum(mr_t2$bonferroni_pass, na.rm = TRUE)))
  cat(sprintf("  Nominal P<0.05    : %d\n",
              sum(mr_t2$pval < 0.05 & !mr_t2$bonferroni_pass,
                  na.rm = TRUE)))
  cat("\n  Top 10 by P-value:\n")
  top2 <- mr_t2[order(pval)][1:min(10, nrow(mr_t2))]
  for (i in seq_len(nrow(top2))) {
    cat(sprintf("    %-12s n=%d  beta=%.4f  P=%.2e  bonf=%s\n",
                top2$gene[i], top2$n_snps[i], top2$beta[i],
                top2$pval[i],
                if (isTRUE(top2$bonferroni_pass[i])) "PASS" else "fail"))
  }
}
cat("\n  T1 STRONG SECONDARY ANCHORS (validated):\n")
if (nrow(val_t2) > 0) {
  t2_strong <- val_t2[tier_T1_strong_secondary == TRUE]
  if (nrow(t2_strong) > 0) {
    for (i in seq_len(nrow(t2_strong))) {
      cat(sprintf("    %s\n", t2_strong$gene[i]))
      cat(sprintf("      UKB beta=%.4f P=%.2e\n",
                  t2_strong$ukb_beta[i], t2_strong$ukb_pval[i]))
      cat(sprintf("      Steiger correct: %s\n",
                  t2_strong$steiger_correct[i]))
      cat(sprintf("      Reverse MR P: %.4f\n",
                  t2_strong$reverse_mr_pval[i]))
      cat(sprintf("      CREAM R beta=%.4f P=%.2e\n",
                  t2_strong$cream_R_beta[i], t2_strong$cream_R_pval[i]))
      cat(sprintf("      CREAM L beta=%.4f P=%.2e\n",
                  t2_strong$cream_L_beta[i], t2_strong$cream_L_pval[i]))
      cat(sprintf("      Directional consistency: %s\n",
                  t2_strong$cream_directional_consistency[i]))
    }
  } else { cat("    None.\n") }
} else { cat("    None.\n") }

cat("\n===== DECISION (pre-specified) =====\n")
cat("  T1 anchors found in primary tier  -> Title revision considered.\n")
cat("  T1 anchors found in sensitivity    -> Discussion / Suppl only.\n")
cat("  No T1 anchors                      -> Option D framing (TGFB1 sole).\n")
cat("\nOutputs in:\n")
cat(sprintf("  %s\n", OUT_DIR))
cat("  - 38_expanded_mr_results_tier1_primary.csv\n")
cat("  - 38_expanded_mr_results_tier2_sensitivity.csv\n")
cat("  - 39_validated_hits_tier1.csv (if any)\n")
cat("  - 39_validated_hits_tier2.csv (if any)\n")
cat("  - A3Q1_summary.txt (this file)\n")
sink()

safe_log("DONE - paste A3Q1_summary.txt back to chat")
