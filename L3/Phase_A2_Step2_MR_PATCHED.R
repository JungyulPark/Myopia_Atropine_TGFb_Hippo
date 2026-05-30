#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# M-LIGHT Phase A2 - Step 2 PATCHED: MR Execution (GTEx v8 input)
# =====================================================================
# Patched for GTEx v8 column conventions (vs original eQTL Catalogue):
#   slope            -> beta
#   slope_se         -> se
#   pval_nominal     -> pvalue
#   variant_id       -> chr_pos_ref_alt_b38 ; rsid lookup via dbsnp
#                       fallback (LDlinkR or ieugwasr::variants_to_rsid)
#
# 5 surviving genes from Phase A2 Step 1 v4b:
#   TEAD2  (Group A, Hippo)            primary fibroblast
#   DRD1   (Group E, Dopamine)         primary brain_putamen / brain_caudate
#   DRD2   (Group E, Dopamine)         primary brain_putamen / brain_caudate
#   SLC6A3 (Group E, Dopamine)         primary brain_substantia_nigra
#   CHRM4  (Group F, Muscarinic)       primary fibroblast
#
# Per-pathway Bonferroni (locked):
#   Hippo  (A+B): alpha = 0.05/13 = 3.85e-3
#   TGFb   (C)  : alpha = 0.05/7  = 7.14e-3
#   Wnt    (D)  : alpha = 0.05/6  = 8.33e-3
#   Dopa   (E)  : alpha = 0.05/7  = 7.14e-3
#   M_rec  (F)  : alpha = 0.05/4  = 1.25e-2
#
# Output:
#   57_phaseA2_MR_results.csv
#   58_phaseA2_anchors_summary.csv
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
  library(ieugwasr)
})

ROOT      <- "C:/Projectbulid/Myopia/CP6_assembly"
DATA_DIR  <- file.path(ROOT, "data")
PHASE_DIR <- file.path(ROOT, "phase_A2")
RAW_DIR   <- file.path(PHASE_DIR, "56_raw_associations_v2")

INST_PATH    <- file.path(PHASE_DIR, "56_phaseA2_instruments_v2.csv")
ENSG_PATH    <- file.path(DATA_DIR, "gene_to_ensg.csv")
OUT_RESULTS  <- file.path(PHASE_DIR, "57_phaseA2_MR_results.csv")
OUT_ANCHORS  <- file.path(PHASE_DIR, "58_phaseA2_anchors_summary.csv")

stopifnot(file.exists(INST_PATH), file.exists(ENSG_PATH))
inst     <- fread(INST_PATH)
ensg_map <- fread(ENSG_PATH)

UKB_OUTCOME_ID <- "ukb-b-6353"

PATHWAY_ALPHA <- list(
  "Hippo"      = 0.05 / 13,
  "TGFb"       = 0.05 / 7,
  "Wnt"        = 0.05 / 6,
  "Dopamine"   = 0.05 / 7,
  "Muscarinic" = 0.05 / 4
)
GROUP_TO_PATHWAY <- c(
  "A" = "Hippo", "B" = "Hippo",
  "C" = "TGFb", "D" = "Wnt",
  "E" = "Dopamine", "F" = "Muscarinic"
)


# =====================================================================
# Helper: load GTEx-format raw and standardize columns
# =====================================================================

load_raw_gtex <- function(gene, role, qtd) {
  raw_path <- file.path(RAW_DIR,
    sprintf("%s_%s_%s.csv.gz", gene, role, qtd))
  if (!file.exists(raw_path)) return(NULL)
  d <- fread(raw_path)
  if (nrow(d) == 0) return(NULL)
  setDT(d)

  # Standardize GTEx -> common
  setnames(d,
    old = c("slope", "slope_se", "pval_nominal"),
    new = c("beta", "se", "pvalue"),
    skip_absent = TRUE
  )

  # Parse variant_id "chr19_41330323_C_T_b38" into chr / pos / ref / alt
  if ("variant_id" %in% names(d) && !"chr" %in% names(d)) {
    parts <- strsplit(d$variant_id, "_", fixed = TRUE)
    d[, chr := sapply(parts, `[`, 1)]
    d[, pos := as.integer(sapply(parts, `[`, 2))]
    d[, ref := sapply(parts, `[`, 3)]
    d[, alt := sapply(parts, `[`, 4)]
  }
  d
}


# =====================================================================
# Helper: variant_id -> rsid lookup (GTEx variant_id has no rsid)
# =====================================================================
# Use ieugwasr::variants_to_rsid (calls OpenGWAS variant lookup) or
# fall back to keeping the chr_pos format and matching outcome by chr+pos
# In TwoSampleMR, extract_outcome_data needs rsids. So we batch-resolve
# rsids via PhenoScanner / OpenGWAS variant API.

resolve_rsids <- function(variant_ids) {
  # Strip _b38 suffix and convert chr_pos_ref_alt -> chrN:pos
  parts <- strsplit(variant_ids, "_", fixed = TRUE)
  chrpos <- sapply(parts, function(p)
    sprintf("%s:%s", sub("^chr", "", p[1]), p[2]))

  # Try ieugwasr::variants_to_rsid (batch supports up to 100)
  rsids <- tryCatch({
    res <- ieugwasr::variants_to_rsid(chrpos)
    if (is.data.frame(res)) {
      out <- rep(NA_character_, length(chrpos))
      for (i in seq_along(chrpos)) {
        hit <- res$rsid[res$query == chrpos[i]]
        if (length(hit) > 0 && !is.na(hit[1])) out[i] <- hit[1]
      }
      out
    } else {
      rep(NA_character_, length(chrpos))
    }
  }, error = function(e) {
    cat(sprintf("    rsid lookup failed: %s\n", conditionMessage(e)))
    rep(NA_character_, length(chrpos))
  })
  rsids
}


# =====================================================================
# Helper: prep exposure for TwoSampleMR
# =====================================================================

prep_exposure <- function(snp_df, gene, ensg) {
  setDT(snp_df)
  needed <- c("beta", "se", "pvalue", "variant_id")
  if (!all(needed %in% names(snp_df))) return(NULL)
  snp_df <- snp_df[!is.na(beta) & !is.na(se) & se > 0]
  if (nrow(snp_df) == 0) return(NULL)

  # F filter (re-apply at exposure level)
  snp_df[, F_stat := (beta / se)^2]
  snp_df <- snp_df[F_stat >= 10]
  if (nrow(snp_df) == 0) return(NULL)

  # rsid resolution
  cat(sprintf("    resolving %d variant_ids to rsids... ", nrow(snp_df)))
  rsids <- resolve_rsids(snp_df$variant_id)
  snp_df[, rsid := rsids]
  cat(sprintf("%d resolved\n", sum(!is.na(rsids))))

  snp_df <- snp_df[!is.na(rsid)]
  if (nrow(snp_df) == 0) {
    cat("    all rsid lookups failed\n")
    return(NULL)
  }

  # Effect/other allele
  if (!all(c("alt", "ref") %in% names(snp_df))) return(NULL)

  data.frame(
    SNP            = snp_df$rsid,
    beta.exposure  = snp_df$beta,
    se.exposure    = snp_df$se,
    pval.exposure  = snp_df$pvalue,
    effect_allele.exposure = snp_df$alt,
    other_allele.exposure  = snp_df$ref,
    eaf.exposure   = if ("maf" %in% names(snp_df)) snp_df$maf else NA_real_,
    exposure       = sprintf("%s_eQTL", gene),
    id.exposure    = sprintf("%s_%s", gene, ensg)
  )
}


# =====================================================================
# Helper: harmonise + MR battery
# =====================================================================

fetch_outcome_and_harmonise <- function(exp_df) {
  if (nrow(exp_df) == 0) return(NULL)
  out_df <- tryCatch({
    extract_outcome_data(snps = exp_df$SNP, outcomes = UKB_OUTCOME_ID,
                         proxies = TRUE, rsq = 0.8)
  }, error = function(e) NULL)
  if (is.null(out_df) || nrow(out_df) == 0) return(NULL)
  harm <- tryCatch(harmonise_data(exposure_dat = exp_df,
                                  outcome_dat = out_df, action = 2),
                   error = function(e) NULL)
  if (is.null(harm) || nrow(harm) == 0) return(NULL)
  harm
}

run_mr_battery <- function(harm_df) {
  res <- list(
    n_SNPs = nrow(harm_df), method = NA_character_,
    beta_main = NA_real_, se_main = NA_real_, p_main = NA_real_,
    beta_egger = NA_real_, p_egger = NA_real_, p_intercept = NA_real_,
    beta_wm = NA_real_, p_wm = NA_real_,
    steiger_p = NA_real_, steiger_correct = NA
  )
  if (nrow(harm_df) == 0) return(res)

  if (nrow(harm_df) >= 2) {
    mr_main <- tryCatch(mr(harm_df, method_list = "mr_ivw"),
                        error = function(e) NULL)
    if (!is.null(mr_main) && nrow(mr_main) >= 1) {
      res$method <- "IVW"
      res$beta_main <- mr_main$b[1]
      res$se_main <- mr_main$se[1]
      res$p_main <- mr_main$pval[1]
    }
    if (nrow(harm_df) >= 3) {
      mr_eg <- tryCatch(mr(harm_df,
        method_list = c("mr_egger_regression", "mr_weighted_median")),
        error = function(e) NULL)
      if (!is.null(mr_eg)) {
        eg <- mr_eg[mr_eg$method == "MR Egger", ]
        wm <- mr_eg[mr_eg$method == "Weighted median", ]
        if (nrow(eg) > 0) { res$beta_egger <- eg$b[1]; res$p_egger <- eg$pval[1] }
        if (nrow(wm) > 0) { res$beta_wm <- wm$b[1]; res$p_wm <- wm$pval[1] }
      }
      pleio <- tryCatch(mr_pleiotropy_test(harm_df),
                        error = function(e) NULL)
      if (!is.null(pleio) && nrow(pleio) > 0) res$p_intercept <- pleio$pval[1]
    }
  } else {
    mr_main <- tryCatch(mr(harm_df, method_list = "mr_wald_ratio"),
                        error = function(e) NULL)
    if (!is.null(mr_main) && nrow(mr_main) >= 1) {
      res$method <- "Wald ratio"
      res$beta_main <- mr_main$b[1]; res$se_main <- mr_main$se[1]
      res$p_main <- mr_main$pval[1]
    }
  }

  steig <- tryCatch(directionality_test(harm_df), error = function(e) NULL)
  if (!is.null(steig) && nrow(steig) > 0) {
    res$steiger_p <- steig$steiger_pval[1]
    res$steiger_correct <- steig$correct_causal_direction[1]
  }
  res
}

run_reverse_mr <- function(ensg) {
  ukb_exp <- tryCatch(
    extract_instruments(outcomes = UKB_OUTCOME_ID,
                        p1 = 5e-8, clump = TRUE, r2 = 0.001, kb = 10000),
    error = function(e) NULL)
  if (is.null(ukb_exp) || nrow(ukb_exp) == 0) return(NA_real_)
  eqtl_id <- sprintf("eqtl-a-%s", ensg)
  rev_out <- tryCatch(
    extract_outcome_data(snps = ukb_exp$SNP, outcomes = eqtl_id,
                         proxies = TRUE, rsq = 0.8),
    error = function(e) NULL)
  if (is.null(rev_out) || nrow(rev_out) == 0) return(NA_real_)
  rev_harm <- tryCatch(
    harmonise_data(exposure_dat = ukb_exp, outcome_dat = rev_out, action = 2),
    error = function(e) NULL)
  if (is.null(rev_harm) || nrow(rev_harm) < 2) return(NA_real_)
  rev_mr <- tryCatch(mr(rev_harm, method_list = "mr_ivw"),
                     error = function(e) NULL)
  if (is.null(rev_mr) || nrow(rev_mr) == 0) return(NA_real_)
  rev_mr$pval[1]
}


# =====================================================================
# Main loop
# =====================================================================

usable <- inst[grepl("^OK|^single_instrument", instrument_status)]
cat(sprintf("Usable (gene, tissue) instrument sets: %d\n", nrow(usable)))
cat(sprintf("Genes: %s\n",
            paste(sort(unique(usable$gene)), collapse = ", ")))
cat("\n")

if (nrow(usable) == 0) {
  cat("No usable instruments; aborting.\n"); quit(status = 0)
}

results <- list()
for (i in seq_len(nrow(usable))) {
  row <- usable[i]
  cat(sprintf("[%d/%d] %s | %s | %s | %s\n",
              i, nrow(usable), row$gene, row$group,
              row$tissue_role, row$tissue))

  raw <- load_raw_gtex(row$gene, row$tissue_role, row$qtd)
  if (is.null(raw)) {
    cat("  raw missing\n"); next
  }

  exp_df <- prep_exposure(raw, row$gene, row$ensg)
  if (is.null(exp_df) || nrow(exp_df) == 0) {
    cat("  exposure prep failed\n"); next
  }

  harm <- fetch_outcome_and_harmonise(exp_df)
  if (is.null(harm)) {
    cat("  harmonise failed\n"); next
  }

  mr_res <- run_mr_battery(harm)
  rev_p <- run_reverse_mr(row$ensg)

  pathway <- GROUP_TO_PATHWAY[row$group]
  alpha   <- PATHWAY_ALPHA[[pathway]]

  results[[length(results) + 1L]] <- data.table(
    group = row$group, pathway = pathway,
    gene = row$gene, ensg = row$ensg,
    tissue = row$tissue, tissue_role = row$tissue_role, qtd = row$qtd,
    n_SNPs = mr_res$n_SNPs, method = mr_res$method,
    beta_main = mr_res$beta_main, se_main = mr_res$se_main,
    p_main = mr_res$p_main,
    bonferroni_alpha = alpha,
    bonferroni_pass = !is.na(mr_res$p_main) && mr_res$p_main < alpha,
    beta_egger = mr_res$beta_egger, p_egger = mr_res$p_egger,
    p_intercept = mr_res$p_intercept,
    beta_wm = mr_res$beta_wm, p_wm = mr_res$p_wm,
    steiger_p = mr_res$steiger_p,
    steiger_correct = mr_res$steiger_correct,
    rev_MR_p = rev_p
  )
  cat(sprintf("  beta=%s  P=%s  Bonf=%s  Steiger=%s  RevP=%s\n",
              if (is.na(mr_res$beta_main)) "NA" else formatC(mr_res$beta_main, format="f", digits=4),
              if (is.na(mr_res$p_main)) "NA" else formatC(mr_res$p_main, format="e", digits=2),
              if (!is.na(mr_res$p_main) && mr_res$p_main < alpha) "PASS" else "no",
              ifelse(isTRUE(mr_res$steiger_correct), "TRUE", "FALSE/NA"),
              if (is.na(rev_p)) "NA" else formatC(rev_p, format="f", digits=3)))
  Sys.sleep(0.5)
}

if (length(results) == 0) {
  cat("\nNo MR results. Exiting.\n"); quit(status = 0)
}

mr_dt <- rbindlist(results, fill = TRUE)
fwrite(mr_dt, OUT_RESULTS)
cat(sprintf("\nWrote: %s (%d rows)\n", OUT_RESULTS, nrow(mr_dt)))


gene_pass <- mr_dt[, .(
  n_tissues_tested = .N,
  any_bonferroni_pass = any(bonferroni_pass, na.rm = TRUE),
  best_p = suppressWarnings(min(p_main, na.rm = TRUE)),
  best_beta = beta_main[which.min(p_main)],
  steiger_ok = any(isTRUE(steiger_correct), na.rm = TRUE),
  rev_mr_null = all(is.na(rev_MR_p) | rev_MR_p > 0.05),
  best_tissue = tissue[which.min(p_main)],
  pathway = pathway[1], group = group[1]
), by = gene]
gene_pass[, anchor := any_bonferroni_pass & steiger_ok & rev_mr_null]
fwrite(gene_pass, OUT_ANCHORS)
cat(sprintf("Wrote: %s\n", OUT_ANCHORS))


cat("\n===== Phase A2 Step 2 - MR result summary =====\n")
cat(sprintf("Total (gene, tissue) MR runs: %d\n", nrow(mr_dt)))
cat(sprintf("Bonferroni-passing per-tissue runs: %d\n",
            sum(mr_dt$bonferroni_pass, na.rm = TRUE)))

cat("\nBy pathway:\n")
print(gene_pass[, .(n_genes = .N,
                    n_anchor = sum(anchor, na.rm = TRUE)), by = pathway])

cat("\nGene-level anchors:\n")
anchors <- gene_pass[anchor == TRUE]
if (nrow(anchors) > 0) {
  print(anchors[, .(gene, pathway, best_p, best_beta, best_tissue)])
} else {
  cat("  none -- main path moves to decode pQTL.\n")
}

cat("\nDone.\n")
