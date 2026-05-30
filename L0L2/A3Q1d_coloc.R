#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# M-LIGHT Phase A3-Q1d - Bayesian colocalization for Tier 1 4 anchors
# =====================================================================
#
# Goal
# ----
# For each of CTNNB1, CD55, RDH5, FBN1 (the four Bonferroni-passing,
# Steiger-correct, reverse-MR-null, CREAM-consistent Tier 1 strong
# secondary anchors from A3-Q1 v3), run two-trait colocalization
# between:
#   exposure : eQTLGen blood cis-eQTL  (eqtl-a-{ENSG})
#   outcome  : UKB self-reported myopia (ukb-b-6353)
#
# Method: coloc::coloc.abf() with default priors
#   p1 = 1e-4   prob causal for exposure only
#   p2 = 1e-4   prob causal for outcome only
#   p12 = 1e-5  prob shared causal variant
#
# Region definition: gene chr/start +- 500 kb (cis window)
#
# Why this matters
# ----------------
# MR alone establishes causal direction (exposure -> outcome) but
# cannot distinguish a shared causal variant from two distinct nearby
# variants in LD.  TGFB1 in this paper has PP.H1=94.95% and PP.H4=1.79%
# meaning the eQTL and myopia signals at the locus are driven by
# DISTINCT variants -- a known limitation honestly disclosed.
# A3-Q1d asks the same question for the 4 new anchors:
#   PP.H4 high (>0.5)             -> shared causal variant, strong
#   PP.H4 + PP.H3 high (>0.8)     -> some signal but uncertain
#   PP.H1 dominant                -> distinct variants, like TGFB1
#   PP.H0 dominant                -> no signal in either trait
#
# Inputs
# ------
# Reads gene -> ENSG mapping from gene_to_ensg.csv (created in
# A3-Q1 v1).  Pulls full cis-region summary statistics from
# OpenGWAS via ieugwasr::associations().
#
# Outputs
# -------
#   43_coloc_results.csv         summary table with PP.H0..PP.H4 +
#                                lead SNP for each gene
#   coloc_progress/{GENE}.rds    per-gene checkpoint with full coloc
#                                output (resume-safe)
#   A3Q1d_summary.txt            human-readable verdict
#
# Pre-requisites
# --------------
# install.packages("coloc")
# OPENGWAS_JWT in .Renviron
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ieugwasr)
})

if (!requireNamespace("coloc", quietly = TRUE)) {
  stop("Install coloc:  install.packages(\"coloc\")")
}
suppressPackageStartupMessages(library(coloc))

if (nchar(Sys.getenv("OPENGWAS_JWT")) < 50) {
  stop("OPENGWAS_JWT not in .Renviron. Restart R after setting.")
}

# =====================================================================
# CONFIG
# =====================================================================

OUT_DIR  <- "C:/Projectbulid/Myopia/CP6_assembly/data"
PROG_DIR <- file.path(OUT_DIR, "coloc_progress")
dir.create(PROG_DIR, showWarnings = FALSE, recursive = TRUE)

ENSG_MAP_PATH <- file.path(OUT_DIR, "gene_to_ensg.csv")

OUT_TABLE   <- file.path(OUT_DIR, "43_coloc_results.csv")
OUT_SUMMARY <- file.path(OUT_DIR, "A3Q1d_summary.txt")

OUTCOME_UKB <- "ukb-b-6353"  # UKB myopia, binary
N_OUTCOME   <- 460536        # UKB sample size for self-reported myopia
S_OUTCOME   <- 0.064         # case proportion (approx 6.4% myopia)
TYPE_OUTCOME <- "cc"         # case-control

TYPE_EXPOSURE <- "quant"     # eQTL is quantitative
N_EXPOSURE    <- 31684       # eQTLGen blood cis sample size

CIS_WINDOW_KB <- 500
RETRY_MAX     <- 3
RETRY_BACKOFF <- 5

# Hard-coded gene -> chr/TSS for the 4 anchors (HG19/GRCh37)
# These are taken from Ensembl GRCh37 GeneCards; eQTLGen uses GRCh37.
GENE_LOCI <- list(
  CTNNB1 = list(chr = "3",  tss = 41240942,  ensg = "ENSG00000168036"),
  CD55   = list(chr = "1",  tss = 207494818, ensg = "ENSG00000196352"),
  RDH5   = list(chr = "12", tss = 56114648,  ensg = "ENSG00000135437"),
  FBN1   = list(chr = "15", tss = 48700503,  ensg = "ENSG00000166147")
)

# Optional: TGFB1 baseline rerun for comparison (set to FALSE to skip)
INCLUDE_TGFB1 <- TRUE
if (INCLUDE_TGFB1) {
  GENE_LOCI$TGFB1 <- list(chr = "19", tss = 41836812, ensg = "ENSG00000105329")
}

# =====================================================================
# HELPERS
# =====================================================================

log <- function(...) cat(sprintf("[%s] %s\n",
                                  format(Sys.time(), "%H:%M:%S"),
                                  sprintf(...)))

retry <- function(fn, what = "API call", max = RETRY_MAX) {
  bk <- RETRY_BACKOFF
  for (k in seq_len(max)) {
    res <- tryCatch(fn(), error = function(e) {
      log("  %s attempt %d/%d failed: %s", what, k, max, e$message)
      NULL
    })
    if (!is.null(res)) return(res)
    if (k < max) { Sys.sleep(bk); bk <- bk * 3 }
  }
  NULL
}

fetch_region <- function(outcome_id, chrom, lo, hi, label) {
  # ieugwasr::associations expects 'chr:start-end' strings
  region_str <- sprintf("%s:%d-%d", chrom, lo, hi)
  log("  fetch %s region %s ...", label, region_str)
  res <- retry(function() {
    associations(variants = region_str, id = outcome_id)
  }, what = sprintf("associations %s", label))
  if (is.null(res) || nrow(res) == 0) {
    log("  WARN: empty region returned for %s @ %s", label, region_str)
    return(NULL)
  }
  setDT(res)
  log("  fetched %d variants for %s", nrow(res), label)
  res
}

build_coloc_dataset <- function(df, type, N, s = NULL) {
  # coloc.abf needs: beta, varbeta, snp, type, N (and s for cc)
  # df from ieugwasr has columns: rsid, beta, se, eaf, p, n, chr, position
  d <- list(
    beta    = df$beta,
    varbeta = df$se^2,
    snp     = df$rsid,
    type    = type,
    N       = if (!is.null(df$n) && all(!is.na(df$n))) df$n else N
  )
  if (!is.null(df$eaf) && all(!is.na(df$eaf))) {
    d$MAF <- pmin(df$eaf, 1 - df$eaf)
  }
  if (type == "cc" && !is.null(s)) d$s <- s
  d
}


# =====================================================================
# PER-GENE COLOC
# =====================================================================

run_coloc_for_gene <- function(gene, info) {
  ckpt <- file.path(PROG_DIR, sprintf("%s.rds", gene))
  if (file.exists(ckpt)) {
    log("[%s] loading cached coloc result", gene)
    return(readRDS(ckpt))
  }

  log("==== %s (chr %s, TSS %d, ENSG %s) ====",
      gene, info$chr, info$tss, info$ensg)
  lo <- max(0, info$tss - CIS_WINDOW_KB * 1000)
  hi <- info$tss + CIS_WINDOW_KB * 1000

  expo_id <- sprintf("eqtl-a-%s", info$ensg)
  expo <- fetch_region(expo_id, info$chr, lo, hi, "exposure (eQTL)")
  if (is.null(expo) || nrow(expo) < 30) {
    log("[%s] insufficient eQTL SNPs (%d) - skipping",
        gene, if (is.null(expo)) 0 else nrow(expo))
    saveRDS(list(gene = gene, status = "insufficient_exposure"), ckpt)
    return(list(gene = gene, status = "insufficient_exposure"))
  }

  out  <- fetch_region(OUTCOME_UKB, info$chr, lo, hi, "outcome (myopia)")
  if (is.null(out) || nrow(out) < 30) {
    log("[%s] insufficient outcome SNPs (%d) - skipping",
        gene, if (is.null(out)) 0 else nrow(out))
    saveRDS(list(gene = gene, status = "insufficient_outcome"), ckpt)
    return(list(gene = gene, status = "insufficient_outcome"))
  }

  # Match SNPs by rsid
  shared <- intersect(expo$rsid, out$rsid)
  if (length(shared) < 30) {
    log("[%s] only %d shared SNPs - skipping", gene, length(shared))
    saveRDS(list(gene = gene, status = "insufficient_shared",
                 n_shared = length(shared)), ckpt)
    return(list(gene = gene, status = "insufficient_shared"))
  }
  log("[%s] %d shared SNPs", gene, length(shared))

  expo <- expo[rsid %in% shared]
  out  <- out[rsid %in% shared]
  setkey(expo, rsid); setkey(out, rsid)
  expo <- expo[!duplicated(rsid)]
  out  <- out[!duplicated(rsid)]
  out  <- out[match(expo$rsid, rsid)]

  # Build datasets
  d_expo <- build_coloc_dataset(expo, TYPE_EXPOSURE, N_EXPOSURE)
  d_out  <- build_coloc_dataset(out,  TYPE_OUTCOME,  N_OUTCOME, s = S_OUTCOME)

  # check for any all-NA / zero-variance issues
  bad <- which(is.na(d_expo$beta) | is.na(d_expo$varbeta) |
               is.na(d_out$beta)  | is.na(d_out$varbeta) |
               d_expo$varbeta == 0 | d_out$varbeta == 0)
  if (length(bad) > 0) {
    keep <- setdiff(seq_along(d_expo$beta), bad)
    for (nm in names(d_expo)) {
      if (length(d_expo[[nm]]) == length(d_expo$beta) + length(bad) - length(keep))
        next
      if (length(d_expo[[nm]]) == length(d_expo$beta))
        d_expo[[nm]] <- d_expo[[nm]][keep]
    }
    for (nm in names(d_out)) {
      if (length(d_out[[nm]]) == length(d_out$beta) + length(bad) - length(keep))
        next
      if (length(d_out[[nm]]) == length(d_out$beta))
        d_out[[nm]] <- d_out[[nm]][keep]
    }
    log("[%s] dropped %d bad SNPs, %d kept",
        gene, length(bad), length(d_expo$beta))
  }

  log("[%s] running coloc.abf with %d SNPs", gene, length(d_expo$beta))
  coloc_res <- tryCatch(
    coloc.abf(dataset1 = d_expo, dataset2 = d_out,
              p1 = 1e-4, p2 = 1e-4, p12 = 1e-5),
    error = function(e) {
      log("[%s] coloc.abf error: %s", gene, e$message); NULL
    }
  )
  if (is.null(coloc_res)) {
    saveRDS(list(gene = gene, status = "coloc_failed"), ckpt)
    return(list(gene = gene, status = "coloc_failed"))
  }

  pps <- coloc_res$summary
  # lead SNP candidate
  lead_snp <- ""
  if (!is.null(coloc_res$results) && "SNP.PP.H4" %in% names(coloc_res$results)) {
    lead_idx <- which.max(coloc_res$results$SNP.PP.H4)
    lead_snp <- coloc_res$results$snp[lead_idx]
  }

  out_row <- list(
    gene      = gene,
    status    = "ok",
    chr       = info$chr,
    tss       = info$tss,
    ensg      = info$ensg,
    n_shared  = length(d_expo$beta),
    nsnps     = pps[["nsnps"]],
    PP.H0     = pps[["PP.H0.abf"]],
    PP.H1     = pps[["PP.H1.abf"]],
    PP.H2     = pps[["PP.H2.abf"]],
    PP.H3     = pps[["PP.H3.abf"]],
    PP.H4     = pps[["PP.H4.abf"]],
    lead_snp_PP4 = lead_snp,
    interpretation = if (pps[["PP.H4.abf"]] > 0.75) "strong_shared"
                     else if (pps[["PP.H4.abf"]] > 0.5) "moderate_shared"
                     else if (pps[["PP.H1.abf"]] > 0.5) "distinct_variants"
                     else "ambiguous"
  )
  saveRDS(list(gene = gene, status = "ok",
               summary = pps, results = coloc_res$results,
               row = out_row), ckpt)
  out_row
}


# =====================================================================
# MAIN
# =====================================================================

log(strrep("=", 60))
log("M-LIGHT Phase A3-Q1d: Bayesian colocalization (Tier 1 anchors)")
log(strrep("=", 60))

results <- list()
for (gene in names(GENE_LOCI)) {
  res <- run_coloc_for_gene(gene, GENE_LOCI[[gene]])
  results[[gene]] <- res
  Sys.sleep(1)
}

ok_rows <- Filter(function(r) !is.null(r$status) && r$status == "ok", results)
if (length(ok_rows) > 0) {
  out_dt <- rbindlist(lapply(ok_rows, function(r) {
    if (is.list(r) && "gene" %in% names(r) && !"PP.H4" %in% names(r)) {
      # this row is a status-only result; skip
      return(NULL)
    }
    as.data.table(r)
  }), fill = TRUE)
  fwrite(out_dt, OUT_TABLE)
  log("WRITE %s (%d rows)", basename(OUT_TABLE), nrow(out_dt))
} else {
  out_dt <- data.table()
  log("WARNING: no successful coloc results")
}

# ---- Summary ----
sink(OUT_SUMMARY)
cat("M-LIGHT Phase A3-Q1d - Bayesian colocalization summary\n")
cat(strrep("=", 60), "\n", sep = "")
cat(sprintf("Date: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
cat(sprintf("Cis window: +-%d kb\n", CIS_WINDOW_KB))
cat(sprintf("Priors: p1=p2=1e-4, p12=1e-5 (default)\n\n"))

cat("Interpretation thresholds:\n")
cat("  PP.H4 > 0.75  : strong evidence of shared causal variant\n")
cat("  PP.H4 > 0.5   : moderate evidence of shared causal variant\n")
cat("  PP.H1 > 0.5   : distinct variants in eQTL vs myopia (like TGFB1)\n")
cat("  otherwise     : ambiguous (low power or no clear signal)\n\n")

cat("===== PER-ANCHOR RESULTS =====\n")
for (gene in names(GENE_LOCI)) {
  r <- results[[gene]]
  if (is.null(r) || is.null(r$status)) {
    cat(sprintf("  %s: not run\n", gene)); next
  }
  if (r$status != "ok") {
    cat(sprintf("  %s: status = %s\n", gene, r$status)); next
  }
  cat(sprintf("  %s (chr %s, %d shared SNPs, %d coloc nsnps):\n",
              r$gene, r$chr, r$n_shared, r$nsnps))
  cat(sprintf("    PP.H0 (no signal)              = %.4f\n", r$PP.H0))
  cat(sprintf("    PP.H1 (eQTL only)              = %.4f\n", r$PP.H1))
  cat(sprintf("    PP.H2 (myopia only)            = %.4f\n", r$PP.H2))
  cat(sprintf("    PP.H3 (distinct variants)      = %.4f\n", r$PP.H3))
  cat(sprintf("    PP.H4 (shared causal variant)  = %.4f\n", r$PP.H4))
  cat(sprintf("    lead SNP (max PP.H4)           = %s\n", r$lead_snp_PP4))
  cat(sprintf("    INTERPRETATION                 = %s\n", r$interpretation))
  cat("\n")
}

cat("===== MANUSCRIPT IMPLICATIONS =====\n")
strong <- Filter(function(r) !is.null(r$status) && r$status == "ok" &&
                 r$PP.H4 > 0.75, results)
moderate <- Filter(function(r) !is.null(r$status) && r$status == "ok" &&
                   r$PP.H4 > 0.5 && r$PP.H4 <= 0.75, results)
distinct <- Filter(function(r) !is.null(r$status) && r$status == "ok" &&
                   r$PP.H1 > 0.5, results)

cat(sprintf("Strong shared-variant colocalization : %d genes\n",
            length(strong)))
if (length(strong) > 0)
  cat(sprintf("  -> %s\n", paste(sapply(strong, `[[`, "gene"),
                                  collapse = ", ")))
cat(sprintf("Moderate shared                      : %d genes\n",
            length(moderate)))
if (length(moderate) > 0)
  cat(sprintf("  -> %s\n", paste(sapply(moderate, `[[`, "gene"),
                                  collapse = ", ")))
cat(sprintf("Distinct variants (PP.H1 > 0.5)      : %d genes\n",
            length(distinct)))
if (length(distinct) > 0)
  cat(sprintf("  -> %s  (interpret like TGFB1)\n",
              paste(sapply(distinct, `[[`, "gene"), collapse = ", ")))

cat("\nFraming guidance:\n")
cat("  Anchors with PP.H4 > 0.5 strengthen the causal claim.\n")
cat("  Anchors with PP.H1 dominant should be honestly disclosed in the\n")
cat("  same way as TGFB1: 'MR signal supported, but the eQTL and myopia\n")
cat("  signals at this locus appear driven by distinct variants in LD.'\n")
cat("  This is a limitation of single-tissue eQTLGen, not an MR refutation.\n")

sink()
log("WRITE %s", basename(OUT_SUMMARY))
log("DONE - paste A3Q1d_summary.txt back to chat")
