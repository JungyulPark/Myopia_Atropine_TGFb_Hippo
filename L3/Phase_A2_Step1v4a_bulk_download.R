#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# M-LIGHT Phase A2 - Step 1 v4a: GTEx v8 bulk download
# =====================================================================
# Download Phase A2's 11 tissue-specific signif_variant_gene_pairs
# files from the GTEx Portal.  These contain all cis-window SNPs that
# passed nominal significance for each FDR<5% eGene -- standard input
# for multi-tissue MR.
#
# Storage requirement: ~1-2 GB total for all 11 files.
# Network: ~10-30 minutes on typical broadband.
#
# After download, run Step 1 v4b to extract our 37 genes.
# =====================================================================

suppressPackageStartupMessages({
  library(httr)
})

ROOT      <- "C:/Projectbulid/Myopia/CP6_assembly"
PHASE_DIR <- file.path(ROOT, "phase_A2")
GTEX_DIR  <- file.path(PHASE_DIR, "gtex_v8_signif")
dir.create(GTEX_DIR, showWarnings = FALSE, recursive = TRUE)

# GTEx Portal storage URL (Google Cloud Storage public bucket)
GS_BASE <- "https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL"

# The 11 Phase A2 tissues (GTEx v8 file naming)
TISSUE_FILES <- c(
  "Cells_Cultured_fibroblasts",
  "Whole_Blood",
  "Brain_Cortex",
  "Brain_Frontal_Cortex_BA9",
  "Brain_Cerebellum",
  "Brain_Putamen_basal_ganglia",
  "Brain_Caudate_basal_ganglia",
  "Brain_Substantia_nigra",
  "Adipose_Subcutaneous",
  "Skin_Sun_Exposed_Lower_leg",
  "Heart_Left_Ventricle"
)

cat("===== GTEx v8 signif_variant_gene_pairs bulk download =====\n")
cat(sprintf("Target: 11 tissues, expected ~1-2 GB total\n"))
cat(sprintf("Output: %s\n\n", GTEX_DIR))

dl_results <- list()

for (i in seq_along(TISSUE_FILES)) {
  tissue <- TISSUE_FILES[i]
  fname <- sprintf("%s.v8.signif_variant_gene_pairs.txt.gz", tissue)
  url   <- sprintf("%s/%s", GS_BASE, fname)
  out   <- file.path(GTEX_DIR, fname)

  cat(sprintf("[%d/%d] %s\n", i, length(TISSUE_FILES), fname))

  if (file.exists(out) && file.size(out) > 1000L) {
    cat(sprintf("       Already downloaded (%.1f MB), skipping\n",
                file.size(out) / 1024 / 1024))
    dl_results[[i]] <- list(tissue = tissue, status = "skipped",
                            size_MB = file.size(out) / 1024 / 1024)
    next
  }

  cat(sprintf("       Downloading from %s\n", url))
  t0 <- Sys.time()
  res <- tryCatch(
    download.file(url, out, mode = "wb", quiet = FALSE,
                  method = "libcurl"),
    error = function(e) -1L
  )
  dt <- as.numeric(Sys.time() - t0, units = "secs")

  if (file.exists(out) && file.size(out) > 1000L) {
    sz <- file.size(out) / 1024 / 1024
    cat(sprintf("       Done: %.1f MB in %.1f sec (%.1f MB/s)\n",
                sz, dt, sz / dt))
    dl_results[[i]] <- list(tissue = tissue, status = "ok",
                            size_MB = sz, sec = dt)
  } else {
    cat(sprintf("       FAILED (return %s)\n", as.character(res)))
    dl_results[[i]] <- list(tissue = tissue, status = "failed")
  }
  Sys.sleep(0.5)
}

cat("\n===== Download summary =====\n")
ok_count <- sum(sapply(dl_results, function(x) x$status %in% c("ok", "skipped")))
cat(sprintf("Successful: %d / %d\n", ok_count, length(TISSUE_FILES)))
total_mb <- sum(sapply(dl_results, function(x)
  if (!is.null(x$size_MB)) x$size_MB else 0))
cat(sprintf("Total size on disk: %.1f MB\n", total_mb))

cat("\nNext: run Phase_A2_Step1v4b_extract_37_genes.R\n")
