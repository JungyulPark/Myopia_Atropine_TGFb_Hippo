#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# M-LIGHT Phase A3-Q1 helper: GWAS Catalog myopia/refractive trait fetch
# =====================================================================
# Purpose
# -------
# The GWAS Catalog UI search field does NOT accept Boolean OR queries.
# The robust path is to download the full catalog (single ~50 MB TSV)
# once and filter locally for myopia-related traits.
#
# This script:
#   1. Downloads https://www.ebi.ac.uk/gwas/api/search/downloads/full
#      (cached locally after first run)
#   2. Filters rows where DISEASE/TRAIT or MAPPED_TRAIT matches any of:
#        myopia | myopic | refractive error | spherical equivalent
#        | axial length (of eye) | hyperopia
#   3. Writes the filtered TSV to the path expected by the main A3-Q1
#      script.
#
# Run once before A3Q1_expanded_mr.R.
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
})

# ---- Paths (edit if your local layout differs) ----
URL_FULL    <- "https://www.ebi.ac.uk/gwas/api/search/downloads/full"
DIR_RAW     <- "C:/Projectbulid/Myopia/raw_data/GWAS_Catalog"
LOCAL_FULL  <- file.path(DIR_RAW, "gwas_catalog_full.tsv")
OUT_FILTERED <- file.path(DIR_RAW, "gwas_catalog_myopia.tsv")

dir.create(DIR_RAW, recursive = TRUE, showWarnings = FALSE)

# ---- Download (cache after first run) ----
if (!file.exists(LOCAL_FULL)) {
  cat(sprintf("Downloading GWAS Catalog full TSV (one-time, ~50 MB)\n"))
  cat(sprintf("  URL : %s\n", URL_FULL))
  cat(sprintf("  Dest: %s\n", LOCAL_FULL))
  download.file(URL_FULL, LOCAL_FULL, mode = "wb", quiet = FALSE)
} else {
  cat(sprintf("Cached full catalog found: %s\n", LOCAL_FULL))
}

# ---- Read ----
cat("Reading full catalog...\n")
gwas <- fread(LOCAL_FULL, sep = "\t", quote = "", fill = TRUE,
              encoding = "UTF-8", showProgress = FALSE)
cat(sprintf("Total associations: %d\n", nrow(gwas)))
cat(sprintf("Columns: %s\n",
            paste(head(names(gwas), 20), collapse = ", ")))

# ---- Identify trait columns flexibly ----
nm <- names(gwas)
disease_col <- nm[grepl("^DISEASE.?TRAIT$", nm, ignore.case = TRUE)][1]
mapped_col  <- nm[grepl("^MAPPED.?TRAIT$",  nm, ignore.case = TRUE)][1]

if (is.na(disease_col)) stop("DISEASE/TRAIT column not found")
cat(sprintf("Trait columns: %s, %s\n", disease_col,
            ifelse(is.na(mapped_col), "(no MAPPED_TRAIT)", mapped_col)))

# ---- Filter for myopia-related traits ----
keywords <- paste0(
  "(myopia|myopic|",
  "refractive\\s*error|",
  "spherical\\s*equivalent|",
  "axial\\s*length|",
  "hyperopia)"
)

mask <- grepl(keywords, gwas[[disease_col]], ignore.case = TRUE)
if (!is.na(mapped_col)) {
  mask <- mask | grepl(keywords, gwas[[mapped_col]], ignore.case = TRUE)
}

filt <- gwas[mask, ]
cat(sprintf("Filtered (myopia-related): %d associations\n", nrow(filt)))

# ---- Quick distribution check ----
if (nrow(filt) > 0) {
  cat("\nTop 10 traits in filtered set:\n")
  trait_table <- sort(table(filt[[disease_col]]), decreasing = TRUE)
  for (i in seq_len(min(10, length(trait_table)))) {
    cat(sprintf("  %4d  %s\n", trait_table[i], names(trait_table)[i]))
  }
}

# ---- Write ----
fwrite(filt, OUT_FILTERED, sep = "\t", quote = FALSE)
cat(sprintf("\nWritten: %s\n", OUT_FILTERED))
cat("\nNext: run A3Q1_expanded_mr.R\n")
