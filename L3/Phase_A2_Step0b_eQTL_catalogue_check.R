#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# M-LIGHT Phase A2 - Step 0b: eQTL Catalogue v2 availability check
# =====================================================================
# Verify eQTL Catalogue API v2 is reachable, scan all GTEx v8 datasets,
# and produce a tissue_label -> dataset_id (QTDxxxxx) lookup table for
# the 11 tissues we need (Phase A2 lock).
#
# This is a pure metadata pull; no actual eQTL stats are fetched here.
# Run this BEFORE the heavy Step 1 instrument harvest so we know which
# (gene, tissue) pairs are actually queryable.
#
# Output:
#   52_eqtl_catalogue_GTEx_dataset_map.csv
#     columns: tissue_label, dataset_id, study_id, sample_size,
#              tissue_id (UBERON), used_in_phaseA2 (TRUE/FALSE)
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(httr)
  library(jsonlite)
})

# -- Paths --
ROOT      <- "C:/Projectbulid/Myopia/CP6_assembly"
PHASE_DIR <- file.path(ROOT, "phase_A2")
dir.create(PHASE_DIR, showWarnings = FALSE, recursive = TRUE)

OUT_PATH <- file.path(PHASE_DIR, "52_eqtl_catalogue_GTEx_dataset_map.csv")

# -- Phase A2 tissues we need (must match phaseA2_gene_tissue_map_v2.csv) --
PHASE_A2_TISSUES <- c(
  "Cells_Cultured_fibroblasts",
  "Skin_Sun_Exposed_Lower_leg",
  "Brain_Cortex",
  "Brain_Frontal_Cortex_BA9",
  "Brain_Cerebellum",
  "Brain_Putamen_basal_ganglia",
  "Brain_Caudate_basal_ganglia",
  "Brain_Substantia_nigra",
  "Adipose_Subcutaneous",
  "Whole_Blood",
  "Heart_Left_Ventricle"
)

# Mapping our short label -> eQTL Catalogue tissue_label (GTEx convention)
TISSUE_LABEL_MAP <- c(
  "Cells_Cultured_fibroblasts" = "Cells_Cultured_fibroblasts",
  "Skin_Sun_Exposed"           = "Skin_Sun_Exposed_Lower_leg",
  "Brain_Cortex"               = "Brain_Cortex",
  "Brain_Frontal_Cortex"       = "Brain_Frontal_Cortex_BA9",
  "Brain_Cerebellum"           = "Brain_Cerebellum",
  "Brain_Putamen"              = "Brain_Putamen_basal_ganglia",
  "Brain_Caudate"              = "Brain_Caudate_basal_ganglia",
  "Brain_Substantia_nigra"     = "Brain_Substantia_nigra",
  "Adipose_Subcutaneous"       = "Adipose_Subcutaneous",
  "Whole_Blood"                = "Whole_Blood",
  "Heart_Left_Ventricle"       = "Heart_Left_Ventricle"
)

cat("===== eQTL Catalogue v2 availability scan =====\n\n")

# =====================================================================
# Fetch full dataset list (paginated)
# =====================================================================

fetch_all_datasets <- function() {
  base <- "https://www.ebi.ac.uk/eqtl/api/v2/datasets"
  size <- 100
  start <- 0
  out <- list()
  repeat {
    url <- sprintf("%s?size=%d&start=%d&quant_method=ge", base, size, start)
    cat(sprintf("Fetching datasets start=%d ... ", start))
    r <- tryCatch(GET(url, accept_json(), timeout(60)),
                  error = function(e) NULL)
    if (is.null(r) || status_code(r) != 200) {
      cat(sprintf("status %s, stopping pagination\n",
                  if (!is.null(r)) status_code(r) else "ERROR"))
      break
    }
    body <- content(r, "text", encoding = "UTF-8")
    df <- tryCatch(fromJSON(body), error = function(e) NULL)
    if (is.null(df) || (is.data.frame(df) && nrow(df) == 0)) {
      cat("no more rows.\n"); break
    }
    if (!is.data.frame(df)) {
      cat("unexpected response format, stopping.\n"); break
    }
    cat(sprintf("got %d rows\n", nrow(df)))
    out[[length(out) + 1L]] <- df
    if (nrow(df) < size) break
    start <- start + size
    Sys.sleep(0.2)
  }
  if (length(out) == 0) return(NULL)
  rbindlist(out, fill = TRUE)
}

datasets <- fetch_all_datasets()

if (is.null(datasets) || nrow(datasets) == 0) {
  stop("Could not fetch any datasets from eQTL Catalogue API v2.")
}

cat(sprintf("\nTotal datasets fetched: %d\n", nrow(datasets)))
cat(sprintf("Studies represented: %d\n", uniqueN(datasets$study_id)))


# =====================================================================
# Filter for GTEx
# =====================================================================

gtex <- datasets[grepl("GTEx", study_label, ignore.case = TRUE) |
                 grepl("GTEx", study_id,    ignore.case = TRUE)]
cat(sprintf("\nGTEx datasets (gene-expression QTLs only): %d\n", nrow(gtex)))

if (nrow(gtex) == 0) {
  cat("\n[!] No GTEx datasets found in study_label.\n")
  cat("    Available study_labels (top 20):\n")
  print(head(sort(table(datasets$study_label), decreasing = TRUE), 20))
  stop("Cannot proceed without GTEx datasets. Fall back to Plan B-2.")
}

cat(sprintf("Unique GTEx tissues: %d\n", uniqueN(gtex$tissue_label)))


# =====================================================================
# Mark which GTEx tissues we need for Phase A2
# =====================================================================

gtex[, used_in_phaseA2 := tissue_label %in% PHASE_A2_TISSUES]

cat("\n===== Phase A2 tissue coverage check =====\n")
for (t in PHASE_A2_TISSUES) {
  n <- gtex[tissue_label == t, .N]
  status <- if (n > 0) "OK" else "MISSING"
  cat(sprintf("  %-35s %s  (%d dataset%s)\n",
              t, status, n, ifelse(n == 1, "", "s")))
}

phaseA2_dt <- gtex[used_in_phaseA2 == TRUE]
cat(sprintf("\nTotal Phase A2 tissue datasets available: %d / %d\n",
            uniqueN(phaseA2_dt$tissue_label), length(PHASE_A2_TISSUES)))


# =====================================================================
# Save lookup table
# =====================================================================

# Keep relevant columns
keep_cols <- intersect(c("dataset_id", "study_id", "study_label",
                         "tissue_label", "tissue_id",
                         "sample_group", "sample_size", "condition_label",
                         "quant_method", "used_in_phaseA2"),
                       names(gtex))
out <- gtex[, ..keep_cols]
fwrite(out, OUT_PATH)
cat(sprintf("\nWrote: %s (%d rows)\n", OUT_PATH, nrow(out)))


# =====================================================================
# Summary print of the Phase A2 lookup
# =====================================================================

cat("\n===== Phase A2 dataset_id lookup =====\n")
print(phaseA2_dt[, .(dataset_id, tissue_label, sample_size,
                     quant_method, condition_label)])

cat("\nDone. Review 52_eqtl_catalogue_GTEx_dataset_map.csv before Step 1.\n")
