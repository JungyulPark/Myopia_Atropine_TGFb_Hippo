#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# Phase A2 Asset - Extract 11 GTEx v8 egenes files
# =====================================================================
# Pulls the *.v8.egenes.txt.gz file for each Phase A2 tissue out of the
# GTEx_Analysis_v8_eQTL.tar archive that user already downloaded.
# These contain gene-level summary stats (lead SNP, qval, perm P) that
# are useful for cross-tissue eGene comparison and downstream Path
# Y-lite Step 3 (RDH5 retinal eQTL juxtaposition).
#
# Adds extracted files to GTEX_DIR and to ARCHIVE_<date>/phase_A2_GTEx_signif/.
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(digest)
})

ROOT <- "C:/Projectbulid/Myopia"
PHASE_DIR <- file.path(ROOT, "CP6_assembly", "phase_A2")
GTEX_DIR  <- file.path(PHASE_DIR, "gtex_v8_signif")
ARCHIVE   <- file.path(ROOT, "CP6_assembly",
                      sprintf("ARCHIVE_%s", format(Sys.Date(), "%Y%m%d")))
ARCHIVE_GTEX <- file.path(ARCHIVE, "phase_A2_GTEx_signif")
dir.create(ARCHIVE_GTEX, showWarnings = FALSE, recursive = TRUE)

# Locate tar (search candidate dirs)
candidates <- c(
  file.path(ROOT, "FinalR"),
  file.path(ROOT, "CP6_assembly", "phase_A2"),
  file.path(ROOT, "CP6_assembly", "FinalR"),
  PHASE_DIR
)
TAR_PATH <- NA_character_
for (d in candidates) {
  if (!dir.exists(d)) next
  hits <- list.files(d, pattern = "GTEx.*v8.*eQTL.*tar$",
                     full.names = TRUE)
  if (length(hits) > 0) { TAR_PATH <- hits[1]; break }
}
if (is.na(TAR_PATH)) stop("GTEx v8 eQTL tar not found in candidate dirs")

cat(sprintf("Using tar: %s (%.1f MB)\n",
            TAR_PATH, file.size(TAR_PATH) / 1024 / 1024))

PHASE_A2_TISSUES <- c(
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

cat("\nListing tar contents...\n")
tar_list <- untar(TAR_PATH, list = TRUE)
cat(sprintf("  %d entries\n", length(tar_list)))

target_files <- character(0)
for (t in PHASE_A2_TISSUES) {
  pat <- sprintf("%s.v8.egenes.txt.gz", t)
  hit <- tar_list[basename(tar_list) == pat]
  if (length(hit) > 0) target_files <- c(target_files, hit[1])
}
cat(sprintf("\negenes targets matched: %d / %d\n",
            length(target_files), length(PHASE_A2_TISSUES)))

# Skip files already in GTEX_DIR
already <- list.files(GTEX_DIR, pattern = "egenes.txt.gz$",
                      full.names = FALSE)
to_extract <- target_files[!basename(target_files) %in% already]
cat(sprintf("To extract (not yet in dir): %d\n", length(to_extract)))

if (length(to_extract) > 0) {
  cat(sprintf("Extracting %d files to %s\n",
              length(to_extract), GTEX_DIR))
  untar(TAR_PATH, files = to_extract, exdir = GTEX_DIR, verbose = FALSE)

  # Flatten subdirs
  extracted <- list.files(GTEX_DIR, pattern = "egenes.txt.gz$",
                          recursive = TRUE, full.names = TRUE)
  for (f in extracted) {
    if (dirname(f) != GTEX_DIR) {
      file.rename(f, file.path(GTEX_DIR, basename(f)))
    }
  }
  subdirs <- list.dirs(GTEX_DIR, recursive = FALSE, full.names = TRUE)
  for (d in subdirs) {
    if (length(list.files(d)) == 0) unlink(d, recursive = TRUE)
  }
}

# Final state
final_egenes <- list.files(GTEX_DIR, pattern = "egenes.txt.gz$",
                           full.names = TRUE)
cat(sprintf("\nFinal egenes files in %s : %d\n",
            GTEX_DIR, length(final_egenes)))

# Copy to archive
cat("\nCopying to archive...\n")
manifest_add <- list()
for (f in final_egenes) {
  dst <- file.path(ARCHIVE_GTEX, basename(f))
  if (!file.exists(dst)) {
    file.copy(f, dst, overwrite = FALSE)
    cat(sprintf("  + %s\n", basename(f)))
  } else {
    cat(sprintf("  = %s (already archived)\n", basename(f)))
  }
  manifest_add[[length(manifest_add) + 1L]] <- data.table(
    category = "phase_A2_GTEx_signif",
    source_path = f,
    archive_path = dst,
    status = "ok",
    size_kb = round(file.size(f) / 1024, 1),
    sha256 = digest(f, algo = "sha256", file = TRUE),
    copied_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  )
}

# Append to existing manifest
manifest_path <- file.path(ARCHIVE, "00_MANIFEST.csv")
if (file.exists(manifest_path)) {
  existing <- fread(manifest_path)
  existing[, copied_at := as.character(copied_at)]
  combined <- unique(rbindlist(list(existing, rbindlist(manifest_add)),
                                fill = TRUE),
                     by = c("source_path", "archive_path"))
  fwrite(combined, manifest_path)
  cat(sprintf("\nUpdated manifest: %s (%d entries total)\n",
              manifest_path, nrow(combined)))
}

cat("\n===== egenes extraction complete =====\n")
cat(sprintf("Final state: %d signif + %d egenes files in GTEX_DIR\n",
            length(list.files(GTEX_DIR, pattern = "signif_variant_gene_pairs")),
            length(final_egenes)))
