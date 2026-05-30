#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# Path Y-lite Step B - Archive Lock
# =====================================================================
# Freeze every analysis output produced through Phase A / A2 / B /
# Phase 4 into a permanent ARCHIVE_<date>/ folder.  After this runs,
# Path Y-lite work begins and never overwrites the originals.
#
# Strategy:
#   1. Create ARCHIVE_<date>/ (date-stamped, immutable by convention)
#   2. Copy (not move) every file matching a critical pattern
#   3. Generate manifest CSV with hash, size, source path, timestamp
#   4. Print summary so user can verify nothing was missed
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(digest)
})

ROOT       <- "C:/Projectbulid/Myopia"
DATE_TAG   <- format(Sys.Date(), "%Y%m%d")
ARCHIVE    <- file.path(ROOT, "CP6_assembly", sprintf("ARCHIVE_%s", DATE_TAG))
MANIFEST   <- file.path(ARCHIVE, "00_MANIFEST.csv")
LOG        <- file.path(ARCHIVE, "00_archive_log.txt")

dir.create(ARCHIVE, showWarnings = FALSE, recursive = TRUE)

# Sub-folders inside ARCHIVE for organization
sub_dirs <- c(
  "phase_A_5anchors",
  "phase_A2_multitissue",
  "phase_A2_GTEx_signif",
  "phase_A2_raw_associations",
  "phase_B_network_docking",
  "phase_4_manuscript_v1",
  "scripts_history",
  "decisions_log"
)
for (sd in sub_dirs) {
  dir.create(file.path(ARCHIVE, sd), showWarnings = FALSE, recursive = TRUE)
}

cat("===== Path Y-lite Step B - Archive Lock =====\n")
cat(sprintf("Date tag: %s\n", DATE_TAG))
cat(sprintf("Archive : %s\n\n", ARCHIVE))


# =====================================================================
# Asset categories with copy rules
# =====================================================================

asset_rules <- list(
  list(
    target = "phase_A_5anchors",
    sources = c(
      file.path(ROOT, "CP6_assembly/data/26_master_numbers_v3.csv"),
      file.path(ROOT, "CP6_assembly/data/C2_MVMR_results.csv"),
      file.path(ROOT, "CP6_assembly/data/C2_MVMR_decomposition.csv"),
      file.path(ROOT, "CP6_assembly/data/CP2_MVMR_results.csv")
    ),
    pattern_dirs = c(
      file.path(ROOT, "CP6_assembly/data")
    ),
    patterns = c("CREAM", "Coloc", "PP_H", "MVMR", "5_anchor")
  ),
  list(
    target  = "phase_A2_multitissue",
    sources = c(
      file.path(ROOT, "CP6_assembly/phase_A2/55_phaseA2_TSS_coords.csv"),
      file.path(ROOT, "CP6_assembly/phase_A2/56_phaseA2_instruments_v2.csv"),
      file.path(ROOT, "CP6_assembly/phase_A2/57_phaseA2_MR_results.csv"),
      file.path(ROOT, "CP6_assembly/phase_A2/58_phaseA2_anchors_summary.csv"),
      file.path(ROOT, "CP6_assembly/phase_A2/59_diagnostic_5gene.csv"),
      file.path(ROOT, "CP6_assembly/phase_A2/60_gtex_portal_sanity.csv"),
      file.path(ROOT, "CP6_assembly/phase_A2/61_endpoint_test.csv"),
      file.path(ROOT, "CP6_assembly/data/phaseA2_gene_tissue_map_v2.csv"),
      file.path(ROOT, "CP6_assembly/data/gene_to_ensg.csv")
    ),
    pattern_dirs = c(),
    patterns = c()
  ),
  list(
    target  = "phase_A2_raw_associations",
    sources = c(),
    pattern_dirs = c(
      file.path(ROOT, "CP6_assembly/phase_A2/56_raw_associations_v2")
    ),
    patterns = c("\\.csv\\.gz$")
  ),
  list(
    target  = "phase_A2_GTEx_signif",
    sources = c(),
    pattern_dirs = c(
      file.path(ROOT, "CP6_assembly/phase_A2/gtex_v8_signif")
    ),
    patterns = c("\\.txt\\.gz$")
  ),
  list(
    target  = "phase_B_network_docking",
    sources = c(),
    pattern_dirs = c(
      file.path(ROOT, "CP6_assembly/data"),
      file.path(ROOT, "CP6_assembly")
    ),
    patterns = c("STRING", "intersect", "Permutation",
                 "C1_Permutation", "docking", "FitDock", "CB-Dock")
  ),
  list(
    target  = "phase_4_manuscript_v1",
    sources = c(),
    pattern_dirs = c(
      file.path(ROOT, "CP6_assembly"),
      file.path(ROOT, "CP6_assembly/manuscript")
    ),
    patterns = c("Master_Manuscript", "Asset_Index", "Discussion_v",
                 "Introduction_v", "MLIGHT_Literature")
  ),
  list(
    target  = "scripts_history",
    sources = c(),
    pattern_dirs = c(
      file.path(ROOT, "FinalR")
    ),
    patterns = c("Phase_A2_", "\\.R$")
  )
)


# =====================================================================
# Copy + manifest
# =====================================================================

manifest_rows <- list()

copy_and_record <- function(src, target_dir, category) {
  if (!file.exists(src)) return(NULL)
  dst <- file.path(ARCHIVE, target_dir, basename(src))
  if (file.exists(dst)) {
    return(list(status = "already_archived",
                src = src, dst = dst, category = category))
  }
  ok <- tryCatch(file.copy(src, dst, overwrite = FALSE),
                 error = function(e) FALSE)
  if (!ok) {
    return(list(status = "copy_failed",
                src = src, dst = dst, category = category))
  }
  list(status = "ok", src = src, dst = dst, category = category)
}

for (rule in asset_rules) {
  cat(sprintf("--- %s ---\n", rule$target))
  count <- 0L

  # Direct sources
  for (src in rule$sources) {
    res <- copy_and_record(src, rule$target, rule$target)
    if (!is.null(res)) {
      manifest_rows[[length(manifest_rows) + 1L]] <- data.table(
        category    = res$category,
        source_path = res$src,
        archive_path = res$dst,
        status      = res$status,
        size_kb     = if (file.exists(res$src))
                        round(file.size(res$src) / 1024, 1)
                      else NA_real_,
        sha256      = if (file.exists(res$src))
                        digest(res$src, algo = "sha256", file = TRUE)
                      else NA_character_,
        copied_at   = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
      )
      count <- count + 1L
    }
  }

  # Pattern-based scan
  for (dir in rule$pattern_dirs) {
    if (!dir.exists(dir)) next
    files <- list.files(dir, recursive = TRUE, full.names = TRUE)
    for (f in files) {
      if (file.info(f)$isdir) next
      keep <- FALSE
      for (pat in rule$patterns) {
        if (grepl(pat, basename(f), ignore.case = TRUE)) {
          keep <- TRUE
          break
        }
      }
      if (!keep) next
      res <- copy_and_record(f, rule$target, rule$target)
      if (!is.null(res)) {
        manifest_rows[[length(manifest_rows) + 1L]] <- data.table(
          category    = res$category,
          source_path = res$src,
          archive_path = res$dst,
          status      = res$status,
          size_kb     = round(file.size(res$src) / 1024, 1),
          sha256      = digest(res$src, algo = "sha256", file = TRUE),
          copied_at   = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
        )
        count <- count + 1L
      }
    }
  }
  cat(sprintf("  archived: %d files\n", count))
}


# =====================================================================
# Write manifest
# =====================================================================

if (length(manifest_rows) > 0) {
  mf <- rbindlist(manifest_rows, fill = TRUE)
  fwrite(mf, MANIFEST)
  cat(sprintf("\nManifest: %s\n", MANIFEST))
  cat(sprintf("Total archived: %d files\n", nrow(mf)))
  cat("\nBy category:\n")
  print(mf[, .N, by = category])
  cat("\nBy status:\n")
  print(mf[, .N, by = status])
} else {
  cat("\n[!] No files archived. Check source paths.\n")
}


# =====================================================================
# Write log
# =====================================================================

log_text <- c(
  sprintf("M-LIGHT Path Y-lite Archive Lock"),
  sprintf("Date: %s", Sys.time()),
  sprintf("Archive root: %s", ARCHIVE),
  "",
  sprintf("Total files archived: %d", length(manifest_rows)),
  "",
  "After this archive lock:",
  "  - The ARCHIVE_<date> folder is the SINGLE SOURCE OF TRUTH for",
  "    all Phase A, A2, B, and Phase 4 results.",
  "  - Path Y-lite work proceeds in fresh PathY/ subfolders without",
  "    touching the archived originals.",
  "  - All future scripts read from this archive and write to PathY/.",
  "",
  "Recovery:",
  "  - Every file has SHA-256 hash recorded in 00_MANIFEST.csv.",
  "  - Original source paths preserved for auditing.",
  ""
)
writeLines(log_text, LOG)
cat(sprintf("\nLog: %s\n", LOG))

cat("\n===== Archive lock complete =====\n")
cat("Next: review 00_MANIFEST.csv before starting Path Y-lite Day 1.\n")
