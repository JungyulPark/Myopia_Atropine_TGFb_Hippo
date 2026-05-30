#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# Path Y-lite Step 0 - Inventory check
# =====================================================================
# Catalog every asset on the local machine before Path Y-lite begins.
# Output: 90_inventory_YYYYMMDD.csv -- single-file truth of what exists.
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
})

ROOT <- "C:/Projectbulid/Myopia"
OUT <- file.path(ROOT, "CP6_assembly", "phase_A2",
                 sprintf("90_inventory_%s.csv", format(Sys.Date(), "%Y%m%d")))

# --- Areas to scan ---
areas <- c(
  "CP6_assembly/data",
  "CP6_assembly/phase_A2",
  "CP6_assembly/phase_A2/56_raw_associations_v2",
  "CP6_assembly/phase_A2/gtex_v8_signif",
  "CP6_assembly/assets",
  "CP6_assembly/assets_v2",
  "CP6_assembly",
  "FinalR",
  "SUBMISSION",
  "SUBMISSION/tables",
  "SUBMISSION/figures",
  "SUBMISSION/scripts",
  "SUBMISSION/data",
  "SUBMISSION/manuscript"
)

# --- Patterns to flag as critical ---
critical_patterns <- list(
  "26_master_numbers"             = "Phase A core numbers (5 anchors) -- single source of truth",
  "55_phaseA2_TSS_coords"         = "Phase A2 TSS cache",
  "56_phaseA2_instruments_v2"     = "Phase A2 final instrument table (post 7-trap fix)",
  "57_phaseA2_MR_results"         = "Phase A2 MR Step 2 results (10 runs)",
  "58_phaseA2_anchors_summary"    = "Phase A2 anchor verdict (0 anchor)",
  "Master_Manuscript_v1"          = "Phase 4 manuscript v1",
  "MLIGHT_Asset_Index"            = "Asset index doc",
  "Network|STRING|intersect"      = "Phase B network output",
  "Permutation|perm"              = "Phase B permutation result",
  "MVMR|mvmr"                     = "MVMR with height result",
  "docking|FitDock|CB-Dock"       = "Docking results",
  "Coloc|coloc|PP_H"              = "Colocalization output",
  "CREAM|cream"                   = "CREAM replication"
)


cat("===== Path Y-lite Pre-flight Inventory =====\n")
cat(sprintf("Root: %s\n", ROOT))
cat(sprintf("Date: %s\n\n", Sys.Date()))

results <- list()
for (area in areas) {
  full <- file.path(ROOT, area)
  if (!dir.exists(full)) {
    cat(sprintf("[ ] %-50s : MISSING\n", area))
    next
  }
  files <- list.files(full, recursive = FALSE, full.names = TRUE)
  cat(sprintf("[X] %-50s : %d files/dirs\n", area, length(files)))
  for (f in files) {
    info <- file.info(f)
    rel <- sub(paste0(ROOT, "/"), "", f, fixed = TRUE)
    results[[length(results) + 1L]] <- data.table(
      area      = area,
      path      = rel,
      basename  = basename(f),
      is_dir    = info$isdir,
      size_kb   = round(info$size / 1024, 1),
      mtime     = format(info$mtime, "%Y-%m-%d %H:%M")
    )
  }
}

inv <- rbindlist(results, fill = TRUE)
fwrite(inv, OUT)
cat(sprintf("\nWrote inventory: %s (%d entries)\n\n", OUT, nrow(inv)))


# --- Check for critical assets ---
cat("===== Critical asset presence check =====\n")
for (i in seq_along(critical_patterns)) {
  pat <- names(critical_patterns)[i]
  desc <- critical_patterns[[i]]
  hits <- inv[grepl(pat, basename, ignore.case = TRUE)]
  if (nrow(hits) == 0) {
    cat(sprintf("[!] MISSING: %s\n    %s\n", pat, desc))
  } else {
    cat(sprintf("[OK]    %s -- %d file(s)\n", pat, nrow(hits)))
    for (j in seq_len(min(3, nrow(hits)))) {
      cat(sprintf("        %s (%.1f KB, %s)\n",
                  hits$path[j], hits$size_kb[j], hits$mtime[j]))
    }
  }
}


# --- Phase A2 raw associations check (75 expected: 37 gene x 2 tissue) ---
raw_dir <- file.path(ROOT, "CP6_assembly/phase_A2/56_raw_associations_v2")
if (dir.exists(raw_dir)) {
  raw_files <- list.files(raw_dir, pattern = "csv\\.gz$",
                          full.names = FALSE)
  cat(sprintf("\n===== Phase A2 raw associations =====\n"))
  cat(sprintf("Found %d raw association files (expected up to 74)\n",
              length(raw_files)))
  if (length(raw_files) < 30) {
    cat("[!] Fewer than 30 -- many gene-tissue pairs had no SNPs.\n")
  }
}


# --- GTEx signif files check ---
gtex_dir <- file.path(ROOT, "CP6_assembly/phase_A2/gtex_v8_signif")
if (dir.exists(gtex_dir)) {
  gtex_files <- list.files(gtex_dir, pattern = "txt\\.gz$",
                           full.names = FALSE)
  cat(sprintf("\n===== GTEx v8 signif files =====\n"))
  cat(sprintf("Found %d files (expected 22 = 11 tissue x 2 file types)\n",
              length(gtex_files)))
}

cat("\n===== Inventory complete =====\n")
cat(sprintf("Review: %s\n", OUT))
