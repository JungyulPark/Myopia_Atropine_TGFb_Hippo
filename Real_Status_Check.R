# ===== M-LIGHT Project Real Status Check =====
# Goal: verify which results actually exist on local disk

ROOT <- "C:/Projectbulid/Myopia"

# 1. Check core data files
core_files <- c(
  "CP6_assembly/data/26_master_numbers_v3.csv",
  "CP6_assembly/data/43_coloc_results.csv",
  "CP6_assembly/data/A3Q1d_summary.txt",
  "CP6_assembly/data/gene_to_ensg.csv",
  "CP6_assembly/data/18_Figure3_PanelC_CREAM.csv",
  "CP6_assembly/data/12_MVMR_delta_method_results.csv"
)

cat("===== Core file existence check =====\n")
for (f in core_files) {
  full <- file.path(ROOT, f)
  exists <- file.exists(full)
  size <- if (exists) round(file.size(full)/1024, 1) else NA
  cat(sprintf("[%s] %s  (%.1f KB)\n",
              if (exists) "Y" else "N",
              f,
              if (is.na(size)) 0 else size))
}

# 2. List all CSV files under data/
cat("\n===== All CSV files in data/ =====\n")
data_dir <- file.path(ROOT, "CP6_assembly/data")
if (dir.exists(data_dir)) {
  csvs <- list.files(data_dir, pattern = "\\.csv$",
                     recursive = TRUE, full.names = FALSE)
  cat(sprintf("Total CSVs: %d\n", length(csvs)))
  for (c in head(csvs, 30)) cat("  ", c, "\n")
}

# 3. Check if Phase A2 folder exists
phaseA2 <- file.path(ROOT, "CP6_assembly/phase_A2")
cat(sprintf("\nPhase A2 folder exists: %s\n", dir.exists(phaseA2)))
if (dir.exists(phaseA2)) {
  cat(sprintf("Files in phase_A2: %d\n",
              length(list.files(phaseA2, recursive = TRUE))))
}

# 4. Check if PathY folder exists
pathY <- file.path(ROOT, "CP6_assembly/PathY")
cat(sprintf("\nPathY folder exists: %s\n", dir.exists(pathY)))

cat("\n===== DONE - paste this output to Claude =====\n")
