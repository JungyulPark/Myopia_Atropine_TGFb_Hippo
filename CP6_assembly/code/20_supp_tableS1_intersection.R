# ============================================================================
# 20_supp_tableS1_intersection.R (Phase 1: preview raw structure)
# Purpose: Inspect raw csv column names before building S1 docx
# Source: CP1/results/Step3_Intersection_Genes.csv
#       + CP1/results/Step3_Hub_Gene_Analysis.csv
# ============================================================================

required_pkgs <- c("readr", "dplyr")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
  }
}

library(readr)
library(dplyr)

Sys.setlocale("LC_ALL", "C")

cat("\n=== STEP 37.1: Supp Table S1 - raw structure preview ===\n")

# ----------------------------------------------------------------------------
# Paths
# ----------------------------------------------------------------------------
intersection_path <- "C:/Projectbulid/Myopia/CP1/results/Step3_Intersection_Genes.csv"
hub_path          <- "C:/Projectbulid/Myopia/CP1/results/Step3_Hub_Gene_Analysis.csv"

# ----------------------------------------------------------------------------
# Check existence
# ----------------------------------------------------------------------------
cat("\n--- File existence check ---\n")
cat("Intersection file exists:", file.exists(intersection_path), "\n")
cat("Hub file exists:        ", file.exists(hub_path), "\n")

if (!file.exists(intersection_path)) {
  stop("Cannot find Intersection file. Check path:\n  ", intersection_path)
}
if (!file.exists(hub_path)) {
  stop("Cannot find Hub file. Check path:\n  ", hub_path)
}

# ----------------------------------------------------------------------------
# Load
# ----------------------------------------------------------------------------
intersection_raw <- read_csv(intersection_path, show_col_types = FALSE)
hub_raw          <- read_csv(hub_path,          show_col_types = FALSE)

# ----------------------------------------------------------------------------
# Inspect
# ----------------------------------------------------------------------------
cat("\n--- Step3_Intersection_Genes.csv ---\n")
cat("N rows:", nrow(intersection_raw), "\n")
cat("Columns:\n")
print(names(intersection_raw))
cat("\nFirst 5 rows:\n")
print(head(intersection_raw, 5))

cat("\n\n--- Step3_Hub_Gene_Analysis.csv ---\n")
cat("N rows:", nrow(hub_raw), "\n")
cat("Columns:\n")
print(names(hub_raw))
cat("\nFirst 5 rows:\n")
print(head(hub_raw, 5))

# ----------------------------------------------------------------------------
# Quick verification of expected counts
# ----------------------------------------------------------------------------
cat("\n--- Expected counts verification ---\n")
cat("Intersection rows (expected 47):", nrow(intersection_raw), "\n")
cat("Hub rows                       :", nrow(hub_raw),          "\n")

cat("\n=== END OF STEP 37.1 (preview) ===\n")
cat("Send the printed columns + first 5 rows for review,\n")
cat("then v2 will build the full S1 docx with correct merge.\n")
