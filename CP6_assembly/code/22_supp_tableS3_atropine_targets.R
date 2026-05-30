# ============================================================================
# 22_supp_tableS3_atropine_targets.R (Phase 1: preview)
# Purpose: Inspect CTD atropine raw structure before building S3
# Source: CP1/gene/CTD_D001285_genes.csv (106 unique genes)
#       + CP1/gene/CTD_D001285_ixns.csv (199 interactions)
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

cat("\n=== STEP 37.4 (Phase 1): CTD Atropine raw structure ===\n")

# ----------------------------------------------------------------------------
# Paths
# ----------------------------------------------------------------------------
genes_path <- "C:/Projectbulid/Myopia/CP1/gene/CTD_D001285_genes_20260410045913.csv"
ixns_path  <- "C:/Projectbulid/Myopia/CP1/gene/CTD_D001285_ixns_20260410045907.csv"
intersection_path <- "C:/Projectbulid/Myopia/CP1/results/Step3_Intersection_Genes.csv"

cat("\n--- File existence check ---\n")
cat("Genes file:       ", file.exists(genes_path),       "\n")
cat("Ixns file:        ", file.exists(ixns_path),        "\n")
cat("Intersection file:", file.exists(intersection_path), "\n")

# ----------------------------------------------------------------------------
# Genes csv (106 rows expected)
# ----------------------------------------------------------------------------
genes_raw <- read_csv(genes_path, show_col_types = FALSE)
cat("\n--- CTD_D001285_genes.csv ---\n")
cat("N rows:", nrow(genes_raw), "\n")
cat("Columns:\n")
print(names(genes_raw))
cat("\nFirst 5 rows:\n")
print(head(genes_raw, 5))

# ----------------------------------------------------------------------------
# Ixns csv (199 rows expected)
# ----------------------------------------------------------------------------
ixns_raw <- read_csv(ixns_path, show_col_types = FALSE)
cat("\n--- CTD_D001285_ixns.csv ---\n")
cat("N rows:", nrow(ixns_raw), "\n")
cat("Columns:\n")
print(names(ixns_raw))
cat("\nFirst 3 rows:\n")
print(head(ixns_raw, 3))

# ----------------------------------------------------------------------------
# Distinct interaction types (binding/inhibition/activation/expression)
# ----------------------------------------------------------------------------
if ("Interaction Actions" %in% names(ixns_raw)) {
  action_col <- "Interaction Actions"
} else if ("Interaction_Actions" %in% names(ixns_raw)) {
  action_col <- "Interaction_Actions"
} else {
  action_col <- NULL
}

if (!is.null(action_col)) {
  cat("\n--- Top 10 interaction action types ---\n")
  ixns_raw %>%
    count(.data[[action_col]], sort = TRUE) %>%
    head(10) %>%
    print()
}

# ----------------------------------------------------------------------------
# Quick check: 47 intersection in 106 genes?
# ----------------------------------------------------------------------------
intersection <- read_csv(intersection_path, show_col_types = FALSE)
cat("\n--- Cross-check: 47 intersection vs 106 CTD genes ---\n")
gene_col_genes <- if ("Gene Symbol" %in% names(genes_raw)) "Gene Symbol" else "Gene_Symbol"
ctd_genes <- genes_raw[[gene_col_genes]]
intersect_ctd <- intersect(intersection$Gene, ctd_genes)
cat("Genes in BOTH intersection AND CTD:", length(intersect_ctd), "\n")
cat("Genes in intersection NOT in CTD :", 
    length(setdiff(intersection$Gene, ctd_genes)), "\n")
if (length(setdiff(intersection$Gene, ctd_genes)) > 0) {
  cat("These genes are NOT in CTD (likely from DrugBank/SwissTarget):\n")
  print(setdiff(intersection$Gene, ctd_genes))
}

cat("\n=== END OF Phase 1 (preview) ===\n")
cat("Send the printed columns + first rows for review.\n")
