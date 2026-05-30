# ============================================================================
# 24_supp_tableS4_phenoscanner.R (Phase 1: preview)
# Purpose: Inspect PhenoScanner raw before building S4
# Source: CP3/results/PhenoScanner_pleiotropy.csv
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

cat("\n=== STEP 37.5 Phase 1: PhenoScanner raw preview ===\n")

# ----------------------------------------------------------------------------
# Path
# ----------------------------------------------------------------------------
ps_path <- "C:/Projectbulid/Myopia/CP3/results/PhenoScanner_pleiotropy.csv"

cat("\n--- File existence check ---\n")
cat("PhenoScanner file:", file.exists(ps_path), "\n")

# ----------------------------------------------------------------------------
# Load
# ----------------------------------------------------------------------------
ps_raw <- read_csv(ps_path, show_col_types = FALSE)

cat("\n--- PhenoScanner_pleiotropy.csv ---\n")
cat("N rows:", nrow(ps_raw), "\n")
cat("Columns:\n")
print(names(ps_raw))

cat("\nFirst 10 rows:\n")
print(head(ps_raw, 10))

# ----------------------------------------------------------------------------
# Distinct SNPs
# ----------------------------------------------------------------------------
cat("\n--- Distinct SNPs ---\n")
snp_col <- intersect(c("SNP", "snp", "rsid", "rsID", "Variant"), names(ps_raw))
if (length(snp_col) > 0) {
  cat("SNP column:", snp_col[1], "\n")
  unique_snps <- unique(ps_raw[[snp_col[1]]])
  cat("N unique SNPs:", length(unique_snps), "\n")
  print(unique_snps)
}

# ----------------------------------------------------------------------------
# Distinct genes (if Gene column)
# ----------------------------------------------------------------------------
cat("\n--- Distinct genes ---\n")
gene_col <- intersect(c("Gene", "gene", "Exposure"), names(ps_raw))
if (length(gene_col) > 0) {
  cat("Gene column:", gene_col[1], "\n")
  unique_genes <- unique(ps_raw[[gene_col[1]]])
  cat("N unique genes:", length(unique_genes), "\n")
  print(unique_genes)
}

# ----------------------------------------------------------------------------
# Top traits if any
# ----------------------------------------------------------------------------
trait_col <- intersect(c("trait", "Trait", "phenotype", "Phenotype"),
                        names(ps_raw))
if (length(trait_col) > 0) {
  cat("\n--- Top 15 most-frequent pleiotropic traits ---\n")
  ps_raw %>%
    count(.data[[trait_col[1]]], sort = TRUE) %>%
    head(15) %>%
    print()
}

cat("\n=== END OF Phase 1 (preview) ===\n")
cat("Send the printed columns + first rows for review.\n")
