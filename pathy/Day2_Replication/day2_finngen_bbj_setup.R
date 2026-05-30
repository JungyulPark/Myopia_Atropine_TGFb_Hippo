# Day 2: FinnGen R10 + BBJ Replication Setup for 5 Causal Anchors
# This script sets up the lookup tables and API queries for the 5 lead SNPs.

library(dplyr)
library(readr)
library(httr)
library(jsonlite)

# 1. Define the 5 Anchor Lead SNPs
anchors <- data.frame(
  Gene = c("CD55", "RDH5", "CTNNB1", "FBN1", "TGFB1"),
  Lead_SNP = c("rs891376", "rs56108400", "rs1722846", "rs924816", "rs1963413"),
  Direction_in_UKB = c("Protective", "Risk", "Protective", "Risk", "Protective"),
  Expected_Beta_FinnGen_H3_MYOPIA = c("-", "+", "-", "+", "-"),
  stringsAsFactors = FALSE
)

cat("--- 5 Anchor SNPs for Replication ---\n")
print(anchors)

# 2. FinnGen R10 REST API Lookup Setup
# FinnGen endpoint for variant: https://r10.finngen.fi/api/variant/{variant}
# Phenotype for Myopia in FinnGen is typically: H3_MYOPIA or similar

query_finngen_variant <- function(snp) {
  url <- paste0("https://r10.finngen.fi/api/variant/", snp)
  # Uncomment the following lines to execute real API requests when network is available:
  # response <- GET(url)
  # if (status_code(response) == 200) {
  #   data <- fromJSON(content(response, "text", encoding = "UTF-8"))
  #   return(data)
  # } else {
  #   return(NULL)
  # }
  cat(sprintf("Prepared FinnGen R10 API URL for %s: %s\n", snp, url))
  return(url)
}

cat("\n--- Preparing FinnGen R10 API Queries ---\n")
finngen_urls <- sapply(anchors$Lead_SNP, query_finngen_variant)

# 3. BBJ (Biobank Japan) Lookup Setup
# BBJ summary statistics are usually downloaded or queried via PheWeb (http://jenger.riken.jp)
# Phenotype: Myopia (ICD10 codes H52.1)

cat("\n--- Preparing BBJ Lookup ---\n")
cat("BBJ summary statistics require manual lookup or downloading the full GWAS sumstats for Myopia.\n")
cat("Target file: BBJ_Myopia_SumStats.txt (to be downloaded from JENGER/PheWeb).\n")
cat("Extraction command template:\n")
for (snp in anchors$Lead_SNP) {
  cat(sprintf("grep -w '%s' BBJ_Myopia_SumStats.txt\n", snp))
}

# Save setup table
write_csv(anchors, "day2_replication_targets.csv")
cat("\nSaved replication targets to day2_replication_targets.csv\n")
