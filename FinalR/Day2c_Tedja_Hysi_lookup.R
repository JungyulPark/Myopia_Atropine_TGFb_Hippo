# Day 2c: Tedja 2018 + Hysi 2020 lookup
library(readr)
library(dplyr)
library(httr)

snps <- c("rs891376", "rs56108400", "rs1722846", "rs924816", "rs1963413")
cat("Target SNPs for Published Replication:\n", paste(snps, collapse=", "), "\n\n")

target_dir <- "C:/Projectbulid/Myopia/CP6_assembly/PathY/Day2_Replication"

lookup_snps <- function(df, snp_col, source_name) {
  if(is.null(df) || nrow(df) == 0) return(data.frame())
  if(snp_col %in% names(df)) {
    matches <- df[df[[snp_col]] %in% snps, ]
    if(nrow(matches) > 0) {
      cat(sprintf("[SUCCESS] Found %d exact matches in %s:\n", nrow(matches), source_name))
      print(matches)
      return(matches)
    } else {
      cat(sprintf("[INFO] No exact matches found in %s for the 5 lead SNPs.\n", source_name))
      return(data.frame())
    }
  } else {
    cat(sprintf("[WARNING] Column '%s' not found in %s.\n", snp_col, source_name))
    return(data.frame())
  }
}

tedja_file <- file.path(target_dir, "Tedja2018_lead_SNPs.csv")
hysi_file <- file.path(target_dir, "Hysi2020_lead_SNPs.csv")

cat("--- Tedja 2018 (N=160k, CREAM+23andMe+UKB) Lookup ---\n")
if(file.exists(tedja_file)) {
  tedja <- read_csv(tedja_file, show_col_types=FALSE)
  snp_col <- grep("snp|rsid|marker", names(tedja), ignore.case=TRUE, value=TRUE)[1]
  if(!is.na(snp_col)) lookup_snps(tedja, snp_col, "Tedja 2018")
} else {
  cat(sprintf("[PENDING] File %s not found. Please complete manual prep (download CSV).\n", tedja_file))
}

cat("\n--- Hysi 2020 (N=460k, UKB Refractive Error) Lookup ---\n")
if(file.exists(hysi_file)) {
  hysi <- read_csv(hysi_file, show_col_types=FALSE)
  snp_col <- grep("snp|rsid|marker", names(hysi), ignore.case=TRUE, value=TRUE)[1]
  if(!is.na(snp_col)) lookup_snps(hysi, snp_col, "Hysi 2020")
} else {
  cat(sprintf("[PENDING] File %s not found. Please complete manual prep (download CSV).\n", hysi_file))
}

token <- Sys.getenv("LDLINK_TOKEN")
if(nchar(token) > 0) {
  cat("\n[READY] LDLINK_TOKEN found. Ready for Day 3 LD proxy expansion if needed.\n")
} else {
  cat("\n[INFO] LDLINK_TOKEN not set. For Day 3, use: Sys.setenv(LDLINK_TOKEN='your_token').\n")
}
