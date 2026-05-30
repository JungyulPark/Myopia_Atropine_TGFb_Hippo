# Day 2a: FinnGen manifest scan
library(readr)
library(dplyr)

# URL for FinnGen R12 manifest (Google Cloud Storage)
url <- "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv"

cat("Downloading FinnGen R12 manifest...\n")
temp_manifest <- tempfile()
tryCatch({
  download.file(url, temp_manifest, quiet = TRUE)
  manifest <- read_tsv(temp_manifest, show_col_types = FALSE)
  
  myopia_phenos <- manifest %>%
    filter(grepl("myopia", phenocode, ignore.case = TRUE) | grepl("myopia", trait, ignore.case = TRUE))
  
  if(nrow(myopia_phenos) > 0) {
    cat("\n[SUCCESS] Found myopia phenotypes in FinnGen R12:\n")
    print(myopia_phenos %>% select(phenocode, trait, num_cases, num_controls))
    write_csv(myopia_phenos, "finngen_myopia_phenos.csv")
    cat("Saved to finngen_myopia_phenos.csv\n")
  } else {
    cat("\n[INFO] No myopia phenotypes found in FinnGen R12 manifest.\n")
    cat("Honest Disclosure: FinnGen R12 disease-cohort design does not include myopia as primary endpoint.\n")
  }
}, error = function(e) {
  cat("\n[ERROR] accessing FinnGen manifest:", conditionMessage(e), "\n")
  cat("Please verify the manifest URL or check internet connection.\n")
})
