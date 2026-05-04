# ============================================================================
# 16_true_LATS2_reanalysis.R
# Purpose: Re-analyze TRUE LATS2 (ENSG00000150457) MR
# Critical: Previous "LATS2" result was actually DLAT (ENSG00000150768)
# ============================================================================

required_pkgs <- c("readr", "dplyr", "TwoSampleMR", "knitr")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (pkg == "TwoSampleMR") {
      remotes::install_github("MRCIEU/TwoSampleMR")
    } else {
      install.packages(pkg, repos = "https://cran.r-project.org")
    }
  }
}

library(readr)
library(dplyr)
library(TwoSampleMR)
library(knitr)

Sys.setlocale("LC_ALL", "C")
set.seed(42)

cat("\n=== STEP 31.7: TRUE LATS2 RE-ANALYSIS ===\n")
cat("Date:", as.character(Sys.Date()), "\n")
cat("CRITICAL: Previous 'LATS2' was DLAT (ENSG00000150768)\n")
cat("True LATS2 = ENSG00000150457\n\n")

# Search for LATS2 in OpenGWAS
cat("--- 1. Search OpenGWAS for true LATS2 ---\n")
ao <- available_outcomes()

# Find by Ensembl ID
lats2_traits <- ao[grep("ENSG00000150457", ao$id), ]
cat("True LATS2 (ENSG00000150457) entries found:\n")
print(lats2_traits[, c("id", "trait")])

# Also search by gene symbol
lats2_by_symbol <- ao[grep("LATS2", ao$trait, ignore.case = TRUE), ]
cat("\nLATS2 by trait name search:\n")
print(lats2_by_symbol[, c("id", "trait")])

# DLAT verification
cat("\n--- 2. Verify DLAT (the wrong gene used previously) ---\n")
dlat_traits <- ao[grep("ENSG00000150768", ao$id), ]
print(dlat_traits[, c("id", "trait")])

# Try to extract instruments for true LATS2
cat("\n--- 3. Try true LATS2 MR analysis ---\n")
true_lats2_id <- "eqtl-a-ENSG00000150457"

# Try at multiple p-thresholds
for (p_threshold in c(5e-8, 5e-7, 5e-6, 5e-5)) {
  cat(sprintf("\nTrying p < %.0e ...\n", p_threshold))
  
  result <- tryCatch({
    inst <- extract_instruments(
      outcomes = true_lats2_id,
      p1 = p_threshold,
      clump = TRUE
    )
    if (!is.null(inst) && nrow(inst) > 0) {
      cat(sprintf("  SUCCESS: %d instruments found\n", nrow(inst)))
      cat("  SNPs:", paste(inst$SNP, collapse = ", "), "\n")
      
      # Calculate F-stat
      f_stats <- (inst$beta.exposure / inst$se.exposure)^2
      cat(sprintf("  F-statistics: %s\n", paste(round(f_stats, 1), collapse = ", ")))
      cat(sprintf("  Mean F: %.1f\n", mean(f_stats)))
      
      # Outcome data
      outcome_data <- extract_outcome_data(
        snps = inst$SNP,
        outcomes = "ukb-b-6353"
      )
      
      if (!is.null(outcome_data) && nrow(outcome_data) > 0) {
        # Harmonise + MR
        harmonized <- harmonise_data(inst, outcome_data)
        mr_result <- mr(harmonized, method_list = c("mr_ivw", "mr_wald_ratio"))
        cat("\n  --- TRUE LATS2 MR RESULTS ---\n")
        print(kable(mr_result[, c("method", "nsnp", "b", "se", "pval")], 
                    format = "pipe"))
      }
      
      # Save
      write_csv(inst, 
                sprintf("C:/Projectbulid/Myopia/CP6_assembly/data/16_true_LATS2_inst_p%.0e.csv", 
                        p_threshold))
      
      return(list(success = TRUE, p = p_threshold, n = nrow(inst)))
    } else {
      cat("  No instruments found at this threshold\n")
      return(list(success = FALSE, p = p_threshold))
    }
  }, error = function(e) {
    cat(sprintf("  ERROR: %s\n", e$message))
    return(list(success = FALSE, p = p_threshold, error = e$message))
  })
  
  if (!is.null(result$success) && result$success) {
    cat("\n>>> Stopping at first successful threshold\n")
    break
  }
}

cat("\n=== END OF STEP 31.7 ===\n")
