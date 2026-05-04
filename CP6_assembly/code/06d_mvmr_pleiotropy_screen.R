# ============================================================================
# 06d_mvmr_pleiotropy_screen.R
# Purpose: STEP 23A-4 - Screen 15 trans-pQTL SNPs for horizontal pleiotropy
# Author: Park Jungyul
# Date: 2026-04-30
# ============================================================================

required_pkgs <- c("readr", "dplyr", "ieugwasr", "knitr")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
  }
}

library(readr)
library(dplyr)
library(ieugwasr)
library(knitr)

Sys.setlocale("LC_ALL", "C")
set.seed(42)

opengwas_token <- Sys.getenv("OPENGWAS_JWT")
options(ieugwasr_jwt = opengwas_token)

cat("\n=== STEP 23A-4: TRANS-pQTL PLEIOTROPY SCREEN ===\n")

# ---- 1. Load 15 pQTL SNPs ----
pqtl_snps <- read_csv("C:/Projectbulid/Myopia/CP6_assembly/data/06c_pQTL_TGFB1_clumped_full.csv",
                       show_col_types = FALSE)
cat(sprintf("Loaded %d trans-pQTL SNPs\n", nrow(pqtl_snps)))

snp_list <- pqtl_snps$rsid

# ---- 2. PhenoScanner-style lookup via OpenGWAS ----
cat("\n--- Querying associations for each SNP ---\n")

# Myopia-relevant trait IDs in OpenGWAS
relevant_traits <- list(
  myopia = "ukb-b-6353",
  height = "ukb-b-10787",
  education = "ieu-a-1239",      # SSGAC educational attainment
  bmi = "ukb-b-19953",
  cad = "ebi-a-GCST003116",      # Coronary artery disease
  diabetes_t2 = "ebi-a-GCST006867",
  intelligence = "ebi-a-GCST006269"
)

pleio_results <- data.frame(
  SNP = character(),
  Trait = character(),
  Beta = numeric(),
  SE = numeric(),
  P = numeric(),
  stringsAsFactors = FALSE
)

for (trait_name in names(relevant_traits)) {
  trait_id <- relevant_traits[[trait_name]]
  cat(sprintf("\n>> Querying %s (%s)\n", trait_name, trait_id))
  
  result <- tryCatch({
    ieugwasr::associations(
      variants = snp_list,
      id = trait_id
    )
  }, error = function(e) {
    cat("  ERROR:", e$message, "\n")
    NULL
  })
  
  if (!is.null(result) && nrow(result) > 0) {
    cat(sprintf("  Found %d associations\n", nrow(result)))
    
    # Significant ones
    sig <- result %>% filter(p < 5e-6)
    if (nrow(sig) > 0) {
      cat(sprintf("  Significant (P<5e-6): %d\n", nrow(sig)))
      cat(sprintf("  SNPs: %s\n", paste(sig$rsid, collapse = ", ")))
      
      pleio_results <- rbind(pleio_results,
                              data.frame(
                                SNP = sig$rsid,
                                Trait = trait_name,
                                Beta = sig$beta,
                                SE = sig$se,
                                P = sig$p,
                                stringsAsFactors = FALSE
                              ))
    }
  }
}

# ---- 3. Summary ----
cat("\n=== PLEIOTROPY SUMMARY ===\n")
if (nrow(pleio_results) > 0) {
  print(kable(pleio_results, format = "pipe", digits = 4))
  
  # Per-SNP count of pleiotropic traits
  cat("\n--- SNPs by # of pleiotropic traits ---\n")
  snp_counts <- pleio_results %>% 
    group_by(SNP) %>% 
    summarise(N_pleio_traits = n(), 
              Traits = paste(Trait, collapse = ", "))
  print(kable(snp_counts, format = "pipe"))
  
  # Identify "clean" SNPs (no pleiotropy)
  pleio_snps <- unique(pleio_results$SNP)
  clean_snps <- setdiff(snp_list, pleio_snps)
  
  cat(sprintf("\nClean SNPs (no detected pleiotropy): %d / %d\n",
              length(clean_snps), length(snp_list)))
  if (length(clean_snps) > 0) {
    cat("Clean SNPs:", paste(clean_snps, collapse = ", "), "\n")
  }
} else {
  cat(">> No significant pleiotropy detected for any SNP\n")
  cat(">> All 15 trans-pQTLs are usable for MVMR\n")
  clean_snps <- snp_list
}

# Save
write_csv(pleio_results, 
          "C:/Projectbulid/Myopia/CP6_assembly/data/06d_pleiotropy_screen.csv")
write_csv(data.frame(SNP = clean_snps),
          "C:/Projectbulid/Myopia/CP6_assembly/data/06d_clean_pQTL_for_MVMR.csv")

# ---- 4. Decision ----
cat("\n=== MVMR DECISION ===\n")
n_clean <- length(clean_snps)
cat(sprintf("Clean trans-pQTLs available for MVMR: %d\n", n_clean))

if (n_clean >= 5) {
  cat(">> MVMR FEASIBLE with sufficient instruments\n")
  cat(">> Proceed to STEP 23B: MVMR formal execution\n")
} else if (n_clean >= 2) {
  cat(">> MVMR feasible but with limited power\n")
  cat(">> Sensitivity analyses essential\n")
} else {
  cat(">> Trans-pQTL approach insufficient after pleiotropy filtering\n")
  cat(">> Confirm manuscript's current limitation\n")
}

cat("\n=== END OF STEP 23A-4 ===\n")
