# ============================================================================
# 06_mvmr_step1_instrument_scoping.R (v2 - API fix)
# Purpose: Step 1 of MVMR formal attempt
# Changelog v2: Removed access_token argument (use environment variable instead)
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

# Set OpenGWAS token via environment (ieugwasr v1.0+ API)
opengwas_token <- Sys.getenv("OPENGWAS_JWT")
if (nchar(opengwas_token) < 10) {
  stop("OPENGWAS_JWT environment variable not set. Set token first.")
}

# Pass token via the new ieugwasr API
options(ieugwasr_jwt = opengwas_token)

cat("\n=== STEP 23A: TGFB1 INSTRUMENT SCOPING (v2) ===\n")
cat("ieugwasr version:", as.character(packageVersion("ieugwasr")), "\n")
cat("Token set:", nchar(opengwas_token), "characters\n")

EQTLGEN_ID <- "eqtl-a-ENSG00000105329"

thresholds <- c(5e-8, 5e-7, 5e-6, 5e-5)

results_summary <- data.frame(
  Threshold = thresholds,
  N_SNPs_raw = NA_integer_,
  N_SNPs_clumped = NA_integer_,
  Top_SNP = NA_character_,
  stringsAsFactors = FALSE
)

all_clumped_p5e6 <- NULL

for (i in seq_along(thresholds)) {
  thr <- thresholds[i]
  cat(sprintf("\n--- Trying P < %.0e ---\n", thr))
  
  result <- tryCatch({
    # Updated API: no access_token argument
    tgfb1_iv <- ieugwasr::tophits(
      id = EQTLGEN_ID,
      pval = thr,
      clump = 0,
      r2 = 0.001,
      kb = 10000
    )
    
    if (is.null(tgfb1_iv) || nrow(tgfb1_iv) == 0) {
      cat("No SNPs found at this threshold.\n")
      list(raw = 0, clumped = 0, top = NA, data = NULL)
    } else {
      n_raw <- nrow(tgfb1_iv)
      cat(sprintf("Raw SNPs: %d\n", n_raw))
      
      # Apply LD clumping
      clumped <- tryCatch({
        ieugwasr::ld_clump(
          dat = data.frame(
            rsid = tgfb1_iv$rsid,
            pval = tgfb1_iv$p,
            id = tgfb1_iv$id
          ),
          clump_kb = 10000,
          clump_r2 = 0.001,
          clump_p = thr,
          pop = "EUR"
        )
      }, error = function(e) {
        cat("Clumping error:", e$message, "\n")
        cat("Using raw SNPs as fallback (no clumping).\n")
        data.frame(rsid = tgfb1_iv$rsid, 
                   pval = tgfb1_iv$p, 
                   id = tgfb1_iv$id)
      })
      
      n_clumped <- nrow(clumped)
      cat(sprintf("Clumped/filtered SNPs: %d\n", n_clumped))
      
      top_snp <- if (n_clumped > 0) clumped$rsid[1] else NA
      if (n_clumped > 0) {
        cat(sprintf("Top SNP: %s (P=%.2e)\n", top_snp, clumped$pval[1]))
      }
      
      list(raw = n_raw, clumped = n_clumped, top = top_snp, data = clumped)
    }
  }, error = function(e) {
    cat(sprintf("ERROR at threshold %.0e: %s\n", thr, e$message))
    list(raw = NA, clumped = NA, top = NA, data = NULL)
  })
  
  results_summary$N_SNPs_raw[i] <- result$raw
  results_summary$N_SNPs_clumped[i] <- result$clumped
  results_summary$Top_SNP[i] <- as.character(result$top)
  
  if (thr == 5e-6 && !is.null(result$data) && nrow(result$data) > 0) {
    all_clumped_p5e6 <- result$data
  }
}

# Summary
cat("\n=== SUMMARY: TGFB1 Instrument Availability ===\n")
print(kable(results_summary, format = "pipe"))

# Save instruments at most relaxed threshold
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/data"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

if (!is.null(all_clumped_p5e6) && nrow(all_clumped_p5e6) > 0) {
  write_csv(all_clumped_p5e6,
            file.path(output_dir, "06_TGFB1_instruments_p5e6.csv"))
  cat(sprintf("\nSaved %d clumped instruments to 06_TGFB1_instruments_p5e6.csv\n",
              nrow(all_clumped_p5e6)))
}

# Decision logic
cat("\n=== MVMR FEASIBILITY DECISION ===\n")
n_at_5e8 <- ifelse(is.na(results_summary$N_SNPs_clumped[1]), 0,
                   results_summary$N_SNPs_clumped[1])
n_at_5e7 <- ifelse(is.na(results_summary$N_SNPs_clumped[2]), 0,
                   results_summary$N_SNPs_clumped[2])
n_at_5e6 <- ifelse(is.na(results_summary$N_SNPs_clumped[3]), 0,
                   results_summary$N_SNPs_clumped[3])

cat(sprintf("At P < 5e-8 (genome-wide):    %d SNPs\n", n_at_5e8))
cat(sprintf("At P < 5e-7 (suggestive):     %d SNPs\n", n_at_5e7))
cat(sprintf("At P < 5e-6 (very relaxed):   %d SNPs\n", n_at_5e6))

cat("\nDecision:\n")
if (n_at_5e8 >= 2) {
  cat(">> SCENARIO A: MVMR feasible at genome-wide significance\n")
  cat(">> Proceed to STEP 23B: Quality check\n")
} else if (n_at_5e7 >= 2) {
  cat(">> SCENARIO B: MVMR feasible at suggestive level\n")
} else if (n_at_5e6 >= 2) {
  cat(">> SCENARIO C: MVMR feasible only at relaxed threshold\n")
} else {
  cat(">> SCENARIO D: eQTLGen alone insufficient\n")
  cat(">> Need GTEx + pQTL alternatives\n")
}

cat("\n=== END OF STEP 23A v2 ===\n")
