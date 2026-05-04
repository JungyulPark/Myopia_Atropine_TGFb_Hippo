# ============================================================================
# 12_mvmr_delta_ci.R
# Purpose: Delta method calculation of 95% CI and P-values for
#          height-adjusted MVMR direct/indirect effects
# Author: Park Jungyul
# Date: 2026-05-04
# Method: Delta method (Taylor series expansion) using msm::deltamethod
# ============================================================================

required_pkgs <- c("readr", "dplyr", "TwoSampleMR", "msm", "knitr")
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
library(msm)
library(knitr)

Sys.setlocale("LC_ALL", "C")
set.seed(42)

# OpenGWAS token from previous run
Sys.setenv(OPENGWAS_JWT = "eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiJvcGhqeXBAbmF2ZXIuY29tIiwiaWF0IjoxNzc3NTEwODM4LCJleHAiOjE3Nzg3MjA0Mzh9.VYr7lrDlxJdlsm_NFv0E2t1VgD8W2MbTca3khGjzAcbXjpglQ1hLmjcqtwXutag9CisL2Pb2_XT3PeErjVkjgxwcATIK5RoW_PJFRTT8G-E3evMiY2Tv83HlguYlpGL29s-YwVapw34E-23c5jY66br_5fs_iFnO6ERvObrtcAt2FMTdzLmymc7wdvUOQJMq7n6tC2wz48vG0RtVFmBDJGBCH_nicb012qn3V2dXYndYWkUI4xHVe2SMvQ5m0wrHzJ7zsWfjCTNSCnZJRCSJNIWJFmhHubBgVImFenPbG6gpW5_c_QoWyYai5-orQYBre8XX-er_WN2gS2yNTPx9UA")

cat("\n=== STEP 31.5: Delta Method CI for MVMR Mediation ===\n")
cat("Date:", as.character(Sys.Date()), "\n\n")

# ============================================================================
# 1. Load instrument and outcome data
# ============================================================================
cat("--- 1. Loading instrument: rs1963413 (TGFB1 cis-eQTL) ---\n")

snp_id <- "rs1963413"

cat("  Extracting TGFB1 effect (eQTLGen)...\n")
tgfb1_data <- extract_outcome_data(snps = snp_id, outcomes = "eqtl-a-ENSG00000105329")

cat("  Extracting Height effect (UKB)...\n")
height_data <- extract_outcome_data(snps = snp_id, outcomes = "ukb-b-10787")

cat("  Extracting Myopia effect (UKB)...\n")
myopia_data <- extract_outcome_data(snps = snp_id, outcomes = "ukb-b-6353")

cat("  Estimating Height -> Myopia causal effect...\n")
height_exp <- extract_instruments("ukb-b-10787", p1 = 5e-8, clump = TRUE)
height_to_myopia_outcome <- extract_outcome_data(snps = height_exp$SNP, outcomes = "ukb-b-6353")
height_myopia_harmonized <- harmonise_data(exposure_dat = height_exp, outcome_dat = height_to_myopia_outcome)
height_myopia_mr <- mr(height_myopia_harmonized, method_list = c("mr_ivw"))

# ============================================================================
# 2. Extract beta and SE values
# ============================================================================
cat("\n--- 2. Extracted parameters ---\n")

beta_xz <- tgfb1_data$beta.outcome[1]
se_xz <- tgfb1_data$se.outcome[1]

beta_hz <- height_data$beta.outcome[1]
se_hz <- height_data$se.outcome[1]

beta_yz <- myopia_data$beta.outcome[1]
se_yz <- myopia_data$se.outcome[1]

beta_hy <- height_myopia_mr$b[1]
se_hy <- height_myopia_mr$se[1]

cat(sprintf("  beta_xz (SNP -> TGFB1):  %.4f (SE %.4f)\n", beta_xz, se_xz))
cat(sprintf("  beta_hz (SNP -> Height): %.6f (SE %.6f)\n", beta_hz, se_hz))
cat(sprintf("  beta_yz (SNP -> Myopia): %.6f (SE %.6f)\n", beta_yz, se_yz))
cat(sprintf("  beta_hy (Height -> Myopia): %.4f (SE %.4f)\n", beta_hy, se_hy))

# ============================================================================
# 3. Calculate effects + Delta method SE
# ============================================================================
cat("\n--- 3. Effect estimates + Delta method ---\n")

mean_vec <- c(beta_xz, beta_hz, beta_yz, beta_hy)
cov_mat <- diag(c(se_xz^2, se_hz^2, se_yz^2, se_hy^2))

formula_total <- ~ x3 / x1
beta_total <- beta_yz / beta_xz
se_total <- deltamethod(formula_total, mean_vec, cov_mat)

formula_indirect <- ~ (x2 / x1) * x4
beta_indirect <- (beta_hz / beta_xz) * beta_hy
se_indirect <- deltamethod(formula_indirect, mean_vec, cov_mat)

formula_direct <- ~ (x3 / x1) - (x2 / x1) * x4
beta_direct <- beta_total - beta_indirect
se_direct <- deltamethod(formula_direct, mean_vec, cov_mat)

# ============================================================================
# 4. CI and P-values
# ============================================================================
cat("\n--- 4. 95% CI and P-values ---\n")

calc_ci_p <- function(beta, se) {
  ci_low <- beta - 1.96 * se
  ci_high <- beta + 1.96 * se
  z <- beta / se
  p <- 2 * pnorm(-abs(z))
  return(list(ci_low = ci_low, ci_high = ci_high, z = z, p = p))
}

total_stats <- calc_ci_p(beta_total, se_total)
indirect_stats <- calc_ci_p(beta_indirect, se_indirect)
direct_stats <- calc_ci_p(beta_direct, se_direct)

formula_prop <- ~ ((x2 / x1) * x4) / (x3 / x1)
proportion <- beta_indirect / beta_total
se_proportion <- deltamethod(formula_prop, mean_vec, cov_mat)
prop_stats <- calc_ci_p(proportion, se_proportion)

direct_proportion <- beta_direct / beta_total
formula_direct_prop <- ~ ((x3/x1) - (x2/x1)*x4) / (x3/x1)
se_direct_prop <- deltamethod(formula_direct_prop, mean_vec, cov_mat)
direct_prop_stats <- calc_ci_p(direct_proportion, se_direct_prop)

sobel_z <- beta_indirect / se_indirect
sobel_p <- 2 * pnorm(-abs(sobel_z))

# ============================================================================
# 5. Print results
# ============================================================================
cat("\n=== RESULTS: Mediation analysis with Delta method ===\n\n")

results_table <- data.frame(
  Effect = c("Total effect (beta_total)",
             "Direct effect (beta_direct, height-adjusted)",
             "Indirect effect via height (beta_indirect)",
             "Direct effect proportion",
             "Indirect effect proportion (mediated)"),
  Estimate = round(c(beta_total, beta_direct, beta_indirect, 
                     direct_proportion * 100, proportion * 100), 4),
  SE = round(c(se_total, se_direct, se_indirect, 
               se_direct_prop * 100, se_proportion * 100), 4),
  CI_low = round(c(total_stats$ci_low, direct_stats$ci_low, indirect_stats$ci_low,
                   direct_prop_stats$ci_low * 100, prop_stats$ci_low * 100), 4),
  CI_high = round(c(total_stats$ci_high, direct_stats$ci_high, indirect_stats$ci_high,
                    direct_prop_stats$ci_high * 100, prop_stats$ci_high * 100), 4),
  P_value = c(format.pval(total_stats$p, digits = 3),
              format.pval(direct_stats$p, digits = 3),
              format.pval(indirect_stats$p, digits = 3),
              format.pval(direct_prop_stats$p, digits = 3),
              format.pval(prop_stats$p, digits = 3))
)

print(kable(results_table, format = "pipe"))

cat("\n--- Sobel test for indirect effect ---\n")
cat(sprintf("Sobel Z = %.3f, P = %.4f\n", sobel_z, sobel_p))
if (sobel_p < 0.05) {
  cat(sprintf("Interpretation: P = %.4f < 0.05 indicates significant indirect mediation through height.\n", sobel_p))
  cat(sprintf("However, the magnitude is small (mediation proportion = %.1f%%).\n", proportion * 100))
} else {
  cat(sprintf("Interpretation: P = %.4f; no significant mediation detected.\n", sobel_p))
}

# ============================================================================
# 6. Save outputs
# ============================================================================
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/data"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

write_csv(results_table, file.path(output_dir, "12_MVMR_delta_method_results.csv"))

raw_params <- data.frame(
  Parameter = c("beta_xz", "se_xz", "beta_hz", "se_hz", "beta_yz", "se_yz", "beta_hy", "se_hy"),
  Value = c(beta_xz, se_xz, beta_hz, se_hz, beta_yz, se_yz, beta_hy, se_hy)
)
write_csv(raw_params, file.path(output_dir, "12_MVMR_raw_parameters.csv"))

cat("\n=== END OF STEP 31.5 ===\n")
cat("Outputs saved:\n")
cat(" - 12_MVMR_delta_method_results.csv\n")
cat(" - 12_MVMR_raw_parameters.csv\n")
