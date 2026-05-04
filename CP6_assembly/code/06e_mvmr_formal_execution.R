# ============================================================================
# 06e_mvmr_formal_execution.R (v2 - clean ASCII)
# Purpose: STEP 23B - Formal MVMR using 14 clean trans-pQTL + height
# Author: Park Jungyul
# Date: 2026-04-30
# ============================================================================

required_pkgs <- c("readr", "dplyr", "ieugwasr", "TwoSampleMR",
                    "MVMR", "knitr", "ggplot2", "remotes")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (pkg == "MVMR") {
      install.packages("remotes", repos = "https://cran.r-project.org")
      remotes::install_github("WSpiller/MVMR")
    } else if (pkg == "TwoSampleMR") {
      remotes::install_github("MRCIEU/TwoSampleMR")
    } else {
      install.packages(pkg, repos = "https://cran.r-project.org")
    }
  }
}

library(readr)
library(dplyr)
library(ieugwasr)
library(TwoSampleMR)
library(MVMR)
library(knitr)
library(ggplot2)

Sys.setlocale("LC_ALL", "C")
set.seed(42)

opengwas_token <- Sys.getenv("OPENGWAS_JWT")
options(ieugwasr_jwt = opengwas_token)

cat("\n=== STEP 23B: MVMR FORMAL EXECUTION ===\n")

# ---- 1. Load 14 clean trans-pQTL SNPs ----
cat("\n--- 1. Load clean instruments ---\n")
clean_snps_df <- read_csv(
  "C:/Projectbulid/Myopia/CP6_assembly/data/06d_clean_pQTL_for_MVMR.csv",
  show_col_types = FALSE
)
clean_snps <- clean_snps_df$SNP
cat(sprintf("Clean trans-pQTL SNPs: %d\n", length(clean_snps)))

pqtl_full <- read_csv(
  "C:/Projectbulid/Myopia/CP6_assembly/data/06c_pQTL_TGFB1_clumped_full.csv",
  show_col_types = FALSE
)
pqtl_full <- pqtl_full[pqtl_full$rsid %in% clean_snps, ]

cat(sprintf("Filtered pQTL data: %d SNPs\n", nrow(pqtl_full)))

# ---- 2. Extract Height effects ----
cat("\n--- 2. Extract Height (ukb-b-10787) effects ---\n")
height_dat <- ieugwasr::associations(
  variants = clean_snps,
  id = "ukb-b-10787"
)
cat(sprintf("Height associations: %d\n", nrow(height_dat)))

# ---- 3. Extract Myopia effects ----
cat("\n--- 3. Extract Myopia (ukb-b-6353) effects ---\n")
myopia_dat <- ieugwasr::associations(
  variants = clean_snps,
  id = "ukb-b-6353"
)
cat(sprintf("Myopia associations: %d\n", nrow(myopia_dat)))

# ---- 4. Build MVMR input matrix ----
cat("\n--- 4. Building MVMR input ---\n")

pqtl_clean <- data.frame(
  SNP = pqtl_full$rsid,
  ea = pqtl_full$ea,
  nea = pqtl_full$nea,
  eaf = pqtl_full$eaf,
  beta_tgfb1 = pqtl_full$beta,
  se_tgfb1 = pqtl_full$se,
  p_tgfb1 = pqtl_full$p,
  stringsAsFactors = FALSE
)

height_clean <- data.frame(
  SNP = height_dat$rsid,
  ea_height = height_dat$ea,
  nea_height = height_dat$nea,
  beta_height = height_dat$beta,
  se_height = height_dat$se,
  p_height = height_dat$p,
  stringsAsFactors = FALSE
)

myopia_clean <- data.frame(
  SNP = myopia_dat$rsid,
  ea_myopia = myopia_dat$ea,
  nea_myopia = myopia_dat$nea,
  beta_myopia = myopia_dat$beta,
  se_myopia = myopia_dat$se,
  p_myopia = myopia_dat$p,
  stringsAsFactors = FALSE
)

mvmr_input <- merge(pqtl_clean, height_clean, by = "SNP")
mvmr_input <- merge(mvmr_input, myopia_clean, by = "SNP")

cat(sprintf("Final merged SNPs: %d\n", nrow(mvmr_input)))

# Allele harmonization
mvmr_input$flip_height <- mvmr_input$ea != mvmr_input$ea_height
mvmr_input$beta_height_h <- ifelse(mvmr_input$flip_height,
                                    -mvmr_input$beta_height,
                                    mvmr_input$beta_height)

mvmr_input$flip_myopia <- mvmr_input$ea != mvmr_input$ea_myopia
mvmr_input$beta_myopia_h <- ifelse(mvmr_input$flip_myopia,
                                    -mvmr_input$beta_myopia,
                                    mvmr_input$beta_myopia)

cat(sprintf("Height alleles flipped: %d\n", sum(mvmr_input$flip_height)))
cat(sprintf("Myopia alleles flipped: %d\n", sum(mvmr_input$flip_myopia)))

# ---- 5. Format for MVMR package ----
cat("\n--- 5. Running MVMR ---\n")

bxgs <- as.matrix(data.frame(
  TGFB1 = mvmr_input$beta_tgfb1,
  Height = mvmr_input$beta_height_h
))

sebxgs <- as.matrix(data.frame(
  TGFB1 = mvmr_input$se_tgfb1,
  Height = mvmr_input$se_height
))

mvmr_data <- format_mvmr(
  BXGs = bxgs,
  BYG = mvmr_input$beta_myopia_h,
  seBXGs = sebxgs,
  seBYG = mvmr_input$se_myopia,
  RSID = mvmr_input$SNP
)

cat("MVMR data structure (first 5 rows):\n")
print(head(mvmr_data, 5))

# ---- 6. Conditional F-statistic ----
cat("\n--- 6. Conditional F-statistic ---\n")
sres <- strength_mvmr(r_input = mvmr_data, gencov = 0)
cat("Conditional F-statistics:\n")
print(sres)

# ---- 7. MVMR-IVW ----
cat("\n--- 7. MVMR-IVW estimates ---\n")
mvmr_result <- ivw_mvmr(r_input = mvmr_data)
cat("MVMR-IVW results:\n")
print(mvmr_result)

# ---- 8. Q-statistic ----
cat("\n--- 8. Q-statistic (heterogeneity) ---\n")
ptr <- pleiotropy_mvmr(r_input = mvmr_data, gencov = 0)
cat("Q-statistic:\n")
print(ptr)

# ---- 9. Compare with Mediation Decomposition ----
cat("\n=== COMPARISON: MVMR vs MEDIATION DECOMPOSITION ===\n")

mvmr_tgfb1_direct <- mvmr_result[1, 1]
mvmr_tgfb1_se <- mvmr_result[1, 2]
mvmr_tgfb1_p <- mvmr_result[1, 4]

mediation_direct <- -0.0254
mediation_indirect <- -0.0017
mediation_total <- -0.0267

comparison <- data.frame(
  Method = c("Mediation decomposition (cis-eQTL)",
             "MVMR (trans-pQTL)"),
  TGFB1_direct = c(mediation_direct, mvmr_tgfb1_direct),
  SE = c(NA, mvmr_tgfb1_se),
  P_value = c(0.003, mvmr_tgfb1_p),
  Note = c("Wald-ratio based, single-IV",
          "Multi-instrument MVMR, 14 trans-pQTLs"),
  stringsAsFactors = FALSE
)

print(kable(comparison, format = "pipe", digits = 4))

sign_concordant <- sign(mvmr_tgfb1_direct) == sign(mediation_direct)
magnitude_ratio <- abs(mvmr_tgfb1_direct / mediation_direct)

cat(sprintf("\nSign concordance: %s\n",
            ifelse(sign_concordant, "YES", "NO")))
cat(sprintf("Magnitude ratio: %.2f\n", magnitude_ratio))

if (sign_concordant && magnitude_ratio > 0.5 && magnitude_ratio < 2.0) {
  cat(">> CONCLUSION: Two methods give consistent estimates\n")
  cat(">> TGFB1 direct effect is CONFIRMED\n")
} else if (sign_concordant) {
  cat(">> CONCLUSION: Same direction, different magnitudes\n")
} else {
  cat(">> CONCLUSION: Methods give discordant signs - investigate further\n")
}

# ---- 10. Save outputs ----
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/data"
write_csv(mvmr_input,
          file.path(output_dir, "06e_MVMR_input_data.csv"))
write_csv(comparison,
          file.path(output_dir, "06e_MVMR_vs_mediation_comparison.csv"))

mvmr_result_df <- as.data.frame(mvmr_result)
mvmr_result_df$Variable <- rownames(mvmr_result_df)
write_csv(mvmr_result_df,
          file.path(output_dir, "06e_MVMR_full_results.csv"))

# ---- 11. Diagnostic plot ----
cat("\n--- 11. Diagnostic plot ---\n")
fig_dir <- "C:/Projectbulid/Myopia/CP6_assembly/figures"
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

plot_data <- data.frame(
  SNP = mvmr_input$SNP,
  beta_tgfb1 = mvmr_input$beta_tgfb1,
  se_tgfb1 = mvmr_input$se_tgfb1,
  beta_myopia = mvmr_input$beta_myopia_h,
  se_myopia = mvmr_input$se_myopia
)

p1 <- ggplot(plot_data, aes(x = beta_tgfb1, y = beta_myopia)) +
  geom_errorbar(aes(ymin = beta_myopia - 1.96 * se_myopia,
                    ymax = beta_myopia + 1.96 * se_myopia),
                color = "gray70", width = 0) +
  geom_errorbarh(aes(xmin = beta_tgfb1 - 1.96 * se_tgfb1,
                     xmax = beta_tgfb1 + 1.96 * se_tgfb1),
                 color = "gray70", height = 0) +
  geom_point(size = 3, color = "#4682B4", alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  labs(title = "MVMR: TGFB1 Protein vs Myopia (per SNP)",
       x = "SNP-TGFB1 protein effect (beta)",
       y = "SNP-Myopia effect (beta)") +
  theme_classic(base_size = 12)

ggsave(file.path(fig_dir, "06e_MVMR_scatter.png"),
       p1, width = 8, height = 6, dpi = 300)
ggsave(file.path(fig_dir, "06e_MVMR_scatter.pdf"),
       p1, width = 8, height = 6)

cat("\n=== END OF STEP 23B ===\n")
cat("Outputs saved:\n")
cat(" - 06e_MVMR_input_data.csv\n")
cat(" - 06e_MVMR_full_results.csv\n")
cat(" - 06e_MVMR_vs_mediation_comparison.csv\n")
cat(" - 06e_MVMR_scatter.png\n")
