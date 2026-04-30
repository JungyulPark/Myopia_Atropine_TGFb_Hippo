# ============================================================================
# 05_bootstrap_mediation.R (v3 - pure ASCII)
# Purpose: Bootstrap 95 percent CI for TGFB1 mediation decomposition
# Author: Park Jungyul
# Date: 2026-04-30
# ============================================================================

required_pkgs <- c("readr", "dplyr", "ggplot2", "patchwork", "knitr")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
  }
}

library(readr)
library(dplyr)
library(ggplot2)
library(patchwork)
library(knitr)

Sys.setlocale("LC_ALL", "C")

set.seed(42)
cat("\n=== BOOTSTRAP MEDIATION CI (v3) ===\n")

# Input parameters
input_params <- list(
  beta_xz = 0.0637,    se_xz = 0.0122,
  beta_hz = -0.0125,   se_hz = 0.0014,
  beta_yz = -0.0017,   se_yz = 0.0006,
  beta_hy = 0.0086,    se_hy = 0.0018
)

cat("\n=== INPUT PARAMETERS ===\n")
for (n in names(input_params)) {
  cat(sprintf("%-10s = %.6f\n", n, input_params[[n]]))
}

# Point estimates
beta_total_point <- input_params$beta_yz / input_params$beta_xz
beta_indirect_point <- (input_params$beta_hz / input_params$beta_xz) * input_params$beta_hy
beta_direct_point <- beta_total_point - beta_indirect_point
prop_indirect_point <- (beta_indirect_point / beta_total_point) * 100

cat("\n=== POINT ESTIMATES ===\n")
cat(sprintf("Total beta:           %.4f\n", beta_total_point))
cat(sprintf("Indirect beta:        %.6f\n", beta_indirect_point))
cat(sprintf("Direct beta:          %.4f\n", beta_direct_point))
cat(sprintf("Proportion mediated:  %.2f pct\n", prop_indirect_point))

# Bootstrap
N_BOOT <- 10000
cat(sprintf("\n=== BOOTSTRAP (%d iterations) ===\n", N_BOOT))

boot_results <- data.frame(
  total = numeric(N_BOOT),
  indirect = numeric(N_BOOT),
  direct = numeric(N_BOOT),
  prop_indirect = numeric(N_BOOT)
)

for (i in 1:N_BOOT) {
  bxz_i <- rnorm(1, input_params$beta_xz, input_params$se_xz)
  bhz_i <- rnorm(1, input_params$beta_hz, input_params$se_hz)
  byz_i <- rnorm(1, input_params$beta_yz, input_params$se_yz)
  bhy_i <- rnorm(1, input_params$beta_hy, input_params$se_hy)
  
  if (abs(bxz_i) < 1e-6) {
    boot_results[i, ] <- NA
    next
  }
  
  total_i <- byz_i / bxz_i
  indirect_i <- (bhz_i / bxz_i) * bhy_i
  direct_i <- total_i - indirect_i
  prop_i <- (indirect_i / total_i) * 100
  
  boot_results[i, ] <- c(total_i, indirect_i, direct_i, prop_i)
}

boot_results <- boot_results[!is.na(boot_results$total), ]
n_valid <- nrow(boot_results)
cat(sprintf("Valid bootstrap iterations: %d / %d\n", n_valid, N_BOOT))

# 95 percent CI
ci <- function(x) {
  c(median = median(x, na.rm = TRUE),
    lower = quantile(x, 0.025, na.rm = TRUE),
    upper = quantile(x, 0.975, na.rm = TRUE),
    sd = sd(x, na.rm = TRUE))
}

results_df <- data.frame(
  Parameter = c("Total beta", "Indirect beta", "Direct beta",
                "Proportion mediated (pct)"),
  Point_Estimate = c(beta_total_point, beta_indirect_point,
                     beta_direct_point, prop_indirect_point),
  Bootstrap_Median = c(ci(boot_results$total)[1],
                       ci(boot_results$indirect)[1],
                       ci(boot_results$direct)[1],
                       ci(boot_results$prop_indirect)[1]),
  CI_Lower = c(ci(boot_results$total)[2],
               ci(boot_results$indirect)[2],
               ci(boot_results$direct)[2],
               ci(boot_results$prop_indirect)[2]),
  CI_Upper = c(ci(boot_results$total)[3],
               ci(boot_results$indirect)[3],
               ci(boot_results$direct)[3],
               ci(boot_results$prop_indirect)[3]),
  Bootstrap_SE = c(ci(boot_results$total)[4],
                   ci(boot_results$indirect)[4],
                   ci(boot_results$direct)[4],
                   ci(boot_results$prop_indirect)[4])
)

cat("\n=== BOOTSTRAP 95 PCT CI ===\n")
print(kable(results_df, format = "pipe", digits = 4))

# Sobel test
bxz <- input_params$beta_xz
sxz <- input_params$se_xz
bhz <- input_params$beta_hz
shz <- input_params$se_hz
bhy <- input_params$beta_hy
shy <- input_params$se_hy

var_indirect_delta <- (bhy / bxz)^2 * shz^2 +
  ((bhz / bxz^2) * bhy)^2 * sxz^2 +
  (bhz / bxz)^2 * shy^2

se_indirect_delta <- sqrt(var_indirect_delta)
z_sobel <- beta_indirect_point / se_indirect_delta
p_sobel <- 2 * (1 - pnorm(abs(z_sobel)))

cat("\n=== SOBEL TEST (delta method) ===\n")
cat(sprintf("Indirect effect:        %.6f\n", beta_indirect_point))
cat(sprintf("SE (delta method):      %.6f\n", se_indirect_delta))
cat(sprintf("Z statistic:            %.4f\n", z_sobel))
cat(sprintf("Two-sided P-value:      %.4e\n", p_sobel))

boot_p_indirect <- 2 * min(
  sum(boot_results$indirect >= 0, na.rm = TRUE) / n_valid,
  sum(boot_results$indirect <= 0, na.rm = TRUE) / n_valid
)
cat(sprintf("Bootstrap two-sided P:  %.4e\n", boot_p_indirect))

# Robustness
prop_above_50 <- sum(boot_results$prop_indirect > 50, na.rm = TRUE) / n_valid
prop_above_25 <- sum(boot_results$prop_indirect > 25, na.rm = TRUE) / n_valid
prop_below_15 <- sum(boot_results$prop_indirect < 15, na.rm = TRUE) / n_valid

cat("\n=== ROBUSTNESS CHECKS ===\n")
cat(sprintf("P(prop > 50 pct): %.4f\n", prop_above_50))
cat(sprintf("P(prop > 25 pct): %.4f\n", prop_above_25))
cat(sprintf("P(prop < 15 pct): %.4f\n", prop_below_15))

# Save outputs
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/data"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

write_csv(results_df,
          file.path(output_dir, "05_bootstrap_mediation_results.csv"))
write_csv(boot_results,
          file.path(output_dir, "05_bootstrap_full_distribution.csv"))

sobel_log <- file.path(output_dir, "05_sobel_test.txt")
sink(sobel_log)
cat("=== SOBEL TEST RESULTS ===\n")
cat(sprintf("Indirect beta:     %.6f\n", beta_indirect_point))
cat(sprintf("SE (delta method): %.6f\n", se_indirect_delta))
cat(sprintf("Z statistic:       %.4f\n", z_sobel))
cat(sprintf("Sobel P:           %.4e\n", p_sobel))
cat(sprintf("Bootstrap P:       %.4e\n", boot_p_indirect))
sink()

# Visualization
fig_dir <- "C:/Projectbulid/Myopia/CP6_assembly/figures"
if (!dir.exists(fig_dir)) {
  dir.create(fig_dir, recursive = TRUE)
}

p_total <- ggplot(boot_results, aes(x = total)) +
  geom_histogram(bins = 50, fill = "#4682B4", color = "white", alpha = 0.8) +
  geom_vline(xintercept = beta_total_point, color = "#D62728",
             linetype = "dashed", linewidth = 1) +
  labs(title = "A. Total Effect (Wald ratio)",
       x = "Total beta", y = "Frequency") +
  theme_classic(base_size = 12)

p_indirect <- ggplot(boot_results, aes(x = indirect)) +
  geom_histogram(bins = 50, fill = "#FF7F0E", color = "white", alpha = 0.8) +
  geom_vline(xintercept = beta_indirect_point, color = "#D62728",
             linetype = "dashed", linewidth = 1) +
  geom_vline(xintercept = 0, color = "black", linetype = "dotted") +
  labs(title = "B. Indirect Effect (via Height)",
       x = "Indirect beta", y = "Frequency") +
  theme_classic(base_size = 12)

p_direct <- ggplot(boot_results, aes(x = direct)) +
  geom_histogram(bins = 50, fill = "#2CA02C", color = "white", alpha = 0.8) +
  geom_vline(xintercept = beta_direct_point, color = "#D62728",
             linetype = "dashed", linewidth = 1) +
  labs(title = "C. Direct Effect (TGFB1 to Myopia)",
       x = "Direct beta", y = "Frequency") +
  theme_classic(base_size = 12)

# Panel D: trim to 99 pct range
prop_q005 <- quantile(boot_results$prop_indirect, 0.005, na.rm = TRUE)
prop_q995 <- quantile(boot_results$prop_indirect, 0.995, na.rm = TRUE)
boot_prop_trim <- boot_results[boot_results$prop_indirect >= prop_q005 & 
                                  boot_results$prop_indirect <= prop_q995, ]

p_prop <- ggplot(boot_prop_trim, aes(x = prop_indirect)) +
  geom_histogram(bins = 50, fill = "#9467BD", color = "white", alpha = 0.8) +
  geom_vline(xintercept = prop_indirect_point, color = "#D62728",
             linetype = "dashed", linewidth = 1) +
  geom_vline(xintercept = 0, color = "black", linetype = "dotted") +
  labs(title = "D. Proportion Mediated by Height (99 pct range)",
       x = "Percent mediated", y = "Frequency") +
  theme_classic(base_size = 12)

fig_combined <- (p_total + p_indirect) / (p_direct + p_prop)
ggsave(file.path(fig_dir, "05_bootstrap_distributions.png"),
       fig_combined, width = 12, height = 8, dpi = 300)
ggsave(file.path(fig_dir, "05_bootstrap_distributions.pdf"),
       fig_combined, width = 12, height = 8)

cat("\n=== END (v3 complete) ===\n")
cat("Outputs saved.\n")