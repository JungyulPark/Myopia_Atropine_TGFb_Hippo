# ============================================================================
# 14_figureS1_permutation.R
# Purpose: Generate Supplementary Figure S1 (Permutation Test)
#          Visualizes the null distribution of Hippo-YAP convergence
# Author: Park Jungyul
# Date: 2026-05-04
# ============================================================================

required_pkgs <- c("readr", "dplyr", "ggplot2", "scales")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
  }
}

library(readr)
library(dplyr)
library(ggplot2)
library(scales)

Sys.setlocale("LC_ALL", "C")
cat("\n=== STEP 33: Figure S1 (Permutation Test) ===\n")

# ============================================================================
# 1. Load Permutation Data
# ============================================================================
cat("\n--- 1. Loading permutation data ---\n")
perm_file <- "C:/Projectbulid/Myopia/CP1/revision/C1_permutation_results.csv"

if (!file.exists(perm_file)) {
  stop("Permutation results file not found!")
}

perm_data <- read_csv(perm_file, show_col_types = FALSE)
cat(sprintf("  Loaded %d random KEGG pathways\n", nrow(perm_data)))

# ============================================================================
# 2. Extract Statistics
# ============================================================================
obs_paths <- 12
n_greater <- sum(perm_data$n_paths >= obs_paths)
p_value <- n_greater / nrow(perm_data)

cat(sprintf("  Observed paths: %d\n", obs_paths))
cat(sprintf("  Random pathways with >= %d paths: %d\n", obs_paths, n_greater))
cat(sprintf("  Empirical P-value: %.3f\n", p_value))

# ============================================================================
# 3. Plot Null Distribution
# ============================================================================
cat("\n--- 2. Generating density plot ---\n")

p_density <- ggplot(perm_data, aes(x = n_paths)) +
  # Histogram background
  geom_histogram(aes(y = after_stat(density)), 
                 binwidth = 1, fill = "gray80", color = "white", alpha = 0.6) +
  # Density curve
  geom_density(color = "#1f77b4", linewidth = 1.2, fill = "#1f77b4", alpha = 0.2) +
  # Vertical line for observed value
  geom_vline(xintercept = obs_paths, color = "#d62728", linewidth = 1.5, linetype = "dashed") +
  # Annotation
  annotate("text", x = obs_paths + 0.5, y = 0.4, 
           label = sprintf("Observed atropine targets\n(%d paths, P = %.3f)", obs_paths, p_value), 
           hjust = 0, vjust = 1, color = "#d62728", fontface = "bold", size = 4.5) +
  # Formatting
  scale_x_continuous(breaks = seq(0, max(max(perm_data$n_paths), obs_paths) + 2, by = 2),
                     expand = expansion(mult = c(0, 0.05))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(
    title = "Supplementary Figure S1. Network Specificity Permutation Test",
    subtitle = "Null distribution of paths to Hippo-YAP across 1,000 random KEGG pathways",
    x = "Number of convergent paths to Hippo-YAP",
    y = "Density"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, margin = margin(b = 8)),
    plot.subtitle = element_text(size = 12, color = "gray40", margin = margin(b = 15)),
    axis.title.x = element_text(face = "bold", margin = margin(t = 10)),
    axis.title.y = element_text(face = "bold", margin = margin(r = 10)),
    axis.text = element_text(color = "black")
  )

# ============================================================================
# 4. Save Outputs
# ============================================================================
fig_dir <- "C:/Projectbulid/Myopia/CP6_assembly/figures"
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

ggsave(file.path(fig_dir, "14_FigureS1_permutation.png"), 
       p_density, width = 9, height = 6, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "14_FigureS1_permutation.pdf"), 
       p_density, width = 9, height = 6)

cat("\n--- 3. Saving complete ---\n")
cat("Outputs saved:\n")
cat(" - 14_FigureS1_permutation.png/pdf\n")
cat("\n=== END OF STEP 33 ===\n")
