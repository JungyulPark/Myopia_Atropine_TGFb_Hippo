# ============================================================================
# 18_figure3_forest_plot.R
# Purpose: Generate Figure 3 (MR Forest Plot)
#          Panel A: UVMR results for all 8 candidate genes
#          Panel B: TGFB1 Mediation (Total, Direct, Indirect via height)
# Author: Park Jungyul
# ============================================================================

required_pkgs <- c("readr", "dplyr", "ggplot2", "patchwork")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
  }
}

library(readr)
library(dplyr)
library(ggplot2)
library(patchwork)

cat("\n=== STEP 35: Figure 3 (MR Forest Plot) ===\n")

# ============================================================================
# 1. Panel A Data: UVMR
# ============================================================================
data_dir <- "C:/Projectbulid/Myopia/CP6_assembly/data"
panel_a_data <- read_csv(file.path(data_dir, "17_Table2_PanelA_UVMR.csv"), show_col_types = FALSE)

# Ensure correct ordering and parse Beta_CI string into numeric columns
panel_a_data <- panel_a_data %>%
  mutate(
    Gene = factor(Gene, levels = rev(c("TGFB1", "LATS2", "HIF1A", "COMT", "CHRM3", "ADRA2A", "LOX", "VEGFA"))),
    Beta = as.numeric(sub(" \\(.*", "", Beta_CI)),
    CI_low = as.numeric(sub(".*\\((.*),.*", "\\1", Beta_CI)),
    CI_high = as.numeric(sub(".*, (.*)\\)", "\\1", Beta_CI))
  )

# Base font and theme
base_theme <- theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 15, margin = margin(b = 10)),
    axis.text.y = element_text(color = "black", size = 12),
    axis.text.x = element_text(color = "black", size = 11),
    axis.title.x = element_text(margin = margin(t = 10)),
    legend.position = "none",
    plot.margin = margin(t = 20, r = 20, b = 20, l = 20)
  )

plot_a <- ggplot(panel_a_data, aes(x = Beta, y = Gene, color = Status)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray60", linewidth = 0.8) +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.3, linewidth = 1.2) +
  geom_point(size = 5, shape = 18) +
  scale_color_manual(values = c("Significant" = "#D73027", "Null" = "#4575B4")) +
  base_theme +
  labs(
    title = "A. Univariable MR: Candidate Genes",
    x = "Causal Effect on Myopia (Beta, 95% CI)",
    y = ""
  )

# ============================================================================
# 2. Panel B Data: TGFB1 Mediation
# ============================================================================
panel_b_data <- data.frame(
  Effect_Type = factor(c("Total Effect", "Direct Effect\n(Height-Adjusted)", "Indirect Effect\n(Via Height)"), 
                       levels = rev(c("Total Effect", "Direct Effect\n(Height-Adjusted)", "Indirect Effect\n(Via Height)"))),
  Beta = c(-0.0271, -0.0254, -0.0017),
  CI_low = c(-0.0477, -0.0458, -0.0027),
  CI_high = c(-0.0064, -0.0050, -0.0007),
  Category = c("Total", "Direct", "Indirect")
)

plot_b <- ggplot(panel_b_data, aes(x = Beta, y = Effect_Type, color = Category)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray60", linewidth = 0.8) +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.3, linewidth = 1.2) +
  geom_point(size = 5, shape = 18) +
  scale_color_manual(values = c("Total" = "#1B9E77", "Direct" = "#D95F02", "Indirect" = "#7570B3")) +
  base_theme +
  labs(
    title = "B. TGF-beta1 MVMR Mediation Analysis",
    x = "Causal Effect on Myopia (Beta, 95% CI)",
    y = ""
  )

# ============================================================================
# 3. Combine and Save
# ============================================================================
cat("Combining panels...\n")

# Combine vertically
fig3 <- plot_a / plot_b + plot_layout(heights = c(2, 1.2))

# Save
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/figures"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

out_png <- file.path(output_dir, "18_Figure3_ForestPlot.png")
out_pdf <- file.path(output_dir, "18_Figure3_ForestPlot.pdf")

ggsave(out_png, fig3, width = 8, height = 8, dpi = 300, bg = "white")
ggsave(out_pdf, fig3, width = 8, height = 8, bg = "white")

cat("Outputs saved:\n")
cat(" -", out_png, "\n")
cat(" -", out_pdf, "\n")
cat("=== END OF STEP 35 ===\n")
