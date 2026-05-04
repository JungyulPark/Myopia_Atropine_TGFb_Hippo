# ============================================================================
# 18_figure3_mr_forest.R
# Purpose: Figure 3 - MR Forest + Mediation + Replication
# 3 panels: A (8 genes UVMR), B (TGFB1 mediation), C (CREAM replication)
# Verification: All values verified in STEP 31.5, 31.7, 34.2v2
# ============================================================================

required_pkgs <- c("ggplot2", "dplyr", "patchwork", "readr")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
  }
}

library(ggplot2)
library(dplyr)
library(patchwork)
library(readr)

Sys.setlocale("LC_ALL", "C")

cat("\n=== STEP 35: Figure 3 (MR Forest + Mediation + Replication) ===\n")

# ----------------------------------------------------------------------------
# PANEL A: 8-gene UVMR Forest plot
# ----------------------------------------------------------------------------
panel_a_data <- data.frame(
  Gene = c("TGFB1", "LATS2*", "HIF1A", "COMT", "CHRM3", "ADRA2A", "LOX", "VEGFA"),
  Beta = c(-0.0271, -0.00117, -0.00388, -0.00170,
            -0.00876, 0.000957, 0.00229, 0.000492),
  SE = c(0.00917, 0.00185, 0.00272, 0.00131,
          0.01047, 0.00371, 0.00701, 0.00199),
  P_value = c(0.003, 0.528, 0.154, 0.191,
               0.403, 0.796, 0.743, 0.805),
  Status = c("Significant", "Null", "Null", "Null",
              "Null", "Null", "Null", "Null"),
  stringsAsFactors = FALSE
)
panel_a_data$CI_low  <- panel_a_data$Beta - 1.96 * panel_a_data$SE
panel_a_data$CI_high <- panel_a_data$Beta + 1.96 * panel_a_data$SE
panel_a_data$P_label <- ifelse(panel_a_data$P_value < 0.001, "P<0.001",
                                sprintf("P=%.3f", panel_a_data$P_value))
panel_a_data$Gene <- factor(panel_a_data$Gene,
  levels = rev(c("TGFB1", "LATS2*", "HIF1A", "COMT",
                  "CHRM3", "LOX", "ADRA2A", "VEGFA")))

gene_colors <- c("Significant" = "#C0392B", "Null" = "#7F8C8D")

p_a <- ggplot(panel_a_data, aes(x = Beta, y = Gene, color = Status)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.4) +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.3, linewidth = 0.7) +
  geom_point(size = 3) +
  geom_text(aes(label = P_label), x = 0.026, color = "black", size = 3, hjust = 0) +
  scale_color_manual(values = gene_colors) +
  scale_x_continuous(limits = c(-0.06, 0.05),
                     breaks = c(-0.04, -0.02, 0, 0.02, 0.04)) +
  labs(
    title = "A. Univariable MR: candidate gene -> myopia",
    x = "Causal effect (beta, 95% CI)", y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 12),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 9)
  )

# ----------------------------------------------------------------------------
# PANEL B: TGFB1 mediation decomposition (Delta method)
# ----------------------------------------------------------------------------
panel_b_data <- data.frame(
  Effect = c("Total", "Direct (height-adjusted)", "Indirect (via height)"),
  Beta = c(-0.0271, -0.0254, -0.0017),
  CI_low = c(-0.0477, -0.0458, -0.0027),
  CI_high = c(-0.0064, -0.0050, -0.0007),
  P_value = c(0.010, 0.015, 0.001),
  Proportion = c("100.0%", "93.8%", "6.2%"),
  stringsAsFactors = FALSE
)
panel_b_data$P_label <- ifelse(panel_b_data$P_value < 0.001, "P<0.001",
                                sprintf("P=%.3f", panel_b_data$P_value))
panel_b_data$combined_label <- sprintf("%s (%s)", panel_b_data$P_label,
                                        panel_b_data$Proportion)
panel_b_data$Effect <- factor(panel_b_data$Effect,
  levels = rev(c("Total", "Direct (height-adjusted)", "Indirect (via height)")))
panel_b_data$Color_var <- factor(c("Total", "Direct", "Indirect"),
                                  levels = c("Total", "Direct", "Indirect"))

effect_colors <- c("Total" = "#2C3E50", "Direct" = "#C0392B", "Indirect" = "#3498DB")

p_b <- ggplot(panel_b_data, aes(x = Beta, y = Effect, color = Color_var)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.4) +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.3, linewidth = 0.8) +
  geom_point(size = 3.5) +
  geom_text(aes(label = combined_label), x = 0.005, color = "black",
            size = 3, hjust = 0) +
  scale_color_manual(values = effect_colors) +
  scale_x_continuous(limits = c(-0.06, 0.04),
                     breaks = c(-0.05, -0.03, -0.01, 0.01, 0.03)) +
  labs(
    title = "B. TGFB1 mediation decomposition (delta method)",
    x = "Causal effect (beta, 95% CI)", y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 12),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 9)
  )

# ----------------------------------------------------------------------------
# PANEL C: CREAM replication
# ----------------------------------------------------------------------------
panel_c_data <- data.frame(
  Eye = c("Right eye", "Left eye"),
  P_value = c(0.0004, 0.0002),
  stringsAsFactors = FALSE
)
panel_c_data$neg_log10_P <- -log10(panel_c_data$P_value)
panel_c_data$Eye <- factor(panel_c_data$Eye,
                            levels = rev(c("Right eye", "Left eye")))

p_c <- ggplot(panel_c_data, aes(x = neg_log10_P, y = Eye)) +
  geom_segment(aes(x = 0, xend = neg_log10_P, yend = Eye),
               color = "#16A085", linewidth = 7, alpha = 0.8) +
  geom_text(aes(label = sprintf("P = %.4f", P_value)),
            x = panel_c_data$neg_log10_P + 0.15, color = "black",
            size = 3.2, hjust = 0) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed",
             color = "red", alpha = 0.7, linewidth = 0.4) +
  annotate("text", x = -log10(0.05) + 0.05, y = 2.45,
           label = "P = 0.05", color = "red", size = 3, hjust = 0) +
  scale_x_continuous(limits = c(0, 5), breaks = 0:4) +
  labs(
    title = "C. CREAM consortium replication (eye-specific MR)",
    x = "-log10(P-value)", y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 9)
  )

# ----------------------------------------------------------------------------
# Combine via patchwork
# ----------------------------------------------------------------------------
combined <- p_a / p_b / p_c +
  plot_layout(heights = c(2.4, 1.0, 0.8)) +
  plot_annotation(
    title = "Figure 3. Mendelian randomization evidence for TGFB1 causal mediation in myopia",
    caption = "* TRUE LATS2 (ENSG00000150457); previous DLAT mapping corrected. Delta method via msm R package."
  ) &
  theme(
    plot.title = element_text(face = "bold", size = 13, hjust = 0),
    plot.caption = element_text(size = 8, color = "gray30", hjust = 0)
  )

# ----------------------------------------------------------------------------
# Save
# ----------------------------------------------------------------------------
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/figures"
data_dir   <- "C:/Projectbulid/Myopia/CP6_assembly/data"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
if (!dir.exists(data_dir))   dir.create(data_dir, recursive = TRUE)

ggsave(file.path(output_dir, "18_Figure3_MR_combined.png"),
       combined, width = 9, height = 9, dpi = 300, bg = "white")
ggsave(file.path(output_dir, "18_Figure3_MR_combined.pdf"),
       combined, width = 9, height = 9, bg = "white")

ggsave(file.path(output_dir, "18_Figure3A_UVMR_forest.png"),
       p_a, width = 8, height = 5, dpi = 300, bg = "white")
ggsave(file.path(output_dir, "18_Figure3B_mediation.png"),
       p_b, width = 8, height = 3, dpi = 300, bg = "white")
ggsave(file.path(output_dir, "18_Figure3C_CREAM.png"),
       p_c, width = 8, height = 2.5, dpi = 300, bg = "white")

write_csv(panel_a_data, file.path(data_dir, "18_Figure3_PanelA_UVMR.csv"))
write_csv(panel_b_data, file.path(data_dir, "18_Figure3_PanelB_mediation.csv"))
write_csv(panel_c_data, file.path(data_dir, "18_Figure3_PanelC_CREAM.csv"))

cat("\n=== END OF STEP 35 ===\n")
cat("Outputs:\n")
cat(" - 18_Figure3_MR_combined.png/pdf (main)\n")
cat(" - 18_Figure3A/B/C_*.png (individual)\n")
cat(" - 18_Figure3_Panel*.csv (data)\n")
