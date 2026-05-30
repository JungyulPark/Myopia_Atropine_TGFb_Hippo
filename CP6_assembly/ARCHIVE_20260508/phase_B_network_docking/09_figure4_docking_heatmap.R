# ============================================================================
# 09_figure4_docking_heatmap.R (v7 - title + better labels + number positioning)
# ============================================================================

required_pkgs <- c("readr", "dplyr", "tidyr", "ggplot2", "patchwork",
                    "RColorBrewer", "scales")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
  }
}

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(RColorBrewer)
library(scales)

Sys.setlocale("LC_ALL", "C")
set.seed(42)

cat("\n=== STEP 29: Figure 4 v7 ===\n")

# 1. Load data
docking <- read_csv(
  "C:/Projectbulid/Myopia/CP6_assembly/data/06f_docking_4x4_master.csv",
  show_col_types = FALSE
)

best_per_pair <- docking %>%
  group_by(Compound, Target_PDB, Target_Name) %>%
  summarise(Best_Score = min(Vina_Score, na.rm = TRUE), .groups = "drop")

compound_order <- c("Atropine", "Scopolamine", "Tropicamide", "Caffeine")
target_order <- c("5CXV", "3KYS", "5BRK", "3KFD")
target_labels <- c(
  "5CXV" = "CHRM1\n(orthosteric)",
  "3KYS" = "YAP-TEAD\n(PPI)",
  "5BRK" = "MOB1-LATS1\n(PPI)",
  "3KFD" = "TGFB1R\n(PPI)"
)

# Panel A
heatmap_data <- best_per_pair %>%
  mutate(
    Compound = factor(Compound, levels = rev(compound_order)),
    Target_PDB = factor(Target_PDB, levels = target_order),
    Drug_like = ifelse(Best_Score <= -7.0, "Yes", "No")
  )

cat("Panel A: Heatmap\n")
p_heatmap <- ggplot(heatmap_data, aes(x = Target_PDB, y = Compound, fill = Best_Score)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.1f", Best_Score),
                fontface = ifelse(Best_Score <= -7.0, "bold", "plain")),
            size = 4) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "#F7F7F7",
    high = "#B2182B",
    midpoint = -7.0,
    limits = c(-9.5, -5.0),
    name = "Vina score\n(kcal/mol)"
  ) +
  scale_x_discrete(labels = target_labels) +
  labs(
    title = "A. Docking binding affinity matrix",
    subtitle = "Bold values: drug-like binding (Vina score below -7.0 kcal/mol)",
    x = "Target (PDB)",
    y = "Compound"
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 10, color = "gray40"),
    legend.position = "right",
    panel.grid = element_blank()
  )

# Panel B - improved
cat("Panel B: Faceted strip plot v7\n")

# FIX 2: More descriptive site labels
panel_b_data <- best_per_pair %>%
  mutate(
    Site_Type = ifelse(Target_PDB == "5CXV",
                       "Orthosteric (CHRM1)",
                       "PPI sites (YAP-TEAD, MOB1-LATS1, TGFB1R)"),
    Site_Type = factor(Site_Type,
                        levels = c("Orthosteric (CHRM1)",
                                   "PPI sites (YAP-TEAD, MOB1-LATS1, TGFB1R)")),
    Compound = factor(Compound, levels = compound_order),
    Scaffold = case_when(
      Compound %in% c("Atropine", "Scopolamine") ~ "Tropane",
      TRUE ~ "Non-tropane"
    ),
    Scaffold = factor(Scaffold, levels = c("Tropane", "Non-tropane"))
  )

p_panel_b <- ggplot(panel_b_data, aes(x = Compound, y = Best_Score)) +
  # Threshold line (lower opacity to reduce visual clash)
  geom_hline(yintercept = -7.0, linetype = "dashed",
             color = "red", linewidth = 0.6, alpha = 0.5) +
  
  # Mean line (crossbar)
  stat_summary(fun = mean, geom = "crossbar",
               width = 0.5, linewidth = 0.4,
               color = "black", fill = "gray80", alpha = 0.3) +
  
  # SD error bars
  stat_summary(fun.data = function(x) {
    if (length(x) > 1) {
      data.frame(y = mean(x), ymin = mean(x) - sd(x), ymax = mean(x) + sd(x))
    } else {
      data.frame(y = x, ymin = x, ymax = x)
    }
  }, geom = "errorbar", width = 0.2, linewidth = 0.5, color = "gray30") +
  
  # Data points
  geom_point(aes(fill = Scaffold),
             shape = 21, size = 4.5, alpha = 0.9, stroke = 0.6,
             color = "black") +
  
  # FIX 3: Numbers offset from points + larger, white background
  geom_label(aes(label = sprintf("%.1f", Best_Score)),
             nudge_x = 0.22,
             size = 3.0,
             color = "gray10",
             fill = "white",
             alpha = 0.85,
             label.size = 0,
             label.padding = unit(0.1, "lines")) +
  
  # Threshold annotation
  annotate("text", x = 0.6, y = -6.85,
           label = "Drug-like threshold (-7.0)",
           color = "red", size = 3.2, hjust = 0, fontface = "italic") +
  
  scale_fill_manual(
    values = c("Tropane" = "#4682B4", "Non-tropane" = "#CD5C5C"),
    name = "Scaffold class"
  ) +
  scale_y_continuous(limits = c(-10, -4.5),
                     breaks = seq(-10, -5, 1)) +
  facet_wrap(~ Site_Type, ncol = 2) +
  labs(
    title = "B. Binding affinity by compound and site type",
    subtitle = "Tropane vs non-tropane at PPI sites: P = 0.004, Cohen's d = -2.72 (large effect)",
    x = "Compound",
    y = "Vina score (kcal/mol)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(size = 10, angle = 25, hjust = 1),
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 10, color = "gray40"),
    legend.position = "right",
    panel.grid.major.y = element_line(color = "gray92", linewidth = 0.3),
    strip.background = element_rect(fill = "gray95", color = "gray70"),
    strip.text = element_text(face = "bold", size = 10),
    panel.spacing = unit(1.5, "lines")
  )

# FIX 1: RESTORE main title via patchwork (correct syntax)
combined <- (p_heatmap / p_panel_b) +
  plot_layout(heights = c(1, 1.3)) +
  plot_annotation(
    title = "Figure 4. Molecular docking specificity analysis",
    theme = theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0,
                                 margin = margin(b = 10))
    )
  )

# Save
fig_dir <- "C:/Projectbulid/Myopia/CP6_assembly/figures"
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

ggsave(file.path(fig_dir, "09_Figure4_docking_combined.png"),
       combined, width = 12, height = 12, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "09_Figure4_docking_combined.pdf"),
       combined, width = 12, height = 12)
ggsave(file.path(fig_dir, "09_Figure4A_heatmap.png"),
       p_heatmap, width = 9, height = 5, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "09_Figure4B_strip.png"),
       p_panel_b, width = 11, height = 6, dpi = 300, bg = "white")

cat("\nFiles saved (v7).\n")
