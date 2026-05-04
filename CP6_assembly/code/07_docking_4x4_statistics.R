# ============================================================================
# 07_docking_4x4_statistics.R
# Purpose: Statistical analysis of 4 ligands x 4 targets docking matrix
# Author: Park Jungyul
# Date: 2026-04-30
# ============================================================================

required_pkgs <- c("readr", "dplyr", "ggplot2", "tidyr", "knitr",
                    "pheatmap", "RColorBrewer", "effsize")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
  }
}

library(readr)
library(dplyr)
library(ggplot2)
library(tidyr)
library(knitr)
library(pheatmap)
library(RColorBrewer)
library(effsize)

Sys.setlocale("LC_ALL", "C")
set.seed(42)

cat("\n=== STEP 27: 4x4 DOCKING MATRIX STATISTICS ===\n")

# ---- 1. Load data ----
docking <- read_csv(
  "C:/Projectbulid/Myopia/CP6_assembly/data/06f_docking_4x4_master.csv",
  show_col_types = FALSE
)

cat(sprintf("\nTotal datapoints: %d\n", nrow(docking)))

# ---- 2. Build representative matrix (best cavity per ligand-target pair) ----
cat("\n--- 2. Best cavity per pair ---\n")
best_per_pair <- docking %>%
  group_by(Compound, Target_PDB, Target_Name) %>%
  summarise(Best_Score = min(Vina_Score, na.rm = TRUE), .groups = "drop")

print(kable(best_per_pair, format = "pipe", digits = 2))

# Wide format
matrix_best <- best_per_pair %>%
  select(Compound, Target_PDB, Best_Score) %>%
  pivot_wider(names_from = Target_PDB, values_from = Best_Score)

cat("\n--- Best score matrix ---\n")
print(kable(matrix_best, format = "pipe", digits = 2))

# ---- 3. Same-cavity comparison (most rigorous) ----
cat("\n--- 3. Same-cavity (atropine reported) comparison ---\n")
same_cavity <- docking %>%
  filter(Same_Cavity_as_Atropine == "Yes" & Method == "CB-Dock2") %>%
  group_by(Compound, Target_PDB) %>%
  slice_min(Vina_Score, n = 1, with_ties = FALSE) %>%
  ungroup()

matrix_same <- same_cavity %>%
  select(Compound, Target_PDB, Vina_Score) %>%
  pivot_wider(names_from = Target_PDB, values_from = Vina_Score)

cat("\n--- Same-cavity matrix ---\n")
print(kable(matrix_same, format = "pipe", digits = 2))

# ---- 4. Group classification ----
docking_class <- best_per_pair %>%
  mutate(
    Tropane = ifelse(Compound %in% c("Atropine", "Scopolamine"), "Tropane", "Non-tropane"),
    Muscarinic = ifelse(Compound %in% c("Atropine", "Scopolamine", "Tropicamide"), 
                        "Muscarinic", "Non-muscarinic"),
    Site_Type = ifelse(Target_PDB == "5CXV", "Orthosteric", "PPI")
  )

cat("\n--- 4. Group means (Tropane vs Non-tropane) ---\n")
group_summary <- docking_class %>%
  group_by(Tropane, Site_Type) %>%
  summarise(
    Mean = mean(Best_Score),
    SD = sd(Best_Score),
    N = n(),
    .groups = "drop"
  )
print(kable(group_summary, format = "pipe", digits = 3))

# ---- 5. Welch's t-test: Tropane vs Non-tropane at PPI ----
cat("\n=== STATISTICAL TEST 1: Tropane vs Non-tropane at PPI sites ===\n")

ppi_data <- docking_class %>% filter(Site_Type == "PPI")

tropane_ppi <- ppi_data %>% filter(Tropane == "Tropane") %>% pull(Best_Score)
nontropane_ppi <- ppi_data %>% filter(Tropane == "Non-tropane") %>% pull(Best_Score)

cat(sprintf("\nTropane (atropine + scopolamine) at PPI (n=%d): mean = %.3f\n",
            length(tropane_ppi), mean(tropane_ppi)))
cat(sprintf("Non-tropane (tropicamide + caffeine) at PPI (n=%d): mean = %.3f\n",
            length(nontropane_ppi), mean(nontropane_ppi)))

t_test_ppi <- t.test(tropane_ppi, nontropane_ppi)
cat(sprintf("\nWelch's t-test:\n"))
cat(sprintf("  t = %.3f, df = %.2f, P = %.4g\n",
            t_test_ppi$statistic, t_test_ppi$parameter, t_test_ppi$p.value))
cat(sprintf("  95%% CI of mean difference: [%.3f, %.3f]\n",
            t_test_ppi$conf.int[1], t_test_ppi$conf.int[2]))

# Cohen's d
d_ppi <- cohen.d(tropane_ppi, nontropane_ppi)
cat(sprintf("\nCohen's d = %.3f (%s effect)\n", 
            d_ppi$estimate, d_ppi$magnitude))

# ---- 6. Two-way ANOVA: ligand × target ----
cat("\n=== STATISTICAL TEST 2: Two-way ANOVA ===\n")

anova_result <- aov(Best_Score ~ Compound + Target_PDB, data = best_per_pair)
print(summary(anova_result))

# ---- 7. Tukey HSD ----
cat("\n--- Tukey HSD: Compound pairwise ---\n")
tukey_compound <- TukeyHSD(anova_result, "Compound")
print(tukey_compound)

# ---- 8. Specificity Index ----
cat("\n=== STATISTICAL TEST 3: Specificity Index ===\n")

spec_index <- best_per_pair %>%
  pivot_wider(names_from = Compound, values_from = Best_Score) %>%
  mutate(
    Spec_Index_vs_Caffeine = (abs(Atropine) - abs(Caffeine)) / abs(Atropine),
    Spec_Index_vs_Tropicamide = (abs(Atropine) - abs(Tropicamide)) / abs(Atropine),
    Delta_vs_Caffeine = Atropine - Caffeine,
    Delta_vs_Tropicamide = Atropine - Tropicamide
  )

cat("\n--- Specificity per target ---\n")
print(kable(spec_index, format = "pipe", digits = 3))

# ---- 9. Threshold analysis ----
cat("\n=== STATISTICAL TEST 4: Drug-like threshold pass rate ===\n")

threshold <- -7.0
threshold_summary <- best_per_pair %>%
  group_by(Compound) %>%
  summarise(
    N_targets = n(),
    N_drug_like = sum(Best_Score <= threshold),
    Pct_drug_like = round(100 * N_drug_like / N_targets, 1)
  )
cat(sprintf("\nDrug-like threshold: %.1f kcal/mol\n", threshold))
print(kable(threshold_summary, format = "pipe"))

# Same for PPI only
threshold_ppi <- ppi_data %>%
  group_by(Compound) %>%
  summarise(
    N_PPI = n(),
    N_drug_like = sum(Best_Score <= threshold),
    Pct_drug_like = round(100 * N_drug_like / N_PPI, 1)
  )
cat("\n--- PPI sites only ---\n")
print(kable(threshold_ppi, format = "pipe"))

# ---- 10. Save outputs ----
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/data"
write_csv(best_per_pair, file.path(output_dir, "07_best_per_pair.csv"))
write_csv(spec_index, file.path(output_dir, "07_specificity_index.csv"))
write_csv(group_summary, file.path(output_dir, "07_group_summary.csv"))

# Save test results
test_results <- data.frame(
  Test = c("Welch_t_test_PPI", "Cohen_d_PPI", "Two_way_ANOVA_compound_p", 
           "Two_way_ANOVA_target_p"),
  Statistic = c(round(t_test_ppi$statistic, 3),
                round(d_ppi$estimate, 3),
                round(summary(anova_result)[[1]]$`F value`[1], 4),
                round(summary(anova_result)[[1]]$`F value`[2], 4)),
  P_or_magnitude = c(format.pval(t_test_ppi$p.value, digits = 3),
                     as.character(d_ppi$magnitude),
                     format.pval(summary(anova_result)[[1]]$`Pr(>F)`[1], digits = 3),
                     format.pval(summary(anova_result)[[1]]$`Pr(>F)`[2], digits = 3))
)
write_csv(test_results, file.path(output_dir, "07_statistical_tests.csv"))

# ---- 11. Heatmap visualization ----
cat("\n--- 11. Heatmap visualization ---\n")
fig_dir <- "C:/Projectbulid/Myopia/CP6_assembly/figures"
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

# Best score heatmap
matrix_for_heatmap <- as.matrix(matrix_best[, -1])
rownames(matrix_for_heatmap) <- matrix_best$Compound

png(file.path(fig_dir, "07_docking_heatmap_best.png"), 
    width = 1800, height = 1200, res = 200)
pheatmap(matrix_for_heatmap,
         color = colorRampPalette(brewer.pal(9, "RdYlBu"))(100),
         display_numbers = TRUE,
         number_format = "%.1f",
         fontsize = 14,
         main = "Docking Vina Scores (kcal/mol) - Best Cavity",
         cluster_rows = FALSE,
         cluster_cols = FALSE)
dev.off()

# Same-cavity heatmap
if (nrow(matrix_same) > 0) {
  matrix_for_heatmap_same <- as.matrix(matrix_same[, -1])
  rownames(matrix_for_heatmap_same) <- matrix_same$Compound
  
  png(file.path(fig_dir, "07_docking_heatmap_same_cavity.png"),
      width = 1800, height = 1200, res = 200)
  pheatmap(matrix_for_heatmap_same,
           color = colorRampPalette(brewer.pal(9, "RdYlBu"))(100),
           display_numbers = TRUE,
           number_format = "%.1f",
           fontsize = 14,
           main = "Docking Vina Scores - Same Cavity (Atropine reported)",
           cluster_rows = FALSE,
           cluster_cols = FALSE)
  dev.off()
}

# Bar plot: ligand by site type
p_bar <- ggplot(docking_class, aes(x = Compound, y = Best_Score, fill = Tropane)) +
  geom_boxplot(alpha = 0.5, outlier.shape = NA) +
  geom_jitter(aes(shape = Site_Type), width = 0.2, size = 3, alpha = 0.8) +
  geom_hline(yintercept = -7.0, linetype = "dashed", color = "red") +
  scale_fill_manual(values = c("Tropane" = "#4682B4", "Non-tropane" = "#CD5C5C")) +
  labs(title = "Docking Scores by Compound Class",
       subtitle = "Dashed line: drug-like threshold (-7.0 kcal/mol)",
       x = "Compound",
       y = "Vina score (kcal/mol)") +
  theme_classic(base_size = 12)

ggsave(file.path(fig_dir, "07_docking_barplot.png"),
       p_bar, width = 10, height = 6, dpi = 300)
ggsave(file.path(fig_dir, "07_docking_barplot.pdf"),
       p_bar, width = 10, height = 6)

cat("\n=== END OF STEP 27 ===\n")
cat("\nOutputs saved:\n")
cat(" - 07_best_per_pair.csv\n")
cat(" - 07_specificity_index.csv\n")
cat(" - 07_group_summary.csv\n")
cat(" - 07_statistical_tests.csv\n")
cat(" - 07_docking_heatmap_best.png\n")
cat(" - 07_docking_heatmap_same_cavity.png\n")
cat(" - 07_docking_barplot.png\n")
