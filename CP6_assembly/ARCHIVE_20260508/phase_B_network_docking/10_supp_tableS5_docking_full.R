# ============================================================================
# 10_supp_tableS5_docking_full.R
# Purpose: Generate Supplementary Table S5 - full docking results
#          including all cavities, statistics
# Author: Park Jungyul
# Date: 2026-04-30
# ============================================================================

required_pkgs <- c("readr", "dplyr", "tidyr", "flextable", "officer", "knitr")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
  }
}

library(readr)
library(dplyr)
library(tidyr)
library(flextable)
library(officer)
library(knitr)

Sys.setlocale("LC_ALL", "C")

cat("\n=== STEP 30: Supplementary Table S5 ===\n")

# ---- 1. Load data ----
docking <- read_csv(
  "C:/Projectbulid/Myopia/CP6_assembly/data/06f_docking_4x4_master.csv",
  show_col_types = FALSE
)

# ---- 2. Sub-table 1: Full results (all cavities) ----
cat("\n--- Sub-table 1: All docking results ---\n")

compound_order <- c("Atropine", "Scopolamine", "Tropicamide", "Caffeine")
target_order <- c("5CXV", "3KYS", "5BRK", "3KFD")

s5_full <- docking %>%
  mutate(
    Compound = factor(Compound, levels = compound_order),
    Target_PDB = factor(Target_PDB, levels = target_order)
  ) %>%
  arrange(Compound, Target_PDB, Vina_Score) %>%
  select(Compound, Target_PDB, Target_Name, Cavity_ID, 
         Cavity_Volume, Vina_Score, Method, 
         Same_Cavity_as_Atropine, Note)

print(kable(s5_full, format = "pipe"))

write_csv(s5_full, 
          "C:/Projectbulid/Myopia/CP6_assembly/data/10_S5_full_docking.csv")

# ---- 3. Sub-table 2: Same-cavity comparison ----
cat("\n--- Sub-table 2: Same-cavity comparison ---\n")

same_cavity <- docking %>%
  filter(Same_Cavity_as_Atropine == "Yes" & Method == "CB-Dock2") %>%
  group_by(Compound, Target_PDB) %>%
  slice_min(Vina_Score, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    Compound = factor(Compound, levels = compound_order),
    Target_PDB = factor(Target_PDB, levels = target_order)
  ) %>%
  arrange(Compound, Target_PDB)

s5_same <- same_cavity %>%
  select(Compound, Target_PDB, Cavity_ID, Cavity_Volume, Vina_Score)

s5_same_wide <- s5_same %>%
  select(Compound, Target_PDB, Vina_Score) %>%
  pivot_wider(names_from = Target_PDB, values_from = Vina_Score)

print(kable(s5_same_wide, format = "pipe", digits = 2))

write_csv(s5_same, 
          "C:/Projectbulid/Myopia/CP6_assembly/data/10_S5_same_cavity.csv")

# ---- 4. Sub-table 3: Statistical summary ----
cat("\n--- Sub-table 3: Statistical summary ---\n")

best_per_pair <- docking %>%
  group_by(Compound, Target_PDB) %>%
  summarise(Best_Score = min(Vina_Score, na.rm = TRUE), .groups = "drop")

# By compound
stats_compound <- best_per_pair %>%
  mutate(Site_Type = ifelse(Target_PDB == "5CXV", "Orthosteric", "PPI")) %>%
  group_by(Compound, Site_Type) %>%
  summarise(
    Mean = round(mean(Best_Score), 2),
    SD = round(sd(Best_Score), 2),
    Min = round(min(Best_Score), 2),
    Max = round(max(Best_Score), 2),
    N = n(),
    Drug_like = sum(Best_Score <= -7.0),
    .groups = "drop"
  ) %>%
  mutate(
    Compound = factor(Compound, levels = compound_order)
  ) %>%
  arrange(Compound, Site_Type)

print(kable(stats_compound, format = "pipe"))

write_csv(stats_compound, 
          "C:/Projectbulid/Myopia/CP6_assembly/data/10_S5_stats_compound.csv")

# ---- 5. Sub-table 4: Statistical tests ----
cat("\n--- Sub-table 4: Statistical tests ---\n")

stats_tests <- data.frame(
  Test = c(
    "Welch t-test (Tropane vs Non-tropane, PPI sites)",
    "  - Mean Tropane PPI",
    "  - Mean Non-tropane PPI",
    "  - Mean difference (95% CI)",
    "  - t-statistic",
    "  - P-value",
    "  - Cohen's d",
    "Drug-like threshold pass rate (PPI sites only)",
    "  - Atropine",
    "  - Scopolamine",
    "  - Tropicamide",
    "  - Caffeine"
  ),
  Result = c(
    "",
    "-7.65 kcal/mol (n=6)",
    "-6.28 kcal/mol (n=6)",
    "-1.37 [-2.08, -0.65]",
    "-4.71 (df=5.74)",
    "0.004",
    "-2.72 (large effect)",
    "",
    "3/3 (100%)",
    "3/3 (100%)",
    "0/3 (0%)",
    "0/3 (0%)"
  )
)

print(kable(stats_tests, format = "pipe"))

write_csv(stats_tests, 
          "C:/Projectbulid/Myopia/CP6_assembly/data/10_S5_stats_tests.csv")

# ---- 6. Build flextable: Main S5 table ----
cat("\n--- Building flextable for S5 ---\n")

# Combined full + same-cavity table
ft_full <- flextable(s5_full) %>%
  set_header_labels(
    Compound = "Compound",
    Target_PDB = "Target (PDB)",
    Target_Name = "Target description",
    Cavity_ID = "Cavity ID",
    Cavity_Volume = "Cavity volume (A^3)",
    Vina_Score = "Vina score (kcal/mol)",
    Method = "Docking method",
    Same_Cavity_as_Atropine = "Same as atropine cavity",
    Note = "Notes"
  ) %>%
  theme_booktabs() %>%
  bold(part = "header") %>%
  align(align = "center", part = "all") %>%
  align(j = c(1, 3, 9), align = "left") %>%
  fontsize(size = 9, part = "all") %>%
  bg(i = ~ Vina_Score <= -7.0, j = "Vina_Score", bg = "#E8F4F8") %>%
  bold(i = ~ Vina_Score <= -7.0, j = "Vina_Score") %>%
  add_footer_lines(values = c(
    "All docking performed with CB-Dock2 (cavity-based, AutoDock Vina) or FitDock (template-based).",
    "Atropine and scopolamine FitDock results at 5CXV used template 6wjc (orthosteric muscarinic site).",
    "Best cavity per ligand-target pair shown in Main Table 3.",
    "Bold and shaded values: drug-like binding (Vina <= -7.0 kcal/mol)."
  )) %>%
  width(j = 1, width = 1.0) %>%
  width(j = 2, width = 0.7) %>%
  width(j = 3, width = 1.5) %>%
  width(j = 4, width = 0.8) %>%
  width(j = 5, width = 0.8) %>%
  width(j = 6, width = 0.9) %>%
  width(j = 7, width = 0.9) %>%
  width(j = 8, width = 0.9) %>%
  width(j = 9, width = 1.5)

# Stats summary flextable
ft_stats <- flextable(stats_compound) %>%
  set_header_labels(
    Compound = "Compound",
    Site_Type = "Site type",
    Mean = "Mean",
    SD = "SD",
    Min = "Min",
    Max = "Max",
    N = "N",
    Drug_like = "N drug-like"
  ) %>%
  theme_booktabs() %>%
  bold(part = "header") %>%
  align(align = "center", part = "all") %>%
  align(j = 1:2, align = "left") %>%
  fontsize(size = 10, part = "all")

# Tests flextable
ft_tests <- flextable(stats_tests) %>%
  set_header_labels(
    Test = "Statistical test / Metric",
    Result = "Result"
  ) %>%
  theme_booktabs() %>%
  bold(part = "header") %>%
  align(align = "left", part = "all") %>%
  fontsize(size = 10, part = "all") %>%
  width(j = 1, width = 4.0) %>%
  width(j = 2, width = 3.0)

# ---- 7. Combine into single docx ----
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/figures"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

doc <- read_docx() %>%
  body_add_par("Supplementary Table S5. Complete molecular docking results",
               style = "heading 1") %>%
  body_add_par("", style = "Normal") %>%
  body_add_par("Panel A. All docking results (full 21 datapoints)",
               style = "heading 2") %>%
  body_add_flextable(ft_full) %>%
  body_add_par("", style = "Normal") %>%
  body_add_par("Panel B. Statistical summary by compound and site type",
               style = "heading 2") %>%
  body_add_flextable(ft_stats) %>%
  body_add_par("", style = "Normal") %>%
  body_add_par("Panel C. Statistical tests",
               style = "heading 2") %>%
  body_add_flextable(ft_tests)

print(doc, target = file.path(output_dir, "10_TableS5_docking_full.docx"))

cat("\n=== END OF STEP 30 ===\n")
cat("Outputs saved:\n")
cat(" - 10_TableS5_docking_full.docx (Supplementary, 3 panels)\n")
cat(" - 10_S5_full_docking.csv\n")
cat(" - 10_S5_same_cavity.csv\n")
cat(" - 10_S5_stats_compound.csv\n")
cat(" - 10_S5_stats_tests.csv\n")
