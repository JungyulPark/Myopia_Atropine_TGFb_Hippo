# ============================================================================
# 08_table3_docking_main.R (v2 - simplified header)
# Purpose: Generate Manuscript Table 3 (Docking 4x4 matrix)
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

cat("\n=== STEP 28: Table 3 Generation (v2) ===\n")

# ---- 1. Load data ----
docking <- read_csv(
  "C:/Projectbulid/Myopia/CP6_assembly/data/06f_docking_4x4_master.csv",
  show_col_types = FALSE
)

# ---- 2. Best score per ligand-target pair ----
best_per_pair <- docking %>%
  group_by(Compound, Target_PDB, Target_Name) %>%
  summarise(Best_Score = min(Vina_Score, na.rm = TRUE), .groups = "drop")

# ---- 3. Wide format ----
target_order <- c("5CXV", "3KYS", "5BRK", "3KFD")

table3_wide <- best_per_pair %>%
  mutate(Target_PDB = factor(Target_PDB, levels = target_order)) %>%
  arrange(Compound, Target_PDB) %>%
  select(Compound, Target_PDB, Best_Score) %>%
  pivot_wider(names_from = Target_PDB, values_from = Best_Score)

# ---- 4. Add summary ----
table3_wide <- table3_wide %>%
  mutate(
    PPI_mean = round(rowMeans(select(., `3KYS`, `5BRK`, `3KFD`)), 2),
    Drug_like_at_PPI = paste0(
      rowSums(select(., `3KYS`, `5BRK`, `3KFD`) <= -7.0), "/3"
    )
  )

# ---- 5. Compound order + scaffold ----
compound_order <- c("Atropine", "Scopolamine", "Tropicamide", "Caffeine")
table3_wide <- table3_wide %>%
  mutate(
    Compound = factor(Compound, levels = compound_order),
    Scaffold = case_when(
      Compound %in% c("Atropine", "Scopolamine") ~ "Tropane",
      Compound == "Tropicamide" ~ "Non-tropane (muscarinic)",
      Compound == "Caffeine" ~ "Non-tropane (xanthine)"
    )
  ) %>%
  arrange(Compound) %>%
  select(Compound, Scaffold, `5CXV`, `3KYS`, `5BRK`, `3KFD`,
         PPI_mean, Drug_like_at_PPI)

cat("\n--- Table 3 final data ---\n")
print(kable(table3_wide, format = "pipe", digits = 2))

# ---- 6. Build flextable (simplified) ----
ft <- flextable(table3_wide)

ft <- set_header_labels(ft,
    Compound = "Compound",
    Scaffold = "Scaffold class",
    `5CXV` = "CHRM1 (5CXV)",
    `3KYS` = "YAP-TEAD (3KYS)",
    `5BRK` = "MOB1-LATS1 (5BRK)",
    `3KFD` = "TGFB1R (3KFD)",
    PPI_mean = "PPI mean",
    Drug_like_at_PPI = "Drug-like at PPI"
  )

ft <- theme_booktabs(ft)
ft <- bold(ft, part = "header")
ft <- align(ft, align = "center", part = "all")
ft <- align(ft, j = 1:2, align = "left")
ft <- fontsize(ft, size = 10, part = "all")

# Highlight drug-like cells
ft <- bg(ft, i = ~ `5CXV` <= -7.0, j = "5CXV", bg = "#E8F4F8")
ft <- bg(ft, i = ~ `3KYS` <= -7.0, j = "3KYS", bg = "#E8F4F8")
ft <- bg(ft, i = ~ `5BRK` <= -7.0, j = "5BRK", bg = "#E8F4F8")
ft <- bg(ft, i = ~ `3KFD` <= -7.0, j = "3KFD", bg = "#E8F4F8")

# Bold drug-like values
ft <- bold(ft, i = ~ `5CXV` <= -7.0, j = "5CXV")
ft <- bold(ft, i = ~ `3KYS` <= -7.0, j = "3KYS")
ft <- bold(ft, i = ~ `5BRK` <= -7.0, j = "5BRK")
ft <- bold(ft, i = ~ `3KFD` <= -7.0, j = "3KFD")

# Footer
ft <- add_footer_lines(ft, values = c(
  "Vina scores in kcal/mol; bold and shaded = drug-like (<= -7.0 kcal/mol).",
  "PPI mean = average of YAP-TEAD, MOB1-LATS1, TGFB1R targets.",
  "5CXV: positive control (muscarinic orthosteric); FitDock score for atropine -9.0, scopolamine -9.4 (template 6wjc).",
  "Tropane vs non-tropane at PPI sites: Welch's t = -4.71, P = 0.004, Cohen's d = -2.72 (large).",
  "Docking method: CB-Dock2 with AutoDock Vina."
))

# Width
ft <- width(ft, j = 1, width = 1.0)
ft <- width(ft, j = 2, width = 1.5)
ft <- width(ft, j = 3:6, width = 1.0)
ft <- width(ft, j = 7:8, width = 0.8)

# ---- 7. Save outputs ----
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/figures"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# Save as .docx
doc <- read_docx()
doc <- body_add_par(doc,
    "Table 3. Molecular docking of atropine and structural controls against known and novel pathway targets",
    style = "heading 2")
doc <- body_add_flextable(doc, ft)
print(doc, target = file.path(output_dir, "08_Table3_docking_main.docx"))
cat("\nSaved: 08_Table3_docking_main.docx\n")

# Save as .png
tryCatch({
  save_as_image(ft, path = file.path(output_dir, "08_Table3_docking_main.png"))
  cat("Saved: 08_Table3_docking_main.png\n")
}, error = function(e) {
  cat("PNG save skipped (requires webshot2):", e$message, "\n")
})

# Save underlying csv
write_csv(table3_wide,
          "C:/Projectbulid/Myopia/CP6_assembly/data/08_Table3_docking_data.csv")
cat("Saved: 08_Table3_docking_data.csv\n")

cat("\n=== END OF STEP 28 v2 ===\n")
