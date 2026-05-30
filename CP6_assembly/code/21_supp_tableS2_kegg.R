# ============================================================================
# 21_supp_tableS2_kegg.R
# Purpose: Build Supplementary Table S2 (Top 20 KEGG pathways)
# Source: CP1/results/Step4_KEGG_Pathways.csv
# ============================================================================

required_pkgs <- c("readr", "dplyr", "stringr", "flextable", "officer")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
  }
}

library(readr)
library(dplyr)
library(stringr)
library(flextable)
library(officer)

Sys.setlocale("LC_ALL", "C")

cat("\n=== STEP 37.3: Build Supplementary Table S2 (KEGG) ===\n")

# 1. Path
kegg_path <- "C:/Projectbulid/Myopia/CP1/results/Step4_KEGG_Pathways.csv"

# 2. Load and filter Top 20
kegg_raw <- read_csv(kegg_path, show_col_types = FALSE)

s2_data <- kegg_raw %>%
  arrange(P_value) %>%
  head(20) %>%
  mutate(
    P_value = formatC(P_value, format = "e", digits = 2),
    FDR = formatC(FDR, format = "e", digits = 2),
    # Clean the Genes column from "['A', 'B']" to "A, B"
    Genes = str_replace_all(Genes, "\\['|'\\]", ""),
    Genes = str_replace_all(Genes, "', '", ", ")
  ) %>%
  select(
    `KEGG ID` = Term,
    Description,
    `P-value` = P_value,
    `FDR` = FDR,
    `Gene Count` = Gene_count,
    `Mapped Genes` = Genes
  )

# 3. Build flextable
ft <- flextable(s2_data) %>%
  theme_booktabs() %>%
  bold(part = "header") %>%
  align(align = "center", part = "all") %>%
  align(j = c("Description", "Mapped Genes"), align = "left") %>%
  fontsize(size = 9, part = "all") %>%
  width(j = "Description", width = 2.5) %>%
  width(j = "Mapped Genes", width = 4.0) %>%
  set_caption(caption = "Supplementary Table S2. Top 20 KEGG pathways enriched among the 47 intersecting genes.")

# 4. Save
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/figures"
data_dir   <- "C:/Projectbulid/Myopia/CP6_assembly/data"

csv_out <- file.path(data_dir, "21_Supp_TableS2_KEGG.csv")
write_csv(s2_data, csv_out)

docx_out <- file.path(output_dir, "21_Supp_TableS2_KEGG.docx")
doc <- read_docx()
doc <- body_add_par(doc, "Supplementary Table S2", style = "heading 1")
doc <- body_add_par(doc, "Top 20 significantly enriched KEGG pathways derived from the 47 shared genes between atropine targets and myopia-related genes. Note: The Hippo signaling pathway (hsa04390) emerged at rank #157 (FDR=0.013) within this core intersection, but serves as the downstream convergent target for the 4 receptor classes as demonstrated in the extended connectivity analysis.", style = "Normal")
doc <- body_add_flextable(doc, ft)

print(doc, target = docx_out)

cat("Outputs saved:\n")
cat(" -", docx_out, "\n")
cat(" -", csv_out, "\n")
cat("=== END OF STEP 37.3 ===\n")
