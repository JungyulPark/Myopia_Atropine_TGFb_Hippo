# ============================================================================
# 20_supp_tableS1_intersection_v2.R
# Purpose: Build Supplementary Table S1 (47 intersection genes + network metrics)
# Merges Step3_Intersection_Genes.csv and Step3_Hub_Gene_Analysis.csv
# ============================================================================

required_pkgs <- c("readr", "dplyr", "flextable", "officer")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
  }
}

library(readr)
library(dplyr)
library(flextable)
library(officer)

Sys.setlocale("LC_ALL", "C")

cat("\n=== STEP 37.2: Build Supplementary Table S1 ===\n")

# 1. Paths
intersection_path <- "C:/Projectbulid/Myopia/CP1/results/Step3_Intersection_Genes.csv"
hub_path          <- "C:/Projectbulid/Myopia/CP1/results/Step3_Hub_Gene_Analysis.csv"

# 2. Load
intersection_raw <- read_csv(intersection_path, show_col_types = FALSE)
hub_raw          <- read_csv(hub_path,          show_col_types = FALSE)

# 3. Merge & Clean
# We keep all 47 genes from intersection. Genes not in hub_raw are singletons (Degree=0).
s1_data <- intersection_raw %>%
  left_join(hub_raw %>% select(Gene, Degree, Betweenness_Centrality, Closeness_Centrality), by = "Gene") %>%
  mutate(
    Degree = ifelse(is.na(Degree), 0, Degree),
    Betweenness_Centrality = ifelse(is.na(Betweenness_Centrality), 0, round(Betweenness_Centrality, 4)),
    Closeness_Centrality = ifelse(is.na(Closeness_Centrality), 0, round(Closeness_Centrality, 4))
  ) %>%
  arrange(desc(Degree), Gene) %>%
  select(
    Gene,
    `Receptor Type` = Receptor_Type,
    Degree,
    `Betweenness Centrality` = Betweenness_Centrality,
    `Closeness Centrality` = Closeness_Centrality,
    `Atropine Sources` = Atropine_Sources,
    `Myopia Sources` = Myopia_Sources
  )

cat("Successfully merged. Total rows:", nrow(s1_data), "\n")

# 4. Build flextable
ft <- flextable(s1_data) %>%
  theme_booktabs() %>%
  bold(part = "header") %>%
  align(align = "center", part = "all") %>%
  align(j = c("Gene", "Atropine Sources", "Myopia Sources"), align = "left") %>%
  fontsize(size = 9, part = "all") %>%
  autofit() %>%
  set_caption(caption = "Supplementary Table S1. Details of the 47 intersecting genes between atropine targets and myopia-related genes.")

# 5. Save DOCX and CSV
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/figures"
data_dir   <- "C:/Projectbulid/Myopia/CP6_assembly/data"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
if (!dir.exists(data_dir))   dir.create(data_dir, recursive = TRUE)

# CSV
csv_out <- file.path(data_dir, "20_Supp_TableS1_Intersection.csv")
write_csv(s1_data, csv_out)

# DOCX
docx_out <- file.path(output_dir, "20_Supp_TableS1_Intersection.docx")
doc <- read_docx()
doc <- body_add_par(doc, "Supplementary Table S1", style = "heading 1")
doc <- body_add_par(doc, "Details of the 47 intersecting genes, their source databases, and pharmacological receptor classifications, alongside topological metrics (degree, betweenness, closeness) within the protein-protein interaction network.", style = "Normal")
doc <- body_add_flextable(doc, ft)

print(doc, target = docx_out)

cat("Outputs saved:\n")
cat(" -", docx_out, "\n")
cat(" -", csv_out, "\n")
cat("=== END OF STEP 37.2 ===\n")
