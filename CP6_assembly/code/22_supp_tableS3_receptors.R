# ============================================================================
# 22_supp_tableS3_receptors.R
# Purpose: Build Supplementary Table S3 (Atropine 4 receptor class targets)
# Source: CP1/results/Step1_Atropine_Targets.csv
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

cat("\n=== STEP 37.4: Build Supplementary Table S3 (Atropine Receptors) ===\n")

# 1. Path
targets_path <- "C:/Projectbulid/Myopia/CP1/results/Step1_Atropine_Targets.csv"

# 2. Load and filter for the 4 primary classes
targets_raw <- read_csv(targets_path, show_col_types = FALSE)

s3_data <- targets_raw %>%
  filter(Receptor_Type %in% c("Muscarinic", "Nicotinic", "Adrenergic", "Dopamine")) %>%
  arrange(Receptor_Type, Gene) %>%
  select(
    `Receptor Class` = Receptor_Type,
    `Target Gene` = Gene,
    `Source Databases` = Sources,
    `Detection Count` = N_Sources
  )

cat("Found", nrow(s3_data), "genes across the 4 receptor classes.\n")

# 3. Build flextable
ft <- flextable(s3_data) %>%
  theme_booktabs() %>%
  bold(part = "header") %>%
  merge_v(j = "Receptor Class") %>% # Vertically merge the class names for visual elegance
  valign(j = "Receptor Class", valign = "top") %>%
  align(align = "center", part = "all") %>%
  align(j = c("Receptor Class", "Target Gene", "Source Databases"), align = "left") %>%
  fontsize(size = 9, part = "all") %>%
  autofit() %>%
  set_caption(caption = "Supplementary Table S3. The four primary receptor classes targeted by atropine and their specific mapped genes.")

# 4. Save
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/figures"
data_dir   <- "C:/Projectbulid/Myopia/CP6_assembly/data"

csv_out <- file.path(data_dir, "22_Supp_TableS3_Receptors.csv")
write_csv(s3_data, csv_out)

docx_out <- file.path(output_dir, "22_Supp_TableS3_Receptors.docx")
doc <- read_docx()
doc <- body_add_par(doc, "Supplementary Table S3", style = "heading 1")
doc <- body_add_par(doc, "The four primary receptor classes (muscarinic, nicotinic, adrenergic, and dopaminergic) targeted by atropine, identified through the Comparative Toxicogenomics Database (CTD), DrugBank, and SwissTargetPrediction.", style = "Normal")
doc <- body_add_flextable(doc, ft)

print(doc, target = docx_out)

cat("Outputs saved:\n")
cat(" -", docx_out, "\n")
cat(" -", csv_out, "\n")
cat("=== END OF STEP 37.4 ===\n")
