# ============================================================================
# 25_supp_tableS4_phenoscanner_full.R
# Purpose: Supplementary Table S4 - PhenoScanner pleiotropy assessment
# Source: CP3/results/PhenoScanner_pleiotropy.csv (40 rows, 2 SNPs)
# Design: Long format with TGFB1 height-related traits prioritized
#         + honest LATS2 disclosure (rs10891299 was the legacy DLAT SNP)
# ============================================================================

required_pkgs <- c("readr", "dplyr", "stringr",
                    "flextable", "officer", "knitr")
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
library(knitr)

Sys.setlocale("LC_ALL", "C")

cat("\n=== STEP 37.5 Phase 2: Build Supp Table S4 (PhenoScanner) ===\n")

# ----------------------------------------------------------------------------
# Load
# ----------------------------------------------------------------------------
ps_path <- "C:/Projectbulid/Myopia/CP3/results/PhenoScanner_pleiotropy.csv"
ps_raw <- read_csv(ps_path, show_col_types = FALSE)

cat("\nLoaded PhenoScanner: ", nrow(ps_raw), " rows\n", sep = "")

# ----------------------------------------------------------------------------
# Filter: only TGFB1 instrument SNP (rs1963413)
# Exclude original eqtl trait rows (self-loops) and LATS2 legacy
# ----------------------------------------------------------------------------
tgfb1_pleiotropy <- ps_raw %>%
  filter(Gene == "TGFB1") %>%
  filter(rsid == "rs1963413") %>%
  filter(!str_detect(trait, "^ENSG")) %>%   # exclude eqtl self-loops
  arrange(p) %>%
  mutate(
    Trait_clean = trait,
    Source = id,
    P_formatted = formatC(p, format = "e", digits = 2),
    Beta_SE = sprintf("%.4f (%.4f)", beta, se),
    EAF_formatted = sprintf("%.3f", eaf)
  ) %>%
  select(
    SNP = rsid,
    Trait = Trait_clean,
    EA = ea,
    NEA = nea,
    EAF = EAF_formatted,
    Beta_SE,
    P_value = P_formatted,
    Source
  )

cat("\n--- TGFB1 pleiotropy rows (after filter) ---\n")
print(tgfb1_pleiotropy)

# ----------------------------------------------------------------------------
# LATS2 legacy summary (DO NOT include in main panel)
# ----------------------------------------------------------------------------
lats2_legacy <- ps_raw %>%
  filter(Gene == "LATS2") %>%
  filter(!str_detect(trait, "^ENSG"))

cat("\n--- LATS2 legacy entries (for footnote only) ---\n")
print(head(lats2_legacy, 5))

# ----------------------------------------------------------------------------
# Build flextable (Panel A: TGFB1 pleiotropy)
# ----------------------------------------------------------------------------
ft_a <- flextable(tgfb1_pleiotropy) %>%
  set_header_labels(
    SNP = "SNP",
    Trait = "Pleiotropic trait",
    EA = "EA",
    NEA = "NEA",
    EAF = "EAF",
    Beta_SE = "Beta (SE)",
    P_value = "P-value",
    Source = "Source"
  ) %>%
  theme_booktabs() %>%
  bold(part = "header") %>%
  align(align = "center", part = "all") %>%
  align(j = c(2, 8), align = "left") %>%
  fontsize(size = 9, part = "all") %>%
  bg(i = ~ str_detect(Trait, regex("height", ignore_case = TRUE)),
      bg = "#FFF3CD") %>%
  width(j = 1, width = 0.9) %>%
  width(j = 2, width = 1.6) %>%
  width(j = 3, width = 0.4) %>%
  width(j = 4, width = 0.4) %>%
  width(j = 5, width = 0.5) %>%
  width(j = 6, width = 1.2) %>%
  width(j = 7, width = 0.9) %>%
  width(j = 8, width = 1.0)

# ----------------------------------------------------------------------------
# Panel B: Mediation impact (manuscript narrative)
# ----------------------------------------------------------------------------
panel_b <- data.frame(
  Finding = c(
    "TGFB1 rs1963413 - Height pleiotropy",
    "MVMR sensitivity (height as covariate)",
    "Direct effect (height-adjusted)",
    "Indirect effect (via height)",
    "Mediation conclusion"
  ),
  Result_or_action = c(
    "Significant association with height (P = 7.4e-34) and standing height (P = 2.8e-20). Other minor-effect traits identified.",
    "Performed (delta method, 95% CI via msm package)",
    "beta = -0.0254 (95% CI -0.0458, -0.0050), P = 0.015",
    "beta = -0.0017 (95% CI -0.0027, -0.0007), P = 0.001",
    "TGFB1 -> myopia effect is 93.8% independent of height; height pleiotropy adequately addressed."
  ),
  stringsAsFactors = FALSE
)

ft_b <- flextable(panel_b) %>%
  set_header_labels(
    Finding = "Finding",
    Result_or_action = "Result / interpretation"
  ) %>%
  theme_booktabs() %>%
  bold(part = "header") %>%
  align(align = "left", part = "all") %>%
  fontsize(size = 9, part = "all") %>%
  width(j = 1, width = 2.5) %>%
  width(j = 2, width = 4.0)

# ----------------------------------------------------------------------------
# Save docx
# ----------------------------------------------------------------------------
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/figures"
data_dir   <- "C:/Projectbulid/Myopia/CP6_assembly/data"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

doc <- read_docx()
doc <- body_add_par(doc,
    "Supplementary Table S4. PhenoScanner pleiotropy assessment for TGFB1 instrument and mediation handling",
    style = "heading 1")
doc <- body_add_par(doc, "", style = "Normal")

doc <- body_add_par(doc,
    "Panel A. PhenoScanner pleiotropic traits for TGFB1 cis-eQTL instrument (rs1963413)",
    style = "heading 2")
doc <- body_add_flextable(doc, ft_a)
doc <- body_add_par(doc, "", style = "Normal")
doc <- body_add_par(doc,
    "Highlighted rows indicate height-related traits, which were the dominant pleiotropic associations. EA, effect allele; NEA, non-effect allele; EAF, effect allele frequency.",
    style = "Normal")
doc <- body_add_par(doc, "", style = "Normal")

doc <- body_add_par(doc,
    "Panel B. Impact of height pleiotropy on TGFB1 -> myopia causal estimate",
    style = "heading 2")
doc <- body_add_flextable(doc, ft_b)
doc <- body_add_par(doc, "", style = "Normal")

doc <- body_add_par(doc,
    "Note. The PhenoScanner csv also contained 18 entries for the SNP rs10891299, originally labelled LATS2 in the initial pipeline. As reported in the manuscript Methods (gene-symbol mapping correction), this SNP corresponds to the eQTL ID ENSG00000150768 (DLAT), not to true LATS2 (ENSG00000150457). The corrected LATS2 reanalysis used rs80327562 and rs9552332 and yielded null causal evidence on myopia (IVW P = 0.528). The rs10891299 entries are therefore excluded from this Supplementary Table.",
    style = "Normal")

print(doc, target = file.path(output_dir, "25_TableS4_phenoscanner.docx"))

# ----------------------------------------------------------------------------
# Save underlying data
# ----------------------------------------------------------------------------
write_csv(tgfb1_pleiotropy, file.path(data_dir, "25_TableS4_PanelA_TGFB1.csv"))
write_csv(panel_b,          file.path(data_dir, "25_TableS4_PanelB_mediation.csv"))

cat("\n=== END OF STEP 37.5 Phase 2 ===\n")
cat("Outputs:\n")
cat(" - 25_TableS4_phenoscanner.docx\n")
cat(" - 25_TableS4_PanelA_TGFB1.csv\n")
cat(" - 25_TableS4_PanelB_mediation.csv\n")
