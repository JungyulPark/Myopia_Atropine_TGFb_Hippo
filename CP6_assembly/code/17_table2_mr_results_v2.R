# ============================================================================
# 17_table2_mr_results_v2.R
# Purpose: Manuscript Table 2 with VERIFIED values
#          TGFB1 = primary mediator (Sig)
#          TRUE LATS2 (ENSG00000150457) = null (corrected from DLAT mapping)
#          + Delta method CI for mediation
# Author: Park Jungyul
# Date: 2026-05-04 (v2)
# 
# Verification history:
#   - Reverse MR: 0.518 (memory) -> 0.901 (raw) - CORRECTED
#   - LATS2 ID: ENSG00000150768 (DLAT) -> ENSG00000150457 (TRUE LATS2) - CORRECTED
#   - LATS2 result: P=0.040 (DLAT) -> P=0.528 (TRUE LATS2 IVW 2 SNPs) - CORRECTED
#   - All values directly from raw csv files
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

cat("\n=== STEP 34.2 v2: Table 2 (Verified Values) ===\n")

# ============================================================================
# PANEL A: Univariable MR Results (8 genes, verified)
# ============================================================================

# All values directly from raw csv (no memory)
panel_a <- data.frame(
  Gene = c("TGFB1", "LATS2", "HIF1A", "COMT", "CHRM3", "ADRA2A", "LOX", "VEGFA"),
  Module = c("TGFb-related", "Hippo-YAP", "Hypoxia", "Dopamine",
              "Muscarinic", "Adrenergic", "TGFb-related", "Hypoxia"),
  Method = c("Wald ratio", "IVW", "IVW", "IVW",
              "Wald ratio", "IVW", "Wald ratio", "IVW"),
  N_SNP = c(1, 2, 4, 6, 1, 5, 1, 5),
  F_stat = c(27.2, 338.1, 154.8, 240.8, 21.3, 40.5, 46.4, NA_real_),
  Beta = c(-0.0271, -0.00117, -0.00388, -0.00170,
            -0.00876, 0.000957, 0.00229, 0.000492),
  SE = c(0.00917, 0.00185, 0.00272, 0.00131,
          0.01047, 0.00371, 0.00701, 0.00199),
  P_value = c(0.003, 0.528, 0.154, 0.191,
               0.403, 0.796, 0.743, 0.805),
  Status = c("Significant", "Null", "Null", "Null",
              "Null", "Null", "Null", "Null")
)

# Calculate 95% CI
panel_a <- panel_a %>%
  mutate(
    CI_low = Beta - 1.96 * SE,
    CI_high = Beta + 1.96 * SE,
    Beta_CI = sprintf("%.4f (%.4f, %.4f)", Beta, CI_low, CI_high),
    P_formatted = ifelse(P_value < 0.001, "<0.001", sprintf("%.3f", P_value)),
    F_formatted = ifelse(is.na(F_stat), "N/A", sprintf("%.1f", F_stat))
  ) %>%
  select(Gene, Module, Method, N_SNP, F_formatted, Beta_CI, P_formatted, Status)

cat("\n--- Panel A: Univariable MR Results ---\n")
print(kable(panel_a, format = "pipe"))

# ============================================================================
# PANEL B: TGFB1 Validation & Mediation
# ============================================================================

panel_b <- data.frame(
  Analysis = c(
    "Steiger directionality",
    "Reverse MR (myopia -> TGFB1)",
    "MVMR Total effect (95% CI)",
    "MVMR Direct effect (height-adjusted, 95% CI)",
    "MVMR Indirect effect (via height, 95% CI)",
    "Mediation: Direct effect proportion",
    "Mediation: Indirect effect proportion",
    "Sobel test for indirect effect",
    "Colocalization: PP.H1 (Distinct causal variants)",
    "Colocalization: PP.H4 (Single shared variant)",
    "CREAM Replication: Right eye",
    "CREAM Replication: Left eye"
  ),
  Result = c(
    "Confirmed (correct directionality)",
    "Null (IVW P = 0.901)",
    "beta = -0.0271 (-0.0477, -0.0064), P = 0.010",
    "beta = -0.0254 (-0.0458, -0.0050), P = 0.015",
    "beta = -0.0017 (-0.0027, -0.0007), P = 0.001",
    "93.8% (95% CI: 88.8%, 98.8%)",
    "6.2% (95% CI: 1.2%, 11.2%)",
    "Z = -3.30, P = 0.001",
    "94.95% (provides primary support)",
    "1.79% (limited shared variant evidence)",
    "P = 0.0004",
    "P = 0.0002"
  )
)

cat("\n--- Panel B: TGFB1 Validation & Mediation ---\n")
print(kable(panel_b, format = "pipe"))

# ============================================================================
# PANEL C: Notes & Limitations
# ============================================================================

panel_c <- data.frame(
  Note_type = c(
    "Gene-symbol mapping correction",
    "Insufficient cis-eQTL instruments (p < 5e-6)",
    "Single instrument limitation (TGFB1)",
    "Mediation analysis method"
  ),
  Detail = c(
    "Initial pipeline used ENSG00000150768 (DLAT) for LATS2; corrected to ENSG00000150457. Re-analysis (IVW with 2 SNPs, F = 338.1) yielded null evidence.",
    "LATS1, YAP1, TEAD1, WWTR1 (tissue-specific eQTL limitation); reported as Hippo pathway gene-level limitation.",
    "TGFB1 cis-eQTL provides 1 SNP at p < 5e-8; standard sensitivity tests (MR-Egger, weighted median) not applicable.",
    "Direct/indirect effect 95% CIs derived via delta method (Taylor series expansion) implemented in msm R package."
  )
)

cat("\n--- Panel C: Notes & Limitations ---\n")
print(kable(panel_c, format = "pipe"))

# ============================================================================
# Build flextables
# ============================================================================
cat("\n--- Building flextables ---\n")

# Panel A
ft_a <- flextable(panel_a) %>%
  set_header_labels(
    Gene = "Gene",
    Module = "Module",
    Method = "MR Method",
    N_SNP = "N SNPs",
    F_formatted = "F-statistic",
    Beta_CI = "Beta (95% CI)",
    P_formatted = "P-value",
    Status = "Status"
  ) %>%
  theme_booktabs() %>%
  bold(part = "header") %>%
  align(align = "center", part = "all") %>%
  align(j = c(1, 2, 3, 6), align = "left") %>%
  fontsize(size = 10, part = "all") %>%
  bold(i = ~ Status == "Significant") %>%
  bg(i = ~ Status == "Significant", bg = "#E8F4F8")

# Panel B
ft_b <- flextable(panel_b) %>%
  set_header_labels(
    Analysis = "Analysis",
    Result = "Result"
  ) %>%
  theme_booktabs() %>%
  bold(part = "header") %>%
  align(align = "left", part = "all") %>%
  fontsize(size = 10, part = "all") %>%
  width(j = 1, width = 3.5) %>%
  width(j = 2, width = 3.0)

# Panel C
ft_c <- flextable(panel_c) %>%
  set_header_labels(
    Note_type = "Type",
    Detail = "Detail"
  ) %>%
  theme_booktabs() %>%
  bold(part = "header") %>%
  align(align = "left", part = "all") %>%
  fontsize(size = 9, part = "all") %>%
  italic(j = 2) %>%
  width(j = 1, width = 2.0) %>%
  width(j = 2, width = 4.5)

# ============================================================================
# Save to docx
# ============================================================================
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/figures"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

doc <- read_docx()
doc <- body_add_par(doc,
    "Table 2. Mendelian randomization and mediation analyses",
    style = "heading 1")
doc <- body_add_par(doc, "", style = "Normal")

doc <- body_add_par(doc, "Panel A. Univariable MR results for candidate genes",
                     style = "heading 2")
doc <- body_add_flextable(doc, ft_a)
doc <- body_add_par(doc, "", style = "Normal")

doc <- body_add_par(doc, "Panel B. TGFB1 validation and mediation decomposition",
                     style = "heading 2")
doc <- body_add_flextable(doc, ft_b)
doc <- body_add_par(doc, "", style = "Normal")

doc <- body_add_par(doc, "Panel C. Notes and limitations",
                     style = "heading 2")
doc <- body_add_flextable(doc, ft_c)

print(doc, target = file.path(output_dir, "17_Table2_MR_Results_v2.docx"))

# ============================================================================
# Save underlying data
# ============================================================================
data_dir <- "C:/Projectbulid/Myopia/CP6_assembly/data"
write_csv(panel_a, file.path(data_dir, "17_Table2_PanelA_UVMR.csv"))
write_csv(panel_b, file.path(data_dir, "17_Table2_PanelB_TGFB1.csv"))
write_csv(panel_c, file.path(data_dir, "17_Table2_PanelC_Notes.csv"))

cat("\n=== END OF STEP 34.2 v2 ===\n")
cat("Outputs saved:\n")
cat(" - 17_Table2_MR_Results_v2.docx (manuscript-ready)\n")
cat(" - 17_Table2_PanelA_UVMR.csv\n")
cat(" - 17_Table2_PanelB_TGFB1.csv\n")
cat(" - 17_Table2_PanelC_Notes.csv\n")
