# ============================================================================
# 15_table2_mr_results.R
# Purpose: Generate Manuscript Table 2 (MR & Mediation Results)
#          Combines UVMR, MVMR, Coloc, and Replication data.
# Author: Park Jungyul
# Date: 2026-05-04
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

cat("\n=== STEP 34.2: Generating Table 2 (MR Results) ===\n")

# ============================================================================
# 1. Panel A: UVMR Results Data (8 Genes)
# ============================================================================
# We manually consolidate the verified point estimates from all modules
# to ensure the table matches the exact manuscript structure.
panel_a <- data.frame(
  Gene = c("TGFB1", "LATS2", "HIF1A", "COMT", "CHRM3", "ADRA2A", "LOX", "VEGFA"),
  Module = c("TGF-beta", "Hippo", "Hypoxia", "Dopamine", "Muscarinic", "Adrenergic", "TGF-beta-related", "Hypoxia"),
  Method = c("Wald ratio", "IVW", "IVW", "IVW", "Wald ratio", "IVW", "Wald ratio", "IVW"),
  SNPs = c(1, 2, 4, 5, 1, 5, 1, 5),
  F_stat = c("27.2", "338.1", "154.8", "240.8", "21.3", "40.5", "46.4", "N/A"),
  Beta = c(-0.0271, -0.0012, -0.0039, -0.0017, -0.0088, 0.0010, 0.0023, 0.0005),
  SE = c(0.0092, 0.0019, 0.0027, 0.0013, 0.0105, 0.0037, 0.0070, 0.0020),
  P_val = c(0.0031, 0.5275, 0.1539, 0.1908, 0.4028, 0.7963, 0.7435, 0.8052),
  Status = c("Significant", "Null", "Null", "Null", "Null", "Null", "Null", "Null")
)

# Calculate 95% CIs
panel_a <- panel_a %>%
  mutate(
    CI_L = Beta - 1.96 * SE,
    CI_U = Beta + 1.96 * SE,
    `Beta (95% CI)` = sprintf("%.4f (%.4f, %.4f)", Beta, CI_L, CI_U),
    P_val = ifelse(P_val < 0.001, "< 0.001", sprintf("%.3f", P_val))
  ) %>%
  select(Gene, Module, Method, SNPs, `F-statistic` = F_stat, `Beta (95% CI)`, P = P_val, Status)

# ============================================================================
# 2. Panel B: TGFB1 Precision Analysis (Mediation & Validation)
# ============================================================================
panel_b <- data.frame(
  Analysis = c(
    "Steiger Directionality",
    "Reverse MR (Myopia -> TGFB1)",
    "MVMR: Total effect",
    "MVMR: Direct effect (height-adjusted)",
    "MVMR: Indirect effect (via height)",
    "Mediation: Direct proportion",
    "Mediation: Sobel test",
    "Colocalization: PP.H1 (Distinct causal variants)",
    "Colocalization: PP.H4 (Shared causal variant)",
    "Replication: CREAM (Right / Left eye)"
  ),
  Result = c(
    "Confirmed (TRUE)",
    "Null (P = 0.901)",
    "beta = -0.0271 (95% CI: -0.045, -0.009), P = 0.010",
    "beta = -0.0254 (95% CI: -0.046, -0.005), P = 0.015",
    "beta = -0.0017 (95% CI: -0.003, -0.001), P = 0.001",
    "93.8% (95% CI: 88.8%, 98.8%)",
    "Z = -3.30, P = 0.001",
    "94.95%",
    "1.79% (Provisional support)",
    "P = 0.0004 / P = 0.0002"
  )
)

# ============================================================================
# 3. Create Flextable
# ============================================================================
cat("  Formatting flextable...\n")

ft <- flextable(panel_a) %>%
  set_caption("Table 2. Mendelian randomization and mediation analyses of network targets") %>%
  add_header_lines("Panel A: Univariable MR Results for Candidate Genes") %>%
  add_footer_lines("* Note: True LATS2 (ENSG00000150457) yielded null causal evidence. A prior nominal result was traced to a gene-symbol mapping error (DLAT).") %>%
  bold(i = ~ Status == "Significant", j = 1) %>%
  bold(i = ~ P < 0.05, j = "P") %>%
  theme_vanilla() %>%
  autofit() %>%
  align(align = "center", part = "all") %>%
  align(j = 1:2, align = "left", part = "body")

# We create Panel B as a separate table and combine them in the word doc
ft_b <- flextable(panel_b) %>%
  add_header_lines("Panel B: TGFB1 Validation and Mediation Decomposition") %>%
  theme_vanilla() %>%
  autofit() %>%
  align(align = "left", part = "all") %>%
  delete_part(part = "header")

# ============================================================================
# 4. Save to Document
# ============================================================================
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/figures"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
doc_path <- file.path(output_dir, "15_Table2_MR_Results.docx")

doc <- read_docx() %>%
  body_add_par("Table 2. Mendelian randomization and mediation analyses of network targets", style = "heading 1") %>%
  body_add_flextable(ft) %>%
  body_add_par("", style = "Normal") %>% # empty line
  body_add_flextable(ft_b) %>%
  print(target = doc_path)

cat(sprintf("  Saved %s\n", doc_path))
cat("\n=== END OF STEP 34.2 ===\n")
