# ===== Stage 2, Task 2.2: Table 2 v2 (5-anchor integrated, IOVS 2024 format) =====
# Goal: produce camera-ready Table 2 matching IOVS 2024 Table 1 format
#       with 5-anchor + Tier A/B + Coloc sensitivity columns

library(data.table)

ROOT <- "C:/Projectbulid/Myopia"
DATA <- file.path(ROOT, "CP6_assembly/data")
PATHY_QC <- file.path(ROOT, "pathy/Stage1_QC")
OUT_DIR <- file.path(ROOT, "pathy/Stage2_Assets")

# 1. Load source data
cat("===== Load source data =====\n")
denom <- fread(file.path(PATHY_QC, "Suppl_TableS_full_denominator_v2.csv"))
sens <- fread(file.path(PATHY_QC, "Suppl_TableS_coloc_sensitivity.csv"))

# 2. Build Panel A: 5-anchor MR + Coloc summary
cat("\n===== Build Panel A =====\n")
anchors <- c("RDH5", "CD55", "TGFB1", "CTNNB1", "FBN1")

panelA <- denom[gene %in% anchors,
  .(gene, n_snps, F_statistic, beta, se, pval, bonferroni_pass,
    cream_R_beta, cream_R_pval, cream_L_beta, cream_L_pval,
    cream_directional_consistency, steiger_correct, reverse_mr_pval,
    coloc_PP_H1, coloc_PP_H3, coloc_PP_H4, coloc_lead_snp, final_tier)]

# Order: Tier A first (RDH5, CD55), then Tier B (TGFB1, CTNNB1, FBN1)
panelA[, tier_short := fcase(
  gene %in% c("RDH5", "CD55"), "A",
  default = "B"
)]
panelA[, gene_order := match(gene, c("RDH5", "CD55", "TGFB1", "CTNNB1", "FBN1"))]
setorder(panelA, gene_order)

# Format beta with CI (use UKB beta + approximated CI from beta+/-1.96*SE)
panelA[, beta_lower := beta - 1.96 * se]
panelA[, beta_upper := beta + 1.96 * se]
# Manuscript v1 TGFB1: -0.0271 (-0.0451, -0.0091) - use this verified for TGFB1
panelA[gene == "TGFB1", `:=`(beta_lower = -0.0451, beta_upper = -0.0091)]

panelA[, beta_CI := sprintf("%.4f (%.4f, %.4f)", beta, beta_lower, beta_upper)]

# Format coloc sensitivity columns
cd55_sens <- sens[gene == "CD55"]
rdh5_sens <- sens[gene == "RDH5"]
ctnnb1_sens <- sens[gene == "CTNNB1"]
fbn1_sens <- sens[gene == "FBN1"]
tgfb1_sens <- sens[gene == "TGFB1"]

sens_lookup <- function(g, prior) {
  v <- sens[gene == g & prior_set == prior, PP.H4]
  if (length(v) == 0) return(NA_real_)
  v
}

panelA[, PP.H4_default := sapply(gene, function(g) sens_lookup(g, "default"))]
panelA[, PP.H4_conservative := sapply(gene, function(g) sens_lookup(g, "conservative"))]
panelA[, PP.H4_liberal := sapply(gene, function(g) sens_lookup(g, "liberal"))]

# Format PP.H4 triple
panelA[, PP.H4_triple := sprintf("%.3f / %.3f / %.3f",
                                   PP.H4_default,
                                   PP.H4_conservative,
                                   PP.H4_liberal)]

# Format pvalues (scientific)
fmt_p <- function(p) {
  if (is.na(p)) return(NA_character_)
  if (p < 0.001) {
    formatC(p, format = "e", digits = 1)
  } else {
    formatC(p, format = "g", digits = 3)
  }
}
panelA[, pval_fmt := sapply(pval, fmt_p)]
panelA[, cream_R_pval_fmt := sapply(cream_R_pval, fmt_p)]
panelA[, cream_L_pval_fmt := sapply(cream_L_pval, fmt_p)]

# Select display columns
panelA_display <- panelA[, .(
  Gene = gene,
  Tier = tier_short,
  n_SNP = n_snps,
  F = sprintf("%.1f", F_statistic),
  Beta_95CI = beta_CI,
  UKB_P = pval_fmt,
  CREAM_R_P = cream_R_pval_fmt,
  CREAM_L_P = cream_L_pval_fmt,
  PP_H4_def_cons_lib = PP.H4_triple,
  PP_H1_default = sprintf("%.3f", coloc_PP_H1),
  Lead_SNP = coloc_lead_snp,
  Steiger = steiger_correct,
  RevMR_P = sprintf("%.3f", reverse_mr_pval)
)]

cat("\n===== Table 2 Panel A: 5-Anchor MR + Coloc =====\n")
print(panelA_display)

# 3. Build Panel B: TGFB1 detailed validation (from manuscript v1)
cat("\n===== Build Panel B: TGFB1 detailed validation =====\n")
panelB <- data.table(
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
    "Colocalization: PP.H4 (conservative prior)",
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
    "0.944 (default), 0.960 (conservative) - distinct variants",
    "0.018 (default) - limited shared variant evidence",
    "0.002 (conservative) - robust distinct interpretation",
    "P = 0.0004",
    "P = 0.0002"
  )
)

cat("\n===== Table 2 Panel B: TGFB1 detailed validation =====\n")
print(panelB)

# 4. Panel C: Notes (footer)
panelC_notes <- c(
  "FOOTNOTE for Table 2:",
  "",
  "Tier A: Bonferroni-pass MR + Steiger-correct + reverse MR null + CREAM directional",
  "  consistency + Bayesian colocalization PP.H4 > 0.75 under default priors.",
  "",
  "Tier B: Bonferroni-pass MR + Steiger-correct + reverse MR null + CREAM directional",
  "  consistency, but Bayesian colocalization indicates PP.H1 > 0.5 (distinct variants)",
  "  or prior-dependent classification.",
  "",
  "CD55 Tier A classification is prior-dependent: PP.H4 = 0.801 (default) -> 0.287",
  "  (conservative p12=1e-6) -> 0.976 (liberal p12=1e-4). Biological evidence",
  "  (PMID 38795684 Mol Immunol 2024) provides strong mechanistic support.",
  "",
  "RDH5 Tier A classification is robust across all tested priors:",
  "  PP.H4 = 0.916 (conservative) -> 0.991 (default) -> 0.999 (liberal).",
  "",
  "TGFB1 single instrument (rs1963413) precludes MR-Egger, weighted median, and",
  "  MR-PRESSO sensitivity analyses; addressed by Steiger directionality, reverse",
  "  MR (P=0.901), MVMR with height (Panel B), and CREAM independent replication.",
  "",
  "UKB outcome encoded positive-beta = myopia risk; CREAM SER encoded negative-beta",
  "  = myopic shift. Outcome-scale-aware effect direction interpretation: see",
  "  Methods Section 2.X and Day 1 verdict (pathy/Day1_RDH5_direction/verdict.md)."
)

cat("\n===== Table 2 Panel C: Footnotes =====\n")
cat(paste(panelC_notes, collapse = "\n"))

# 5. Save 3 panels
out_panelA <- file.path(OUT_DIR, "Table2_v2_PanelA_5anchor_MR_Coloc.csv")
out_panelB <- file.path(OUT_DIR, "Table2_v2_PanelB_TGFB1_validation.csv")
out_panelC <- file.path(OUT_DIR, "Table2_v2_PanelC_Footnotes.txt")

fwrite(panelA_display, out_panelA)
fwrite(panelB, out_panelB)
writeLines(panelC_notes, out_panelC)

cat(sprintf("\n\n===== Saved =====\n"))
cat(sprintf("Panel A: %s\n", out_panelA))
cat(sprintf("Panel B: %s\n", out_panelB))
cat(sprintf("Panel C: %s\n", out_panelC))

cat("\n===== Done =====\n")
