# ===== Stage 1, Task 1.2 FINAL: TGFB1 row append + lock =====
# Goal: append TGFB1 row to Suppl_TableS_full_denominator using
#       verified numbers from PanelA + PanelB + master_numbers_v3

library(data.table)

ROOT  <- "C:/Projectbulid/Myopia"
DATA  <- file.path(ROOT, "CP6_assembly/data")
PATHY <- file.path(ROOT, "pathy")

# 1. Load current suppl (112 rows)
suppl <- fread(file.path(PATHY, "Stage1_QC", "Suppl_TableS_full_denominator.csv"))
cat(sprintf("Current rows: %d\n", nrow(suppl)))
cat(sprintf("Current columns: %s\n", paste(names(suppl), collapse = ", ")))

# 2. Construct TGFB1 row with VERIFIED values from PanelA+PanelB+master_numbers
tgfb1_row <- data.table(
  gene = "TGFB1",
  eqtl_id = "eqtl-a-ENSG00000105329",
  n_snps = 1L,
  method = "Wald ratio",
  F_statistic = 27.2,
  beta = -0.0271,
  se = NA_real_,            # not in PanelA; 95% CI = (-0.0451, -0.0091) implies SE ~0.0092
  pval = 0.003,
  bonferroni_alpha = 0.05/8,  # 8-gene phase A panel
  bonferroni_pass = TRUE,
  steiger_pval = NA_real_,   # PanelB says "Confirmed" but no exact P
  steiger_correct = TRUE,
  cream_R_beta = 0.252,
  cream_R_pval = 4.0e-4,
  cream_L_beta = 0.264,
  cream_L_pval = 2.3e-4,
  cream_directional_consistency = TRUE,
  reverse_mr_pval = 0.901,
  reverse_mr_null = TRUE,
  tier_T1_strong_secondary = FALSE,  # TGFB1 is Phase A original, not Tier 1 secondary
  in_tier2_anchors = FALSE,
  coloc_PP_H1 = 0.9495,
  coloc_PP_H3 = NA_real_,    # not in PanelB
  coloc_PP_H4 = 0.0179,
  coloc_lead_snp = "rs1963413",
  coloc_interpretation = "distinct_variants",
  final_tier = "Tier_B_MR_supported_distinct_variants"
)

# 3. Align columns
common_cols <- intersect(names(suppl), names(tgfb1_row))
missing_in_tgfb1 <- setdiff(names(suppl), names(tgfb1_row))
extra_in_tgfb1  <- setdiff(names(tgfb1_row), names(suppl))
cat(sprintf("\nCommon columns: %d\n", length(common_cols)))
cat(sprintf("Missing in tgfb1 (will be NA): %s\n",
            paste(missing_in_tgfb1, collapse = ", ")))
cat(sprintf("Extra in tgfb1 (will be dropped): %s\n",
            paste(extra_in_tgfb1, collapse = ", ")))

# 4. Append with fill = TRUE
suppl_v2 <- rbindlist(list(suppl, tgfb1_row), fill = TRUE)
setorder(suppl_v2, pval, na.last = TRUE)

cat(sprintf("\nAfter TGFB1 append: %d rows\n", nrow(suppl_v2)))

# 5. Verify TGFB1 row
cat("\n===== TGFB1 row in v2 =====\n")
print(suppl_v2[gene == "TGFB1",
       .(gene, n_snps, beta, pval, bonferroni_pass,
         cream_R_pval, cream_L_pval, coloc_PP_H1, coloc_PP_H4,
         coloc_lead_snp, final_tier)])

# 6. Final tier breakdown
cat("\n===== Final tier breakdown (v2) =====\n")
print(suppl_v2[, .N, by = final_tier])

# 7. All 5 anchors check
cat("\n===== All 5 anchors verification =====\n")
print(suppl_v2[gene %in% c("RDH5", "CD55", "TGFB1", "CTNNB1", "FBN1"),
       .(gene, n_snps, F_statistic, beta, pval,
         cream_R_pval, cream_L_pval, coloc_PP_H4, coloc_PP_H1,
         final_tier)])

# 8. Save v2
out_path <- file.path(PATHY, "Stage1_QC", "Suppl_TableS_full_denominator_v2.csv")
fwrite(suppl_v2, out_path)
cat(sprintf("\nWrote v2: %s\n", out_path))
cat(sprintf("Total rows: %d (expected: 113)\n", nrow(suppl_v2)))
