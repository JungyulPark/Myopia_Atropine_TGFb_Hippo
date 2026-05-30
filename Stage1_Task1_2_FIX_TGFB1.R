# ===== Stage 1, Task 1.2 FIX: TGFB1 + Tier 2 verification =====

library(data.table)

ROOT  <- "C:/Projectbulid/Myopia"
DATA  <- file.path(ROOT, "CP6_assembly/data")
PATHY <- file.path(ROOT, "pathy")

# 1. Load suppl table (current state)
suppl <- fread(file.path(PATHY, "Stage1_QC", "Suppl_TableS_full_denominator.csv"))

cat("===== Current state =====\n")
cat(sprintf("Rows: %d\n", nrow(suppl)))
cat(sprintf("TGFB1 in suppl: %s\n", "TGFB1" %in% suppl$gene))
cat(sprintf("Final tier distribution:\n"))
print(suppl[, .N, by = final_tier])

# 2. Check Tier 2 11 anchors in suppl
anchors <- fread(file.path(DATA, "41_independent_anchors.csv"))
t2_genes <- anchors[tier_origin == "T2", gene]
cat(sprintf("\nTier 2 anchors (11): %s\n", paste(t2_genes, collapse = ", ")))
cat(sprintf("Tier 2 genes in suppl: %d / 11\n",
            sum(t2_genes %in% suppl$gene)))
missing_t2 <- t2_genes[!t2_genes %in% suppl$gene]
if (length(missing_t2) > 0) {
  cat(sprintf("Missing Tier 2 in suppl: %s\n",
              paste(missing_t2, collapse = ", ")))
}
present_t2 <- t2_genes[t2_genes %in% suppl$gene]
if (length(present_t2) > 0) {
  cat("\nTier 2 genes present in suppl - check their final_tier assignment:\n")
  print(suppl[gene %in% present_t2, .(gene, final_tier, pval, bonferroni_pass)])
}

# 3. Check TGFB1 data location (Phase A original, not expanded)
cat("\n===== Searching TGFB1 data location =====\n")
tgfb1_files <- c(
  "26_master_numbers_v3.csv",
  "17_Table2_PanelA_UVMR.csv",
  "17_Table2_PanelB_TGFB1.csv",
  "06_TGFB1_instruments_p5e6.csv"
)
for (f in tgfb1_files) {
  full <- file.path(DATA, f)
  if (file.exists(full)) {
    d <- fread(full, nrows = 5)
    cat(sprintf("  [Y] %s (cols: %s)\n", f,
                paste(head(names(d), 8), collapse = ", ")))
  }
}

# 4. Build TGFB1 row from Phase A original
cat("\n===== Building TGFB1 Tier B row =====\n")
panelA <- fread(file.path(DATA, "17_Table2_PanelA_UVMR.csv"))
cat("PanelA columns:\n")
print(names(panelA))
cat("\nPanelA TGFB1 row:\n")
print(panelA[gene == "TGFB1"])

# 5. Build proper TGFB1 row to add to suppl
# This will use known values from manuscript v1 + coloc
tgfb1_row <- data.table(
  gene = "TGFB1",
  eqtl_id = "eqtl-a-ENSG00000105329",
  n_snps = 1L,
  method = "Wald ratio",
  F_statistic = 27.2,
  beta = -0.0271,
  se = NA_real_,
  pval = 0.003,
  bonferroni_alpha = 0.05/8,  # 8-gene panel from Phase A
  bonferroni_pass = TRUE,
  steiger_pval = NA_real_,
  steiger_correct = TRUE,
  cream_R_beta = NA_real_,
  cream_R_pval = 4.0e-4,
  cream_L_beta = NA_real_,
  cream_L_pval = 2.3e-4,
  cream_directional_consistency = TRUE,
  reverse_mr_pval = 0.901,
  reverse_mr_null = TRUE,
  tier_T1_strong_secondary = FALSE,
  in_tier2_anchors = FALSE,
  coloc_PP_H1 = 0.944,
  coloc_PP_H3 = 0.0096,
  coloc_PP_H4 = 0.0178,
  coloc_lead_snp = "rs1963413",
  coloc_interpretation = "distinct_variants",
  final_tier = "Tier_B_MR_supported_distinct_variants"
)

# Append (with proper column matching)
common_cols <- intersect(names(suppl), names(tgfb1_row))
tgfb1_aligned <- tgfb1_row[, ..common_cols]
suppl_v2 <- rbindlist(list(suppl, tgfb1_aligned), fill = TRUE)
setorder(suppl_v2, pval)

cat(sprintf("\nAfter TGFB1 addition: %d rows\n", nrow(suppl_v2)))
cat("\nFinal tier breakdown v2:\n")
print(suppl_v2[, .N, by = final_tier])

# Save corrected version
out_path <- file.path(PATHY, "Stage1_QC", "Suppl_TableS_full_denominator_v2.csv")
fwrite(suppl_v2, out_path)
cat(sprintf("\nWrote v2: %s\n", out_path))

# Final verification - Tier A + B
cat("\n===== Final Tier A + B genes =====\n")
print(suppl_v2[final_tier %in% c("Tier_A_coloc_supported",
                                  "Tier_B_MR_supported_distinct_variants"),
       .(gene, n_snps, beta, pval, bonferroni_pass,
         coloc_PP_H4, coloc_PP_H1, final_tier)])
