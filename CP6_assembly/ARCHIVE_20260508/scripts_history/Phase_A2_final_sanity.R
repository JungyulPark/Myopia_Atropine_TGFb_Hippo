library(data.table)
inst <- fread("C:/Projectbulid/Myopia/CP6_assembly/phase_A2/56_phaseA2_instruments_v2.csv")

cat("=== TGFB2 from 56_phaseA2_instruments_v2.csv ===\n")
print(inst[gene == "TGFB2"])

# 그리고 직접 GTEx fibroblast file에서 TGFB1을 1번 확인 (positive control)
fib <- fread("C:/Projectbulid/Myopia/CP6_assembly/phase_A2/gtex_v8_signif/Cells_Cultured_fibroblasts.v8.signif_variant_gene_pairs.txt.gz")
cat(sprintf("\nTotal rows in fibroblast signif file: %d\n", nrow(fib)))
cat(sprintf("Unique gene_ids in this file: %d\n", uniqueN(fib$gene_id)))

# TGFB1 (ENSG00000105329) - it MUST exist in fibroblast (it's a well-known eGene)
tgfb1_rows <- fib[startsWith(gene_id, "ENSG00000105329.")]
cat(sprintf("\nTGFB1 rows in fibroblast: %d\n", nrow(tgfb1_rows)))
if (nrow(tgfb1_rows) > 0) {
  cat(sprintf("  min p-value: %.2e\n", min(tgfb1_rows$pval_nominal)))
  cat(sprintf("  Sample row:\n"))
  print(tgfb1_rows[1])
}

# Whole_Blood file
wb <- fread("C:/Projectbulid/Myopia/CP6_assembly/phase_A2/gtex_v8_signif/Whole_Blood.v8.signif_variant_gene_pairs.txt.gz")
cat(sprintf("\nTotal rows in whole_blood signif file: %d\n", nrow(wb)))
tgfb1_wb <- wb[startsWith(gene_id, "ENSG00000105329.")]
cat(sprintf("TGFB1 rows in whole_blood: %d\n", nrow(tgfb1_wb)))
if (nrow(tgfb1_wb) > 0) {
  cat(sprintf("  min p-value: %.2e\n", min(tgfb1_wb$pval_nominal)))
}

# LATS2 in fibroblast - we declared not_eGene; verify
lats2 <- fib[startsWith(gene_id, "ENSG00000150457.")]
cat(sprintf("\nLATS2 rows in fibroblast: %d\n", nrow(lats2)))
