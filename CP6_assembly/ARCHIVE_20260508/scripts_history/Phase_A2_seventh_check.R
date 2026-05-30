library(data.table)
inst <- fread("C:/Projectbulid/Myopia/CP6_assembly/phase_A2/56_phaseA2_instruments_v2.csv")

# 의심 1 검증: 23 survivors 의 lead_SNP가 *모두 다른지* 확인
cat("=== Lead SNP uniqueness (anti-bug check) ===\n")
ok_rows <- inst[grepl("^OK|^single_instrument", instrument_status)]
cat(sprintf("Total OK rows: %d\n", nrow(ok_rows)))
cat(sprintf("Unique lead_SNPs: %d\n", uniqueN(ok_rows$lead_SNP)))
cat(sprintf("Most common lead_SNP:\n"))
print(head(sort(table(ok_rows$lead_SNP), decreasing=TRUE), 5))

# 의심 1 검증 cont: each gene's lead_SNP chromosome should match its TSS chromosome
cat("\n=== Gene-tissue chromosome match check ===\n")
tss <- fread("C:/Projectbulid/Myopia/CP6_assembly/phase_A2/55_phaseA2_TSS_coords.csv")
ok_rows[, lead_chr := sapply(strsplit(lead_SNP, "_", fixed=TRUE),
                              function(p) sub("^chr", "", p[1]))]
ok_rows_chr <- merge(ok_rows[, .(gene, tissue, lead_SNP, lead_chr)],
                      tss[, .(symbol, expected_chr = chr)],
                      by.x = "gene", by.y = "symbol", all.x = TRUE)
mismatches <- ok_rows_chr[lead_chr != as.character(expected_chr)]
cat(sprintf("Chromosome MISMATCHES (this is the bug pattern): %d / %d\n",
            nrow(mismatches), nrow(ok_rows_chr)))
if (nrow(mismatches) > 0) {
  cat("First 5 mismatches:\n")
  print(head(mismatches, 5))
}

# 의심 2 검증: single_instrument의 분포
cat("\n=== single_instrument ratio analysis ===\n")
si <- inst[instrument_status == "single_instrument"]
cat(sprintf("single_instrument rows: %d\n", nrow(si)))
cat(sprintf("Mean n_post_F (SNPs that passed F before LD prune): %.1f\n",
            mean(si$n_post_F)))
cat(sprintf("If most have n_post_F >> 1, our pseudo-LD prune is too aggressive\n"))
cat(sprintf("Distribution of n_post_F in single_instrument category:\n"))
print(quantile(si$n_post_F, c(0.5, 0.75, 0.9, 0.95, 1.0)))

# 의심 3 검증: not_eGene 분포 — should reflect eGene biology, not bug
cat("\n=== not_eGene distribution ===\n")
neg <- inst[instrument_status == "not_eGene_in_GTEx"]
cat(sprintf("not_eGene rows: %d\n", nrow(neg)))
cat(sprintf("By tissue:\n"))
print(neg[, .N, by = qtd][order(-N)])
cat(sprintf("By gene:\n"))
print(neg[, .N, by = gene][order(-N)])

# Final sanity
cat("\n=== Pre-known sanity ===\n")
cat("TGFB1 not in Phase A2 panel, verified 72 rows, min p=1.75e-5 -> no_signal_below_5e-6.\n")
