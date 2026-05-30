# ===== Stage 1, Task 1.3d: GWAS Catalog full structure + 5 SNP grep =====
# Goal: load 652MB GWAS Catalog safely, find 5 anchor SNPs

library(data.table)

ROOT <- "C:/Projectbulid/Myopia"
GWAS <- file.path(ROOT, "raw_data", "GWAS_Catalog")
PATHY_QC <- file.path(ROOT, "pathy", "Stage1_QC")
dir.create(PATHY_QC, showWarnings = FALSE, recursive = TRUE)

cat("===== Step 1: load full catalog (652 MB) =====\n")
t0 <- Sys.time()
full <- fread(file.path(GWAS, "gwas_catalog_full.tsv"),
              sep = "\t", quote = "", fill = TRUE,
              encoding = "UTF-8")
dt <- as.numeric(Sys.time() - t0, units = "secs")
cat(sprintf("Loaded %d rows x %d cols in %.1f sec\n",
            nrow(full), ncol(full), dt))

cat("\nFirst 5 column names:\n")
print(head(names(full), 5))
cat("\nAll column names:\n")
print(names(full))

# 2. Identify key columns
# Standard GWAS Catalog v1.0.2 columns: SNPS, DISEASE/TRAIT, P-VALUE, ...
cat("\n===== Step 2: identify key columns =====\n")
snp_col <- intersect(c("SNPS", "STRONGEST SNP-RISK ALLELE",
                        "SNP_ID_CURRENT"), names(full))[1]
trait_col <- intersect(c("DISEASE/TRAIT", "MAPPED_TRAIT"),
                       names(full))[1]
p_col <- intersect(c("P-VALUE", "PVALUE"), names(full))[1]
pmid_col <- intersect(c("PUBMEDID", "PUBMED_ID"), names(full))[1]
study_col <- intersect(c("STUDY", "FIRST AUTHOR"), names(full))[1]

cat(sprintf("SNP column   : %s\n", snp_col))
cat(sprintf("Trait column : %s\n", trait_col))
cat(sprintf("P column     : %s\n", p_col))
cat(sprintf("PMID column  : %s\n", pmid_col))
cat(sprintf("Study column : %s\n", study_col))

# 3. Search 5 anchor SNPs
cat("\n===== Step 3: 5 anchor SNP hits =====\n")
anchors <- data.table(
  gene = c("RDH5", "CD55", "CTNNB1", "FBN1", "TGFB1"),
  rsid = c("rs56108400", "rs891376", "rs1722846", "rs924816", "rs1963413"),
  tier = c("A", "A", "B", "B", "B")
)

for (i in seq_len(nrow(anchors))) {
  g  <- anchors$gene[i]
  rs <- anchors$rsid[i]
  hits <- full[grepl(rs, get(snp_col), fixed = TRUE)]
  cat(sprintf("\n--- %s (%s, Tier %s) : %d hits ---\n",
              g, rs, anchors$tier[i], nrow(hits)))
  if (nrow(hits) > 0 && nrow(hits) <= 15) {
    print(hits[, .SD, .SDcols = c(snp_col, trait_col, p_col)])
  } else if (nrow(hits) > 15) {
    cat(sprintf("First 15 of %d:\n", nrow(hits)))
    print(hits[1:15, .SD, .SDcols = c(snp_col, trait_col, p_col)])
    cat(sprintf("\nUnique traits (%d total):\n",
                length(unique(hits[[trait_col]]))))
    print(sort(unique(hits[[trait_col]])))
  }
}

cat("\n===== Done =====\n")
