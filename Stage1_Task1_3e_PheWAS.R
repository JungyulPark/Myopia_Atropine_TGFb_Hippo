# ===== Stage 1, Task 1.3e: 5 SNP pleiotropy + same-gene-region pleiotropy =====
# Goal: 
#   1. clean output of 5 SNP direct hits
#   2. expand to same-gene-region SNPs (since LD proxy needs external API)
#   3. classify eye trait vs non-eye trait
#   4. produce reviewer-ready Suppl_TableS_phewas.csv

library(data.table)

ROOT <- "C:/Projectbulid/Myopia"
GWAS <- file.path(ROOT, "raw_data", "GWAS_Catalog")
PATHY_QC <- file.path(ROOT, "pathy", "Stage1_QC")

cat("===== Loading full catalog =====\n")
full <- fread(file.path(GWAS, "gwas_catalog_full.tsv"),
              sep = "\t", quote = "", fill = TRUE,
              encoding = "UTF-8")
cat(sprintf("Loaded %d rows\n", nrow(full)))

anchors <- data.table(
  gene = c("RDH5", "CD55", "CTNNB1", "FBN1", "TGFB1"),
  rsid = c("rs56108400", "rs891376", "rs1722846", "rs924816", "rs1963413"),
  tier = c("A", "A", "B", "B", "B")
)

# Eye trait keyword (broad)
eye_pattern <- paste(
  "myopia|refract|spheric|spheric equivalent|axial length|astigmat",
  "hyperop|emmetrop|visual|eye|retina|macula|ocular|fundus|optic",
  "amblyop|strabism|cataract|glaucoma|IOP",
  sep = "|"
)

# 1. Direct SNP hits (clean)
cat("\n===== Direct SNP hits (exact rsID match) =====\n")
direct_all <- list()
for (i in seq_len(nrow(anchors))) {
  g <- anchors$gene[i]
  rs <- anchors$rsid[i]
  # Match exact rsID, not substring (avoid rs1722846 matching rs17228469)
  hits <- full[grepl(paste0("\\b", rs, "\\b"), SNPS)]
  if (nrow(hits) > 0) {
    out <- hits[, .(
      gene = g, rsid_query = rs,
      match_type = "direct",
      hit_snp = SNPS,
      trait = `DISEASE/TRAIT`,
      pvalue = `P-VALUE`,
      pmid = PUBMEDID,
      mapped_gene = MAPPED_GENE,
      is_eye_trait = grepl(eye_pattern, `DISEASE/TRAIT`, ignore.case = TRUE)
    )]
    direct_all[[i]] <- out
    cat(sprintf("%s (%s): %d exact hits\n", g, rs, nrow(out)))
  } else {
    direct_all[[i]] <- data.table(
      gene = g, rsid_query = rs, match_type = "direct",
      hit_snp = NA_character_, trait = NA_character_,
      pvalue = NA_character_, pmid = NA_integer_,
      mapped_gene = NA_character_, is_eye_trait = NA
    )
    cat(sprintf("%s (%s): 0 exact hits\n", g, rs))
  }
}
direct_dt <- rbindlist(direct_all, fill = TRUE)

# 2. Same-gene-region SNPs (broader pleiotropy audit)
cat("\n===== Same-gene-region SNPs =====\n")
gene_all <- list()
for (i in seq_len(nrow(anchors))) {
  g <- anchors$gene[i]
  # Search MAPPED_GENE for exact gene name (word boundary)
  hits <- full[grepl(paste0("\\b", g, "\\b"), MAPPED_GENE)]
  if (nrow(hits) > 0) {
    # P-value filter: drop P>1e-6 to focus on credible
    hits[, pval_num := as.numeric(`P-VALUE`)]
    hits <- hits[!is.na(pval_num) & pval_num < 1e-6]
    
    # Aggregate to unique trait
    out <- hits[, .(
      n_snps = .N,
      min_pvalue = min(`P-VALUE`, na.rm = TRUE),
      example_snps = paste(unique(SNPS)[1:min(3, length(unique(SNPS)))],
                            collapse = "; ")
    ), by = .(gene = g, trait = `DISEASE/TRAIT`)]
    out[, is_eye_trait := grepl(eye_pattern, trait, ignore.case = TRUE)]
    out[, match_type := "same_gene_region"]
    gene_all[[i]] <- out
    cat(sprintf("%s region: %d unique traits at P<1e-6 (%d eye)\n",
                g, nrow(out), sum(out$is_eye_trait)))
  } else {
    cat(sprintf("%s region: 0 hits\n", g))
  }
}
gene_dt <- rbindlist(gene_all, fill = TRUE)

# 3. Show preview
cat("\n===== Direct hits preview =====\n")
print(direct_dt[!is.na(trait)])

cat("\n===== Same-gene-region eye traits =====\n")
if (nrow(gene_dt) > 0) {
  print(gene_dt[is_eye_trait == TRUE, .(gene, trait, n_snps, min_pvalue)])
}

cat("\n===== Same-gene-region top NON-eye traits =====\n")
if (nrow(gene_dt) > 0) {
  noneye <- gene_dt[is_eye_trait == FALSE]
  setorder(noneye, gene, min_pvalue)
  # Show top 5 per gene
  noneye_top <- noneye[, head(.SD, 5), by = gene]
  print(noneye_top[, .(gene, trait, n_snps, min_pvalue)])
}

# 4. Save
out_path_direct <- file.path(PATHY_QC, "Suppl_TableS_phewas_direct.csv")
out_path_gene <- file.path(PATHY_QC, "Suppl_TableS_phewas_gene_region.csv")
fwrite(direct_dt, out_path_direct)
fwrite(gene_dt, out_path_gene)
cat(sprintf("\nWrote: %s (%d rows)\n", out_path_direct, nrow(direct_dt)))
cat(sprintf("Wrote: %s (%d rows)\n", out_path_gene, nrow(gene_dt)))

# 5. Summary per anchor
cat("\n===== Summary per anchor =====\n")
summary_per_anchor <- list()
for (i in seq_len(nrow(anchors))) {
  g <- anchors$gene[i]
  rs <- anchors$rsid[i]
  d_hits <- direct_dt[gene == g & !is.na(trait)]
  g_hits <- gene_dt[gene == g]
  
  n_direct <- nrow(d_hits)
  n_direct_eye <- sum(d_hits$is_eye_trait, na.rm = TRUE)
  n_gene_total <- if (nrow(g_hits) > 0) sum(g_hits$n_snps, na.rm = TRUE) else 0L
  n_gene_eye <- if (nrow(g_hits) > 0) sum(g_hits[is_eye_trait == TRUE]$n_snps, na.rm = TRUE) else 0L
  n_gene_traits_unique <- if (nrow(g_hits) > 0) nrow(g_hits) else 0L
  n_gene_eye_traits <- if (nrow(g_hits) > 0) sum(g_hits$is_eye_trait, na.rm = TRUE) else 0L
  
  summary_per_anchor[[i]] <- data.table(
    gene = g, rsid = rs, tier = anchors$tier[i],
    direct_hits = n_direct, direct_eye = n_direct_eye,
    region_unique_traits = n_gene_traits_unique,
    region_eye_traits = n_gene_eye_traits,
    pleiotropy_flag = ifelse(n_direct - n_direct_eye > 0 |
                              (n_gene_traits_unique - n_gene_eye_traits) > 5,
                              "YES", "NO/Low")
  )
}
summary_dt <- rbindlist(summary_per_anchor)
print(summary_dt)

fwrite(summary_dt, file.path(PATHY_QC, "Suppl_TableS_phewas_summary.csv"))

cat("\n===== Done =====\n")
