# ===== Stage 1, Task 1.3e v2: PheWAS fix =====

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

eye_pattern <- paste(
  "myopia|refract|spheric|spheric equivalent|axial length|astigmat",
  "hyperop|emmetrop|visual|eye|retina|macula|ocular|fundus|optic",
  "amblyop|strabism|cataract|glaucoma|IOP",
  sep = "|"
)

# Rename for stable reference
setnames(full, c("DISEASE/TRAIT", "P-VALUE"), c("TRAIT", "PVAL"))

# 1. Direct SNP hits
cat("\n===== Direct SNP hits =====\n")
direct_all <- list()
for (i in seq_len(nrow(anchors))) {
  g <- anchors$gene[i]
  rs <- anchors$rsid[i]
  hits <- full[grepl(paste0("\\b", rs, "\\b"), SNPS)]
  if (nrow(hits) > 0) {
    out <- data.table(
      gene = g, rsid_query = rs, match_type = "direct",
      hit_snp = hits$SNPS,
      trait = hits$TRAIT,
      pvalue = hits$PVAL,
      pmid = hits$PUBMEDID,
      mapped_gene = hits$MAPPED_GENE,
      is_eye_trait = grepl(eye_pattern, hits$TRAIT, ignore.case = TRUE)
    )
    direct_all[[i]] <- out
    cat(sprintf("%s (%s): %d hits\n", g, rs, nrow(out)))
  } else {
    direct_all[[i]] <- data.table(
      gene = g, rsid_query = rs, match_type = "direct",
      hit_snp = NA_character_, trait = NA_character_,
      pvalue = NA_character_, pmid = NA_integer_,
      mapped_gene = NA_character_, is_eye_trait = NA
    )
    cat(sprintf("%s (%s): 0 hits\n", g, rs))
  }
}
direct_dt <- rbindlist(direct_all, fill = TRUE)

# 2. Same-gene-region SNPs (FIX: by single trait column)
cat("\n===== Same-gene-region SNPs =====\n")
gene_all <- list()
for (i in seq_len(nrow(anchors))) {
  g <- anchors$gene[i]
  
  hits <- full[grepl(paste0("\\b", g, "\\b"), MAPPED_GENE)]
  if (nrow(hits) > 0) {
    hits[, pval_num := as.numeric(PVAL)]
    hits <- hits[!is.na(pval_num) & pval_num < 1e-6]
    
    if (nrow(hits) > 0) {
      # FIX: by = TRAIT only, then add gene column outside
      out <- hits[, .(
        n_snps = .N,
        min_pvalue = min(PVAL, na.rm = TRUE),
        example_snps = paste(unique(SNPS)[1:min(3, length(unique(SNPS)))],
                              collapse = "; ")
      ), by = TRAIT]
      out[, gene := g]
      out[, is_eye_trait := grepl(eye_pattern, TRAIT, ignore.case = TRUE)]
      out[, match_type := "same_gene_region"]
      # Reorder columns
      setcolorder(out, c("gene", "TRAIT", "n_snps", "min_pvalue",
                          "example_snps", "is_eye_trait", "match_type"))
      setnames(out, "TRAIT", "trait")
      gene_all[[i]] <- out
      cat(sprintf("%s region: %d unique traits at P<1e-6 (%d eye)\n",
                  g, nrow(out), sum(out$is_eye_trait)))
    } else {
      cat(sprintf("%s region: 0 hits at P<1e-6\n", g))
    }
  } else {
    cat(sprintf("%s region: 0 hits\n", g))
  }
}
gene_dt <- rbindlist(gene_all, fill = TRUE)

# 3. Preview
cat("\n===== Direct hits =====\n")
print(direct_dt[!is.na(trait), .(gene, hit_snp, trait, pvalue, is_eye_trait)])

cat("\n===== Same-gene-region EYE traits =====\n")
if (nrow(gene_dt) > 0) {
  eye_gene <- gene_dt[is_eye_trait == TRUE]
  if (nrow(eye_gene) > 0) {
    print(eye_gene[, .(gene, trait, n_snps, min_pvalue)])
  } else {
    cat("(none)\n")
  }
}

cat("\n===== Same-gene-region top NON-eye traits (per gene, top 8) =====\n")
if (nrow(gene_dt) > 0) {
  noneye <- gene_dt[is_eye_trait == FALSE]
  # Convert min_pvalue to numeric for sorting
  noneye[, min_pvalue_num := as.numeric(min_pvalue)]
  setorder(noneye, gene, min_pvalue_num)
  noneye_top <- noneye[, head(.SD, 8), by = gene]
  print(noneye_top[, .(gene, trait, n_snps, min_pvalue)])
}

# 4. Save
fwrite(direct_dt, file.path(PATHY_QC, "Suppl_TableS_phewas_direct.csv"))
fwrite(gene_dt, file.path(PATHY_QC, "Suppl_TableS_phewas_gene_region.csv"))

# 5. Summary per anchor
cat("\n===== Summary per anchor =====\n")
summary_per_anchor <- list()
for (i in seq_len(nrow(anchors))) {
  g <- anchors$gene[i]
  rs <- anchors$rsid[i]
  d_hits <- direct_dt[gene == g & !is.na(trait)]
  g_hits <- if (nrow(gene_dt) > 0) gene_dt[gene == g] else data.table()
  
  n_direct <- nrow(d_hits)
  n_direct_eye <- sum(d_hits$is_eye_trait, na.rm = TRUE)
  n_gene_traits <- if (nrow(g_hits) > 0) nrow(g_hits) else 0L
  n_gene_eye_traits <- if (nrow(g_hits) > 0) sum(g_hits$is_eye_trait, na.rm = TRUE) else 0L
  
  pleiotropy_flag <- if ((n_direct - n_direct_eye) > 0 ||
                         (n_gene_traits - n_gene_eye_traits) > 5) {
    "YES"
  } else if (n_direct + n_gene_traits == 0) {
    "NO_DATA"
  } else {
    "LOW"
  }
  
  summary_per_anchor[[i]] <- data.table(
    gene = g, rsid = rs, tier = anchors$tier[i],
    direct_hits = n_direct, direct_eye = n_direct_eye,
    region_traits = n_gene_traits, region_eye_traits = n_gene_eye_traits,
    region_noneye_traits = n_gene_traits - n_gene_eye_traits,
    pleiotropy_flag = pleiotropy_flag
  )
}
summary_dt <- rbindlist(summary_per_anchor)
print(summary_dt)
fwrite(summary_dt, file.path(PATHY_QC, "Suppl_TableS_phewas_summary.csv"))

cat("\n===== Done =====\n")
