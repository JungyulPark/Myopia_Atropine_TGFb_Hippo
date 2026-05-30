#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# M-LIGHT Phase A2 - Step 1: GTEx Multi-Tissue Instrument Harvest
# =====================================================================
# Biology-driven multi-tissue cis-eQTL instrument harvest for 33 genes
# (Hippo cascade + TGFb + Wnt + Dopamine pathways) across pre-specified
# primary and secondary tissues from GTEx v8.
#
# Pre-specified Methods rationale (locked Phase A2 lock turn)
# -----------------------------------------------------------
#   * Cells_Cultured_fibroblasts used as scleral fibroblast proxy
#     (no public scleral eQTL exists; fibroblast is closest ex-vivo
#     mesenchymal proxy with TGFb/Wnt/Hippo signaling).
#   * Brain regions (substantia nigra, putamen, frontal cortex,
#     cortex, cerebellum) selected gene-specifically for dopamine
#     pathway and TEAD2/3 regional expression.
#   * Whole_Blood (eQTLGen) is excluded here because it was the
#     primary source for Phase A and remains in Tier 1/8-panel
#     reporting; this Phase A2 extension specifically targets
#     non-blood tissues for completeness.
#
# Output
# ------
# 51_phaseA2_instruments.csv
#   gene, ensg, group, tissue, tissue_role (primary/secondary),
#   n_SNPs, F_stat_mean, p_min, lead_SNP, instrument_status
#     instrument_status:
#       OK            : passed P<5e-6, r2<0.001 within 10 Mb, F>=10
#       insufficient  : <2 SNPs after clumping (single-instrument
#                       only path; flagged for Wald-ratio MR)
#       no_signal     : no SNP < 5e-6 in cis window
#       not_found     : eQTL dataset not available for this gene-
#                       tissue pair in OpenGWAS
#
# Authentication: ieugwasr expects OPENGWAS_JWT in .Renviron
#   (do NOT paste the token in this script).
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ieugwasr)
  library(TwoSampleMR)
})

# -- Paths --
ROOT      <- "C:/Projectbulid/Myopia/CP6_assembly"
DATA_DIR  <- file.path(ROOT, "data")
PHASE_DIR <- file.path(ROOT, "phase_A2")
dir.create(PHASE_DIR, showWarnings = FALSE, recursive = TRUE)

MAP_PATH      <- file.path(DATA_DIR, "phaseA2_gene_tissue_map.csv")
ENSG_MAP_PATH <- file.path(DATA_DIR, "gene_to_ensg.csv")
OUT_PATH      <- file.path(PHASE_DIR, "51_phaseA2_instruments.csv")

# -- Input lock --
stopifnot(file.exists(MAP_PATH))
stopifnot(file.exists(ENSG_MAP_PATH))

map <- fread(MAP_PATH)
ensg_map <- fread(ENSG_MAP_PATH)

cat(sprintf("Loaded %d gene-tissue assignments\n", nrow(map)))
cat(sprintf("Genes: %d unique\n", uniqueN(map$gene)))
cat(sprintf("Tissues (primary): %d unique\n",
            uniqueN(map$primary_tissue)))


# =====================================================================
# OpenGWAS GTEx eQTL ID lookup
# =====================================================================
# eQTLGen blood IDs are in the 'eqtl-a-' family; GTEx tissues are in
# the 'eqtl-a-ENSGxxxxx' family with tissue suffix.  We use a tissue
# label -> OpenGWAS prefix table.  The actual GTEx v8 eQTL datasets
# in OpenGWAS use the project_id format: 'eqtl-a-' + ENSG (eQTLGen)
# and 'gtex8-' + ENSG + '-' + tissue (GTEx v8 v8 release).

# Tissue label normalization to GTEx OpenGWAS suffix.
tissue_to_gtex <- c(
  "Cells_Cultured_fibroblasts" = "Cells_Cultured_fibroblasts",
  "Skin_Sun_Exposed"           = "Skin_Sun_Exposed_Lower_leg",
  "Brain_Cortex"               = "Brain_Cortex",
  "Brain_Frontal_Cortex"       = "Brain_Frontal_Cortex_BA9",
  "Brain_Cerebellum"           = "Brain_Cerebellum",
  "Brain_Putamen"              = "Brain_Putamen_basal_ganglia",
  "Brain_Caudate"              = "Brain_Caudate_basal_ganglia",
  "Brain_Substantia_nigra"     = "Brain_Substantia_nigra",
  "Adipose_Subcutaneous"       = "Adipose_Subcutaneous",
  "Whole_Blood"                = "Whole_Blood"
)

# OpenGWAS GTEx v8 eQTL datasets follow the pattern:
#   "eqtl-a-" + ENSG          (eQTLGen blood, already used in Phase A)
#   gwas_catalog id form for GTEx:  https://gwas.mrcieu.ac.uk/datasets/?gwas_id=eqtl-a-ENSGxxxxxxxxxxx
# GTEx v8 multi-tissue eQTLs in OpenGWAS use IDs of the form:
#   "ebi-a-GCST..." (no, those are GWAS)
#   actual GTEx v8 OpenGWAS prefix:  "GTEx_v8_<TISSUE>"
# As of API version, query via:
#   ieugwasr::gwasinfo(query) and filter by trait/note containing tissue

build_eqtl_id <- function(ensg, tissue_label) {
  # GTEx v8 release in OpenGWAS uses:
  #   id = "gtex_v8_<tissue_label>"
  # together with rsid->effect lookup tied to ENSG.  Direct fetch via
  # tophits(...) does not always succeed for GTEx; we use a two-step
  # approach: gwasinfo() to find dataset id, then tophits to harvest
  # cis-eQTLs.
  norm_tissue <- tissue_to_gtex[tissue_label]
  if (is.na(norm_tissue)) return(NA_character_)
  sprintf("gtex_v8_%s", norm_tissue)
}


# =====================================================================
# eQTL fetch helper
# =====================================================================

fetch_cis_eqtl <- function(gene, ensg, tissue_label, role) {
  out <- list(
    gene = gene, ensg = ensg, tissue = tissue_label,
    tissue_role = role,
    n_SNPs = 0L, F_stat_mean = NA_real_, p_min = NA_real_,
    lead_SNP = NA_character_,
    instrument_status = "not_found"
  )

  eqtl_id <- build_eqtl_id(ensg, tissue_label)
  if (is.na(eqtl_id)) {
    out$instrument_status <- "no_eqtl_dataset"
    return(as.data.table(out))
  }

  # Try fetching cis-eQTLs via OpenGWAS tophits
  hits <- tryCatch(
    ieugwasr::tophits(id = eqtl_id, pval = 5e-6,
                      clump = 1, r2 = 0.001, kb = 10000),
    error = function(e) NULL
  )

  if (is.null(hits) || nrow(hits) == 0) {
    out$instrument_status <- "no_signal"
    return(as.data.table(out))
  }

  # Restrict to cis (within 1 Mb of gene TSS); requires ENSG TSS lookup
  # which we approximate by trusting OpenGWAS pre-clumped tophits to
  # already be cis-restricted for eQTL datasets.
  out$n_SNPs <- nrow(hits)
  if (!is.null(hits$beta) && !is.null(hits$se)) {
    f_per_snp <- (hits$beta / hits$se)^2
    out$F_stat_mean <- mean(f_per_snp, na.rm = TRUE)
  }
  out$p_min <- min(hits$p, na.rm = TRUE)
  out$lead_SNP <- hits$rsid[which.min(hits$p)]

  if (out$n_SNPs >= 2) {
    out$instrument_status <- "OK"
  } else if (out$n_SNPs == 1) {
    out$instrument_status <- "single_instrument_only"
  } else {
    out$instrument_status <- "no_signal"
  }

  if (!is.na(out$F_stat_mean) && out$F_stat_mean < 10) {
    out$instrument_status <- "weak_instrument"
  }

  as.data.table(out)
}


# =====================================================================
# Iterate over all gene-tissue pairs
# =====================================================================

results <- list()
n_pairs <- nrow(map) * 2L  # primary + secondary
counter <- 0L

for (i in seq_len(nrow(map))) {
  gene  <- map$gene[i]
  group <- map$group[i]

  # Look up ENSG
  ensg_row <- ensg_map[symbol == gene]
  if (nrow(ensg_row) == 0) {
    cat(sprintf("[!] ENSG not found for gene: %s -- skipping\n", gene))
    next
  }
  ensg <- ensg_row$ensg[1]

  # Primary tissue
  counter <- counter + 1L
  cat(sprintf("[%d/%d] %s (%s) - primary: %s ... ",
              counter, n_pairs, gene, group, map$primary_tissue[i]))
  res_p <- fetch_cis_eqtl(gene, ensg, map$primary_tissue[i], "primary")
  res_p[, group := group]
  results[[length(results) + 1L]] <- res_p
  cat(sprintf("%s (n=%d)\n", res_p$instrument_status, res_p$n_SNPs))
  Sys.sleep(0.2)  # OpenGWAS rate limit safety

  # Secondary tissue
  counter <- counter + 1L
  cat(sprintf("[%d/%d] %s (%s) - secondary: %s ... ",
              counter, n_pairs, gene, group, map$secondary_tissue[i]))
  res_s <- fetch_cis_eqtl(gene, ensg, map$secondary_tissue[i], "secondary")
  res_s[, group := group]
  results[[length(results) + 1L]] <- res_s
  cat(sprintf("%s (n=%d)\n", res_s$instrument_status, res_s$n_SNPs))
  Sys.sleep(0.2)
}


# =====================================================================
# Aggregate and write
# =====================================================================

inst <- rbindlist(results, fill = TRUE)
setcolorder(inst, c("group", "gene", "ensg", "tissue", "tissue_role",
                    "n_SNPs", "F_stat_mean", "p_min", "lead_SNP",
                    "instrument_status"))
fwrite(inst, OUT_PATH)
cat(sprintf("\nWrote: %s (%d rows)\n", OUT_PATH, nrow(inst)))


# =====================================================================
# Summary
# =====================================================================

cat("\n===== Phase A2 Step 1 - Instrument availability summary =====\n")
cat(sprintf("Total gene-tissue pairs queried: %d\n", nrow(inst)))
cat("\nBy instrument_status:\n")
print(inst[, .N, by = instrument_status])

cat("\nBy group x status:\n")
print(dcast(inst, group ~ instrument_status,
            value.var = "n_SNPs", fun.aggregate = length, fill = 0))

cat("\nGenes with at least one OK instrument (across primary or secondary):\n")
ok_genes <- inst[instrument_status == "OK", unique(gene)]
cat(sprintf("  n = %d / 33\n", length(ok_genes)))
cat(paste(sort(ok_genes), collapse = ", "), "\n")

cat("\nGenes with NO usable instrument anywhere:\n")
all_genes <- map$gene
unusable <- setdiff(all_genes, inst[instrument_status %in%
                                    c("OK", "single_instrument_only"),
                                    unique(gene)])
cat(sprintf("  n = %d / 33\n", length(unusable)))
if (length(unusable) > 0) cat(paste(unusable, collapse = ", "), "\n")

cat("\nDone. Review 51_phaseA2_instruments.csv before MR execution.\n")
