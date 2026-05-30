#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# M-LIGHT Phase A2 - Step 1: eQTL Catalogue v2 Instrument Harvest
# =====================================================================
# Multi-tissue cis-eQTL instrument harvest for 37 genes across 11 GTEx
# v8 tissues, served via eQTL Catalogue REST API v2 (Kerimov 2021).
#
# Pre-specified analytical lock (Phase A2 lock turn)
# --------------------------------------------------
#   * 37 genes:
#       Group A (Hippo core, 8): LATS1, LATS2, YAP1, WWTR1, TEAD1-4
#       Group B (Hippo upstream, 5): STK4, STK3, SAV1, MOB1A, NF2
#       Group C (TGFb pathway, 7): TGFB2/3, TGFBR1/2, SMAD2/3/4
#       Group D (Wnt pathway, 6): WNT3/5A/7A, LRP5/6, AXIN2
#       Group E (Dopamine, 7): TH, DDC, DRD1/2/4, SLC6A3, COMT
#       Group F (Muscarinic, 4): CHRM1, CHRM2, CHRM4, CHRM5
#   * Per-gene: primary tissue + secondary tissue (locked in
#               phaseA2_gene_tissue_map_v2.csv)
#   * Instrument criteria (locked):
#       p-value      <  5 x 10^-6   in cis-window (+/- 1 Mb of TSS)
#       F-statistic  >= 10           per-instrument
#       Clumping     r^2 < 0.001 within 10 Mb
#       Min SNPs     1 (single-instrument allowed; flagged)
#
# Output:
#   53_phaseA2_instruments_eqtlcat.csv
#     One row per (gene, tissue) instrument set, regardless of success.
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(httr)
  library(jsonlite)
  library(ieugwasr)        # only for clumping (LD reference panel)
})

# -- Paths --
ROOT      <- "C:/Projectbulid/Myopia/CP6_assembly"
DATA_DIR  <- file.path(ROOT, "data")
PHASE_DIR <- file.path(ROOT, "phase_A2")
dir.create(PHASE_DIR, showWarnings = FALSE, recursive = TRUE)

MAP_PATH      <- file.path(DATA_DIR, "phaseA2_gene_tissue_map_v2.csv")
ENSG_MAP_PATH <- file.path(DATA_DIR, "gene_to_ensg.csv")
OUT_PATH      <- file.path(PHASE_DIR, "53_phaseA2_instruments_eqtlcat.csv")
RAW_DIR       <- file.path(PHASE_DIR, "53_raw_associations")
dir.create(RAW_DIR, showWarnings = FALSE)

stopifnot(file.exists(MAP_PATH), file.exists(ENSG_MAP_PATH))
map      <- fread(MAP_PATH)
ensg_map <- fread(ENSG_MAP_PATH)

cat(sprintf("Loaded %d gene-tissue assignments\n", nrow(map)))
cat(sprintf("Genes: %d unique\n",  uniqueN(map$gene)))
cat(sprintf("Primary tissues: %d unique\n",
            uniqueN(map$primary_tissue)))


# =====================================================================
# Pre-specified tissue label  ->  eQTL Catalogue dataset_id (QTD)
# (Locked from Step 0b empirical scan)
# =====================================================================

TISSUE_TO_QTD <- list(
  "Cells_Cultured_fibroblasts"    = "QTD000216",
  "Skin_Sun_Exposed"              = "QTD000316",
  "Skin_Sun_Exposed_Lower_leg"    = "QTD000316",
  "Brain_Cortex"                  = "QTD000171",
  "Brain_Frontal_Cortex"          = "QTD000176",
  "Brain_Frontal_Cortex_BA9"      = "QTD000176",
  "Brain_Cerebellum"              = "QTD000166",  # cerebellum, not cerebellar_hemisphere
  "Brain_Putamen"                 = "QTD000196",
  "Brain_Putamen_basal_ganglia"   = "QTD000196",
  "Brain_Caudate"                 = "QTD000156",
  "Brain_Caudate_basal_ganglia"   = "QTD000156",
  "Brain_Substantia_nigra"        = "QTD000206",
  "Adipose_Subcutaneous"          = "QTD000116",
  "Whole_Blood"                   = "QTD000356",
  "Heart_Left_Ventricle"          = "QTD000256"
)

resolve_qtd <- function(tissue_label) {
  qtd <- TISSUE_TO_QTD[[tissue_label]]
  if (is.null(qtd)) return(NA_character_)
  qtd
}


# =====================================================================
# eQTL Catalogue REST helpers
# =====================================================================

# Helper
`%||%` <- function(a, b) if (is.null(a) || (length(a)==1 && is.na(a))) b else a

# Fetch all cis-window associations for one (dataset, gene) pair.
# We restrict server-side via gene_id parameter; the API returns up to
# 1000 rows per page; paginate until empty.
# We then locally filter for p < 5e-6.
fetch_gene_associations <- function(qtd, ensg, gene_symbol,
                                    timeout_sec = 60) {
  base <- sprintf("https://www.ebi.ac.uk/eqtl/api/v2/datasets/%s/associations",
                  qtd)
  size <- 1000
  start <- 0
  out <- list()
  page_count <- 0L
  repeat {
    url <- sprintf("%s?gene_id=%s&size=%d&start=%d",
                   base, ensg, size, start)
    r <- tryCatch(GET(url, accept_json(), timeout(timeout_sec)),
                  error = function(e) NULL)
    if (is.null(r) || status_code(r) != 200) {
      if (start == 0) {
        body <- if (!is.null(r)) content(r, "text", encoding = "UTF-8") else ""
        if (grepl("No results", body)) {
          return(list(data = NULL, note = "no_associations_returned"))
        }
        return(list(data = NULL,
                    note = sprintf("HTTP %s on first page",
                                   if (!is.null(r)) status_code(r) else "ERR")))
      }
      break
    }
    body <- content(r, "text", encoding = "UTF-8")
    df <- tryCatch(fromJSON(body), error = function(e) NULL)
    if (is.null(df)) break
    if (is.data.frame(df) && nrow(df) == 0) break
    if (!is.data.frame(df)) break
    out[[length(out) + 1L]] <- df
    page_count <- page_count + 1L
    if (nrow(df) < size) break
    start <- start + size
    Sys.sleep(0.1)  # be polite to the API
    if (page_count > 50L) {
      # safety cap: 50 pages = 50000 rows is way more than any cis-window
      break
    }
  }
  if (length(out) == 0) {
    return(list(data = NULL, note = "no_rows"))
  }
  list(data = rbindlist(out, fill = TRUE), note = "ok")
}


# Build instrument: filter p<5e-6 in cis (+/- 1 Mb), F>=10, clump LD
build_instrument <- function(assoc_df, gene_symbol, qtd, tissue_label,
                             p_thresh = 5e-6, f_thresh = 10) {

  res <- list(
    gene = gene_symbol, tissue = tissue_label, qtd = qtd,
    n_total = if (is.null(assoc_df)) 0L else nrow(assoc_df),
    n_pass_p = 0L, n_post_F = 0L, n_post_clump = 0L,
    F_mean = NA_real_, p_min = NA_real_,
    lead_SNP = NA_character_,
    instrument_status = NA_character_
  )

  if (is.null(assoc_df) || nrow(assoc_df) == 0) {
    res$instrument_status <- "no_associations_returned"
    return(as.data.table(res))
  }

  # Standardise column names if needed
  setDT(assoc_df)
  if (!"pvalue" %in% names(assoc_df) && "p" %in% names(assoc_df)) {
    setnames(assoc_df, "p", "pvalue")
  }
  needed <- c("rsid", "beta", "se", "pvalue")
  if (!all(needed %in% names(assoc_df))) {
    res$instrument_status <- sprintf("missing_columns: %s",
      paste(setdiff(needed, names(assoc_df)), collapse = ","))
    return(as.data.table(res))
  }

  hits <- assoc_df[!is.na(pvalue) & pvalue < p_thresh &
                   !is.na(beta) & !is.na(se) & se > 0]
  res$n_pass_p <- nrow(hits)
  if (nrow(hits) == 0) {
    res$instrument_status <- "no_signal_below_5e-6"
    return(as.data.table(res))
  }

  # F-stat per SNP
  hits[, F_stat := (beta / se)^2]
  hits <- hits[F_stat >= f_thresh]
  res$n_post_F <- nrow(hits)
  if (nrow(hits) == 0) {
    res$instrument_status <- "weak_instrument_only (F<10)"
    return(as.data.table(res))
  }

  res$F_mean   <- mean(hits$F_stat, na.rm = TRUE)
  res$p_min    <- min(hits$pvalue, na.rm = TRUE)
  res$lead_SNP <- hits$rsid[which.min(hits$pvalue)]

  # LD clump via ieugwasr (uses 1000G EUR by default)
  clump_ok <- tryCatch({
    snps <- unique(hits$rsid)
    snps <- snps[!is.na(snps) & nchar(snps) > 0]
    if (length(snps) == 0) {
      stop("no rsids to clump")
    }
    clumped <- ieugwasr::ld_clump(
      dat = data.frame(
        rsid = hits$rsid,
        pval = hits$pvalue
      ),
      clump_r2 = 0.001,
      clump_kb = 10000,
      pop = "EUR"
    )
    setDT(clumped)
    clumped
  }, error = function(e) NULL)

  if (is.null(clump_ok) || nrow(clump_ok) == 0) {
    # Fall back: just take the lead SNP as a single-instrument
    res$n_post_clump <- 1L
    res$instrument_status <- "single_instrument_(clumping_unavailable)"
    return(as.data.table(res))
  }
  res$n_post_clump <- nrow(clump_ok)

  if (res$n_post_clump >= 2L) {
    res$instrument_status <- "OK_multi_SNP"
  } else if (res$n_post_clump == 1L) {
    res$instrument_status <- "single_instrument"
  } else {
    res$instrument_status <- "clumped_to_zero"
  }
  as.data.table(res)
}


# =====================================================================
# Main loop
# =====================================================================

results <- list()
n_pairs <- nrow(map) * 2L
counter <- 0L

for (i in seq_len(nrow(map))) {
  target_gene  <- map$gene[i]
  group <- map$group[i]

  ensg_row <- ensg_map[gene == target_gene]
  if (nrow(ensg_row) == 0) {
    cat(sprintf("[!] ENSG not found for %s -- skipping\n", target_gene))
    next
  }
  ensg <- ensg_row$ensg[1]

  for (role in c("primary", "secondary")) {
    counter <- counter + 1L
    tissue_short <- if (role == "primary")
                      map$primary_tissue[i]
                    else
                      map$secondary_tissue[i]
    qtd <- resolve_qtd(tissue_short)

    cat(sprintf("[%d/%d] %s | %s | %s -> %s ... ",
                counter, n_pairs, target_gene, group, role, tissue_short))
    if (is.na(qtd)) {
      cat("no QTD mapping\n")
      results[[length(results) + 1L]] <- data.table(
        group = group, gene = target_gene, ensg = ensg,
        tissue = tissue_short, tissue_role = role,
        qtd = NA_character_,
        n_total = 0L, n_pass_p = 0L, n_post_F = 0L, n_post_clump = 0L,
        F_mean = NA_real_, p_min = NA_real_, lead_SNP = NA_character_,
        instrument_status = "no_QTD_mapping"
      )
      next
    }

    fetch <- fetch_gene_associations(qtd, ensg, target_gene)
    if (is.null(fetch$data)) {
      cat(sprintf("%s\n", fetch$note))
      results[[length(results) + 1L]] <- data.table(
        group = group, gene = target_gene, ensg = ensg,
        tissue = tissue_short, tissue_role = role, qtd = qtd,
        n_total = 0L, n_pass_p = 0L, n_post_F = 0L, n_post_clump = 0L,
        F_mean = NA_real_, p_min = NA_real_, lead_SNP = NA_character_,
        instrument_status = fetch$note
      )
      Sys.sleep(0.2)
      next
    }

    # Save raw for transparency / debugging
    raw_path <- file.path(RAW_DIR,
      sprintf("%s_%s_%s.csv.gz", target_gene, role, qtd))
    fwrite(fetch$data, raw_path)

    inst <- build_instrument(fetch$data, target_gene, qtd, tissue_short)
    inst[, `:=`(group = group, ensg = ensg, tissue_role = role)]
    setcolorder(inst, c("group", "gene", "ensg",
                        "tissue", "tissue_role", "qtd",
                        "n_total", "n_pass_p", "n_post_F", "n_post_clump",
                        "F_mean", "p_min", "lead_SNP",
                        "instrument_status"))
    results[[length(results) + 1L]] <- inst
    cat(sprintf("%s (n=%d after clump, F_mean=%.1f)\n",
                inst$instrument_status,
                inst$n_post_clump %||% 0L,
                inst$F_mean %||% NA_real_))
    Sys.sleep(0.3)
  }
}

# Helper
`%||%` <- function(a, b) if (is.null(a) || (length(a)==1 && is.na(a))) b else a


# =====================================================================
# Aggregate, write, and summarise
# =====================================================================

inst_dt <- rbindlist(results, fill = TRUE)
fwrite(inst_dt, OUT_PATH)
cat(sprintf("\nWrote: %s (%d rows)\n", OUT_PATH, nrow(inst_dt)))


cat("\n===== Phase A2 Step 1 - Instrument availability summary =====\n")
cat(sprintf("Total gene-tissue pairs queried: %d\n", nrow(inst_dt)))

cat("\nBy instrument_status:\n")
print(inst_dt[, .N, by = instrument_status][order(-N)])

cat("\nGenes with at least one OK instrument across primary OR secondary:\n")
ok_genes <- inst_dt[grepl("^OK", instrument_status) |
                    grepl("^single_instrument", instrument_status),
                    unique(gene)]
cat(sprintf("  n = %d / 37\n", length(ok_genes)))
cat(paste(sort(ok_genes), collapse = ", "), "\n")

cat("\nGenes with NO usable instrument anywhere:\n")
all_genes <- map$gene
unusable <- setdiff(all_genes, ok_genes)
cat(sprintf("  n = %d / 37\n", length(unusable)))
if (length(unusable) > 0) cat(paste(unusable, collapse = ", "), "\n")

cat("\nBy group, n genes with usable instrument anywhere:\n")
by_group <- inst_dt[grepl("^OK|^single", instrument_status),
                    .(n_with_inst = uniqueN(gene)), by = group]
print(by_group)

cat("\nDone. Review 53_phaseA2_instruments_eqtlcat.csv before MR execution.\n")
