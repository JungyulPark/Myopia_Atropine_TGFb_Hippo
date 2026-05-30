#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# M-LIGHT Phase A2 - Step 1 v2: Position-based Instrument Harvest
# =====================================================================
# Re-architected after Step 1ab sanity check showed that the eQTL
# Catalogue v2 API rejects gene_id / molecular_trait_id filters on
# GTEx datasets (HTTP 400) and accepts only positional queries.
#
# Pipeline (per gene-tissue pair)
#   1. TSS lookup         : Ensembl REST lookup/symbol -> chromosome,
#                           start, end (GRCh38)
#   2. Position fetch     : eQTL Catalogue v2 datasets/{QTD}/associations
#                           ?chromosome=X&pos_start=...&pos_end=...
#                           (cis-window TSS +/- 500 kb)
#   3. Page-by-page local filter:
#                           keep rows with gene_id == target_ENSG
#                           and pvalue < 5e-6
#                           (drops other genes' associations and weak
#                           SNPs as we paginate, controlling memory)
#   4. F-stat filter      : F = (beta/se)^2 >= 10
#   5. LD clumping        : ieugwasr::ld_clump r2<0.001, 10 Mb, EUR
#
# Pre-specified parameters (locked in Phase A2 lock turn)
#   * cis-window radius   : 500 kb
#   * p-value threshold   : 5 x 10^-6
#   * F-stat threshold    : 10
#   * clumping            : r2 < 0.001 within 10 Mb (1000G EUR)
#   * pagination          : size=1000, max 100 pages safety cap
#
# Output
#   55_phaseA2_TSS_coords.csv         (cached chromosome+TSS per gene)
#   56_phaseA2_instruments_v2.csv     (1 row per (gene, tissue) pair)
#   56_raw_associations_v2/           (per-pair raw filtered SNPs)
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(httr)
  library(jsonlite)
  library(ieugwasr)
})

# -- Paths --
ROOT      <- "C:/Projectbulid/Myopia/CP6_assembly"
DATA_DIR  <- file.path(ROOT, "data")
PHASE_DIR <- file.path(ROOT, "phase_A2")
RAW_DIR   <- file.path(PHASE_DIR, "56_raw_associations_v2")
dir.create(PHASE_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(RAW_DIR,   showWarnings = FALSE, recursive = TRUE)

`%||%` <- function(a, b) if (is.null(a) || (length(a)==1 && is.na(a))) b else a

MAP_PATH      <- file.path(DATA_DIR, "phaseA2_gene_tissue_map_v2.csv")
ENSG_MAP_PATH <- file.path(DATA_DIR, "gene_to_ensg.csv")
TSS_PATH      <- file.path(PHASE_DIR, "55_phaseA2_TSS_coords.csv")
OUT_PATH      <- file.path(PHASE_DIR, "56_phaseA2_instruments_v2.csv")

stopifnot(file.exists(MAP_PATH), file.exists(ENSG_MAP_PATH))
map      <- fread(MAP_PATH)
ensg_map <- fread(ENSG_MAP_PATH)

cat(sprintf("Loaded %d gene-tissue assignments\n", nrow(map)))
cat(sprintf("Genes: %d unique\n", uniqueN(map$gene)))


# =====================================================================
# Tissue label -> QTD ID (locked from Step 0b)
# =====================================================================

TISSUE_TO_QTD <- list(
  "Cells_Cultured_fibroblasts"    = "QTD000216",
  "Skin_Sun_Exposed"              = "QTD000316",
  "Skin_Sun_Exposed_Lower_leg"    = "QTD000316",
  "Brain_Cortex"                  = "QTD000171",
  "Brain_Frontal_Cortex"          = "QTD000176",
  "Brain_Frontal_Cortex_BA9"      = "QTD000176",
  "Brain_Cerebellum"              = "QTD000166",
  "Brain_Putamen"                 = "QTD000196",
  "Brain_Putamen_basal_ganglia"   = "QTD000196",
  "Brain_Caudate"                 = "QTD000156",
  "Brain_Caudate_basal_ganglia"   = "QTD000156",
  "Brain_Substantia_nigra"        = "QTD000206",
  "Adipose_Subcutaneous"          = "QTD000116",
  "Whole_Blood"                   = "QTD000356",
  "Heart_Left_Ventricle"          = "QTD000256"
)

resolve_qtd <- function(tissue) {
  q <- TISSUE_TO_QTD[[tissue]]
  if (is.null(q)) NA_character_ else q
}


# =====================================================================
# 1. TSS coordinate lookup (cached)
# =====================================================================

# Ensembl REST lookup/symbol returns chromosome name, start, end.
# We use start as TSS proxy for forward-strand genes; end-as-TSS for
# reverse-strand genes is captured via 'strand' in response.

ensembl_lookup_coords <- function(symbol) {
  url <- sprintf(
    "https://rest.ensembl.org/lookup/symbol/homo_sapiens/%s?expand=0",
    symbol)
  r <- tryCatch(GET(url, accept_json(), timeout(30)),
                error = function(e) NULL)
  if (is.null(r) || status_code(r) != 200) {
    return(list(chr = NA, tss = NA_integer_,
                start = NA_integer_, end = NA_integer_,
                strand = NA_integer_))
  }
  body <- content(r, "text", encoding = "UTF-8")
  obj <- tryCatch(fromJSON(body), error = function(e) NULL)
  if (is.null(obj)) {
    return(list(chr = NA, tss = NA_integer_,
                start = NA_integer_, end = NA_integer_,
                strand = NA_integer_))
  }
  strand <- if (!is.null(obj$strand)) as.integer(obj$strand) else 1L
  tss <- if (strand == 1L) as.integer(obj$start)
         else                as.integer(obj$end)
  list(
    chr    = as.character(obj$seq_region_name),
    tss    = tss,
    start  = as.integer(obj$start),
    end    = as.integer(obj$end),
    strand = strand
  )
}

# Use cached file if exists, otherwise build
if (file.exists(TSS_PATH)) {
  tss_dt <- fread(TSS_PATH)
  cat(sprintf("Loaded cached TSS coords for %d genes from %s\n",
              nrow(tss_dt), TSS_PATH))
} else {
  cat("Building TSS coordinate cache from Ensembl REST...\n")
  tss_list <- list()
  for (g in unique(map$gene)) {
    cat(sprintf("  %s ... ", g))
    coords <- ensembl_lookup_coords(g)
    cat(sprintf("chr%s:%d (strand %d)\n",
                coords$chr %||% "NA",
                coords$tss %||% NA_integer_,
                coords$strand %||% NA_integer_))
    tss_list[[g]] <- data.table(
      symbol = g,
      chr    = coords$chr,
      tss    = coords$tss,
      start  = coords$start,
      end    = coords$end,
      strand = coords$strand
    )
    Sys.sleep(0.15)
  }
  tss_dt <- rbindlist(tss_list, fill = TRUE)
  fwrite(tss_dt, TSS_PATH)
  cat(sprintf("Wrote: %s\n", TSS_PATH))
}

`%||%` <- function(a, b) if (is.null(a) || (length(a)==1 && is.na(a))) b else a


# =====================================================================
# 2. Position-based fetch with page-by-page local filtering
# =====================================================================

CIS_RADIUS <- 500000L      # +/- 500 kb of TSS
P_THRESH   <- 5e-6
F_THRESH   <- 10
PAGE_SIZE  <- 1000L
MAX_PAGES  <- 100L

fetch_cis_window <- function(qtd, chr, pos_start, pos_end,
                             target_ensg, p_thresh = P_THRESH) {

  base <- sprintf("https://www.ebi.ac.uk/eqtl/api/v2/datasets/%s/associations",
                  qtd)
  start <- 0L
  page  <- 0L
  kept_rows <- list()
  total_rows <- 0L

  repeat {
    url <- sprintf("%s?chromosome=%s&pos_start=%d&pos_end=%d&size=%d&start=%d",
                   base, chr, pos_start, pos_end, PAGE_SIZE, start)
    r <- tryCatch(GET(url, accept_json(), timeout(60)),
                  error = function(e) NULL)
    if (is.null(r)) break
    if (status_code(r) != 200) {
      if (start == 0L) {
        return(list(filtered = NULL, total = 0L,
                    note = sprintf("HTTP %d on first page", status_code(r))))
      }
      break
    }
    body <- content(r, "text", encoding = "UTF-8")
    df <- tryCatch(fromJSON(body), error = function(e) NULL)
    if (is.null(df) || (is.data.frame(df) && nrow(df) == 0)) break
    if (!is.data.frame(df)) break

    setDT(df)
    total_rows <- total_rows + nrow(df)

    # Local filter: target gene only + p<5e-6
    if ("gene_id" %in% names(df)) {
      f <- df[gene_id == target_ensg & !is.na(pvalue) & pvalue < p_thresh]
    } else if ("molecular_trait_id" %in% names(df)) {
      f <- df[molecular_trait_id == target_ensg &
              !is.na(pvalue) & pvalue < p_thresh]
    } else {
      f <- df[0]
    }

    if (nrow(f) > 0) kept_rows[[length(kept_rows) + 1L]] <- f

    if (nrow(df) < PAGE_SIZE) break
    page <- page + 1L
    if (page >= MAX_PAGES) {
      cat(sprintf("[!] page cap (%d) hit for window %s:%d-%d\n",
                  MAX_PAGES, chr, pos_start, pos_end))
      break
    }
    start <- start + PAGE_SIZE
    Sys.sleep(0.1)
  }

  filtered <- if (length(kept_rows) > 0) rbindlist(kept_rows, fill = TRUE)
              else NULL
  list(filtered = filtered, total = total_rows, note = "ok")
}


# =====================================================================
# 3. Build instrument: F-stat + LD clump
# =====================================================================

build_instrument <- function(filt_df, gene, tissue, qtd) {

  res <- list(
    gene = gene, tissue = tissue, qtd = qtd,
    n_window_total = 0L, n_target_pass_p = 0L,
    n_post_F = 0L, n_post_clump = 0L,
    F_mean = NA_real_, p_min = NA_real_,
    lead_SNP = NA_character_, lead_beta = NA_real_, lead_se = NA_real_,
    instrument_status = NA_character_
  )

  if (is.null(filt_df) || nrow(filt_df) == 0) {
    res$instrument_status <- "no_signal_below_5e-6"
    return(as.data.table(res))
  }

  setDT(filt_df)
  res$n_target_pass_p <- nrow(filt_df)

  # require beta and se
  needed <- c("rsid", "beta", "se", "pvalue")
  if (!all(needed %in% names(filt_df))) {
    res$instrument_status <- sprintf("missing_columns: %s",
      paste(setdiff(needed, names(filt_df)), collapse = ","))
    return(as.data.table(res))
  }
  filt_df <- filt_df[!is.na(beta) & !is.na(se) & se > 0 & !is.na(rsid)]
  filt_df[, F_stat := (beta / se)^2]

  # F filter
  hits <- filt_df[F_stat >= F_THRESH]
  res$n_post_F <- nrow(hits)
  if (nrow(hits) == 0) {
    res$instrument_status <- "weak_instrument_only (F<10)"
    return(as.data.table(res))
  }

  res$F_mean   <- mean(hits$F_stat, na.rm = TRUE)
  res$p_min    <- min(hits$pvalue, na.rm = TRUE)
  lead_idx     <- which.min(hits$pvalue)
  res$lead_SNP <- hits$rsid[lead_idx]
  res$lead_beta <- hits$beta[lead_idx]
  res$lead_se   <- hits$se[lead_idx]

  # LD clump
  clumped <- tryCatch({
    ieugwasr::ld_clump(
      dat = data.frame(rsid = hits$rsid, pval = hits$pvalue),
      clump_r2 = 0.001, clump_kb = 10000, pop = "EUR"
    )
  }, error = function(e) NULL)

  if (is.null(clumped) || nrow(clumped) == 0) {
    res$n_post_clump <- 1L
    res$instrument_status <- "single_instrument_(clumping_unavailable)"
    return(as.data.table(res))
  }
  res$n_post_clump <- nrow(clumped)
  res$instrument_status <- if (nrow(clumped) >= 2L) "OK_multi_SNP"
                           else                       "single_instrument"
  as.data.table(res)
}


# =====================================================================
# 4. Main loop
# =====================================================================

results <- list()
n_pairs <- nrow(map) * 2L
counter <- 0L

for (i in seq_len(nrow(map))) {
  gene  <- map$gene[i]
  group <- map$group[i]

  ensg_row <- ensg_map[ensg_map$gene == gene]
  tss_row  <- tss_dt[tss_dt$symbol == gene]
  if (nrow(ensg_row) == 0 || nrow(tss_row) == 0 ||
      is.na(tss_row$chr[1]) || is.na(tss_row$tss[1])) {
    cat(sprintf("[!] %s: ENSG or TSS missing -- skipping\n", gene))
    next
  }
  ensg <- ensg_row$ensg[1]
  chr  <- tss_row$chr[1]
  tss  <- tss_row$tss[1]

  pos_start <- max(1L, tss - CIS_RADIUS)
  pos_end   <- tss + CIS_RADIUS

  for (role in c("primary", "secondary")) {
    counter <- counter + 1L
    tissue_short <- if (role == "primary") map$primary_tissue[i]
                    else                    map$secondary_tissue[i]
    qtd <- resolve_qtd(tissue_short)

    cat(sprintf("[%d/%d] %s | %s | %s -> %s (chr%s:%d+/-%dkb) ... ",
                counter, n_pairs, gene, group, role, tissue_short,
                chr, tss, CIS_RADIUS / 1000L))
    if (is.na(qtd)) {
      cat("no QTD\n")
      results[[length(results) + 1L]] <- data.table(
        group = group, gene = gene, ensg = ensg, chr = chr, tss = tss,
        tissue = tissue_short, tissue_role = role, qtd = NA_character_,
        n_window_total = 0L, n_target_pass_p = 0L,
        n_post_F = 0L, n_post_clump = 0L,
        F_mean = NA_real_, p_min = NA_real_,
        lead_SNP = NA_character_,
        lead_beta = NA_real_, lead_se = NA_real_,
        instrument_status = "no_QTD_mapping"
      )
      next
    }

    fetch <- fetch_cis_window(qtd, chr, pos_start, pos_end, ensg)

    # Save raw filtered (target gene only) rows
    if (!is.null(fetch$filtered) && nrow(fetch$filtered) > 0) {
      raw_path <- file.path(RAW_DIR,
        sprintf("%s_%s_%s.csv.gz", gene, role, qtd))
      fwrite(fetch$filtered, raw_path)
    }

    inst <- build_instrument(fetch$filtered, gene, tissue_short, qtd)
    inst[, `:=`(group = group, ensg = ensg,
                chr = chr, tss = tss,
                tissue_role = role,
                n_window_total = fetch$total)]
    setcolorder(inst, c("group", "gene", "ensg", "chr", "tss",
                        "tissue", "tissue_role", "qtd",
                        "n_window_total", "n_target_pass_p",
                        "n_post_F", "n_post_clump",
                        "F_mean", "p_min",
                        "lead_SNP", "lead_beta", "lead_se",
                        "instrument_status"))
    results[[length(results) + 1L]] <- inst
    cat(sprintf("%s (n_window=%d, n_target=%d, n_clump=%d)\n",
                inst$instrument_status,
                inst$n_window_total %||% 0L,
                inst$n_target_pass_p %||% 0L,
                inst$n_post_clump %||% 0L))
    Sys.sleep(0.2)
  }
}


# =====================================================================
# 5. Aggregate, write, summarise
# =====================================================================

inst_dt <- rbindlist(results, fill = TRUE)
fwrite(inst_dt, OUT_PATH)
cat(sprintf("\nWrote: %s (%d rows)\n", OUT_PATH, nrow(inst_dt)))

cat("\n===== Phase A2 Step 1 v2 - Instrument availability summary =====\n")
cat(sprintf("Total gene-tissue pairs queried: %d\n", nrow(inst_dt)))

cat("\nBy instrument_status:\n")
print(inst_dt[, .N, by = instrument_status][order(-N)])

cat("\nGenes with at least one usable instrument anywhere:\n")
ok_genes <- inst_dt[grepl("^OK|^single_instrument", instrument_status),
                    unique(gene)]
cat(sprintf("  n = %d / 37\n", length(ok_genes)))
cat(paste(sort(ok_genes), collapse = ", "), "\n")

cat("\nGenes with NO usable instrument anywhere:\n")
unusable <- setdiff(map$gene, ok_genes)
cat(sprintf("  n = %d / 37\n", length(unusable)))
if (length(unusable) > 0) cat(paste(unusable, collapse = ", "), "\n")

cat("\nBy group, n genes with usable instrument:\n")
print(inst_dt[grepl("^OK|^single_instrument", instrument_status),
              .(n_with_inst = uniqueN(gene)), by = group][order(group)])

cat("\nDone. Review 56_phaseA2_instruments_v2.csv before MR execution.\n")
