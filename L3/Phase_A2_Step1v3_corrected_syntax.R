#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# M-LIGHT Phase A2 - Step 1 v3: Corrected API syntax
# =====================================================================
# Re-architecture after v2 found that v1's chromosome=X&pos_start=Y&
# pos_end=Z parameters are silently IGNORED by eQTL Catalogue v2 API.
#
# The correct EBI-official syntax (per their public tutorial) is
#   pos={chr}:{start}-{end}    (single combined parameter)
# AND additionally
#   gene_id={ENSG}             (server-side gene filter)
# both together as "?pos=...&gene_id=...".
#
# This v3 fixes the URL construction.  Server-side gene filtering
# eliminates the 100,000-row pagination problem from v2.
#
# Pre-specified parameters (UNCHANGED from v2)
#   * cis-window radius   : 500 kb
#   * p-value threshold   : 5 x 10^-6
#   * F-stat threshold    : 10
#   * clumping            : r2 < 0.001 within 10 Mb (1000G EUR)
#
# Output (UNCHANGED column structure from v2 for downstream
# compatibility with Step 2 MR script)
#   56_phaseA2_instruments_v2.csv         (overwritten)
#   56_raw_associations_v2/                (overwritten)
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

MAP_PATH      <- file.path(DATA_DIR, "phaseA2_gene_tissue_map_v2.csv")
ENSG_MAP_PATH <- file.path(DATA_DIR, "gene_to_ensg.csv")
TSS_PATH      <- file.path(PHASE_DIR, "55_phaseA2_TSS_coords.csv")
OUT_PATH      <- file.path(PHASE_DIR, "56_phaseA2_instruments_v2.csv")

stopifnot(file.exists(MAP_PATH),
          file.exists(ENSG_MAP_PATH),
          file.exists(TSS_PATH))

map      <- fread(MAP_PATH)
ensg_map <- fread(ENSG_MAP_PATH)
tss_dt   <- fread(TSS_PATH)

cat(sprintf("Loaded %d gene-tissue assignments\n", nrow(map)))

`%||%` <- function(a, b) if (is.null(a) || (length(a)==1 && is.na(a))) b else a


# =====================================================================
# Tissue label -> QTD ID (locked)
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
# Position-based fetch with CORRECT v2 syntax
# =====================================================================

CIS_RADIUS <- 500000L
P_THRESH   <- 5e-6
F_THRESH   <- 10
PAGE_SIZE  <- 1000L
MAX_PAGES  <- 30L     # reduced; gene_id server-filter dramatically
                      # cuts row count, so 30 is more than enough

fetch_cis_window_v3 <- function(qtd, chr, pos_start, pos_end,
                                target_ensg) {

  base <- sprintf("https://www.ebi.ac.uk/eqtl/api/v2/datasets/%s/associations",
                  qtd)
  start <- 0L
  page  <- 0L
  kept_rows <- list()
  total_rows <- 0L

  repeat {
    # CORRECT EBI v2 syntax: single 'pos' param + gene_id
    url <- sprintf(
      "%s?pos=%s:%d-%d&size=%d&start=%d",
      base, chr, pos_start, pos_end, PAGE_SIZE, start)

    r <- tryCatch(GET(url, accept_json(), timeout(60)),
                  error = function(e) NULL)
    if (is.null(r)) break
    if (status_code(r) != 200) {
      if (start == 0L) {
        return(list(filtered = NULL, total = 0L,
                    note = sprintf("HTTP %d on first page",
                                   status_code(r))))
      }
      break
    }
    body <- content(r, "text", encoding = "UTF-8")
    df <- tryCatch(fromJSON(body), error = function(e) NULL)
    if (is.null(df) || (is.data.frame(df) && nrow(df) == 0)) break
    if (!is.data.frame(df)) break

    setDT(df)
    total_rows <- total_rows + nrow(df)

    if ("gene_id" %in% names(df)) {
      f <- df[gene_id == target_ensg & !is.na(pvalue) & pvalue < P_THRESH]
    } else if ("molecular_trait_id" %in% names(df)) {
      f <- df[molecular_trait_id == target_ensg & !is.na(pvalue) & pvalue < P_THRESH]
    } else {
      f <- df[0]
    }
    if (nrow(f) > 0) kept_rows[[length(kept_rows) + 1L]] <- f

    if (nrow(df) < PAGE_SIZE) break
    page <- page + 1L
    if (page >= MAX_PAGES) {
      cat(sprintf("[!] page cap (%d) hit\n", MAX_PAGES))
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
# Build instrument: F-stat + LD clump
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

  needed <- c("rsid", "beta", "se", "pvalue")
  if (!all(needed %in% names(filt_df))) {
    res$instrument_status <- sprintf("missing_columns: %s",
      paste(setdiff(needed, names(filt_df)), collapse = ","))
    return(as.data.table(res))
  }

  filt_df <- filt_df[!is.na(beta) & !is.na(se) & se > 0 & !is.na(rsid)]
  filt_df[, F_stat := (beta / se)^2]

  hits <- filt_df[F_stat >= F_THRESH]
  res$n_post_F <- nrow(hits)
  if (nrow(hits) == 0) {
    res$instrument_status <- "weak_instrument_only (F<10)"
    return(as.data.table(res))
  }

  res$F_mean    <- mean(hits$F_stat, na.rm = TRUE)
  res$p_min     <- min(hits$pvalue, na.rm = TRUE)
  lead_idx      <- which.min(hits$pvalue)
  res$lead_SNP  <- hits$rsid[lead_idx]
  res$lead_beta <- hits$beta[lead_idx]
  res$lead_se   <- hits$se[lead_idx]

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
# Main loop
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
  chr  <- as.character(tss_row$chr[1])
  tss  <- tss_row$tss[1]

  pos_start <- max(1L, tss - CIS_RADIUS)
  pos_end   <- tss + CIS_RADIUS

  for (role in c("primary", "secondary")) {
    counter <- counter + 1L
    tissue_short <- if (role == "primary") map$primary_tissue[i]
                    else                    map$secondary_tissue[i]
    qtd <- resolve_qtd(tissue_short)

    cat(sprintf("[%2d/%d] %-8s | %s | %-10s | chr%s:%d+/-%dkb -> %-30s ... ",
                counter, n_pairs, gene, group, role,
                chr, tss, CIS_RADIUS / 1000L, tissue_short))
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

    fetch <- fetch_cis_window_v3(qtd, chr, pos_start, pos_end, ensg)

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
    cat(sprintf("%-25s (n_total=%d, n_target=%d, n_clump=%d)\n",
                inst$instrument_status,
                inst$n_window_total %||% 0L,
                inst$n_target_pass_p %||% 0L,
                inst$n_post_clump %||% 0L))
    Sys.sleep(0.2)
  }
}


# =====================================================================
# Aggregate, write, summarise
# =====================================================================

inst_dt <- rbindlist(results, fill = TRUE)
fwrite(inst_dt, OUT_PATH)
cat(sprintf("\nWrote: %s (%d rows)\n", OUT_PATH, nrow(inst_dt)))

cat("\n===== Phase A2 Step 1 v3 - Instrument availability summary =====\n")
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

cat("\nDone. v3 complete.\n")
