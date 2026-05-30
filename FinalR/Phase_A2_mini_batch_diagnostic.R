#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# Phase A2 - Definitive 5-gene mini-batch diagnostic
# =====================================================================
# Critical question: is the LATS2 fibroblast NULL a panel-wide pattern
# or a single-gene-tissue artefact?
#
# Strategy: probe 6 (gene, tissue) pairs spanning the panel groups
# AND a known-positive control (TGFB1 in Whole_Blood, which Phase A
# proved has a significant cis-eQTL).  If TGFB1/Whole_Blood comes back
# empty, the API/pipeline is broken for ALL genes; if it comes back
# with hits, then group-level NULL findings are real biology.
#
# Output: 59_diagnostic_5gene.csv
# =====================================================================

suppressPackageStartupMessages({
  library(httr); library(jsonlite); library(data.table)
})

`%||%` <- function(a, b) if (is.null(a) || (length(a)==1 && is.na(a))) b else a


# (gene, ensg, chr, tss, qtd, tissue_label)
PROBES <- list(
  list(g="LATS2",  e="ENSG00000150457", chr="13", tss=21061603,
       qtd="QTD000216", t="Fibroblast (already null)"),
  list(g="LATS2",  e="ENSG00000150457", chr="13", tss=21061603,
       qtd="QTD000171", t="Brain_Cortex"),
  list(g="YAP1",   e="ENSG00000137693", chr="11", tss=102110099,
       qtd="QTD000216", t="Fibroblast"),
  list(g="TGFB2",  e="ENSG00000092969", chr="1",  tss=218346288,
       qtd="QTD000216", t="Fibroblast"),
  list(g="DRD2",   e="ENSG00000149295", chr="11", tss=113280318,
       qtd="QTD000196", t="Brain_Putamen"),
  list(g="TGFB1",  e="ENSG00000105329", chr="19", tss=41330323,
       qtd="QTD000356", t="Whole_Blood (POSITIVE CONTROL)")
)

RADIUS <- 500000L

scan_window <- function(qtd, chr, pos_start, pos_end, target_ensg,
                        max_pages = 50L) {
  base <- sprintf(
    "https://www.ebi.ac.uk/eqtl/api/v2/datasets/%s/associations",
    qtd)
  page <- 0L
  total_rows <- 0L
  unique_genes <- character(0)
  hits_for_target <- 0L
  min_p_target <- NA_real_
  best_p_overall <- NA_real_
  best_gene_overall <- NA_character_
  max_pos <- 0L

  repeat {
    url <- sprintf("%s?pos=%s:%d-%d&size=1000&start=%d",
                   base, chr, pos_start, pos_end, page * 1000L)
    r <- tryCatch(GET(url, accept_json(), timeout(60)),
                  error = function(e) NULL)
    if (is.null(r) || status_code(r) != 200) break
    df <- tryCatch(fromJSON(content(r, "text", encoding="UTF-8")),
                   error = function(e) NULL)
    if (is.null(df) || (is.data.frame(df) && nrow(df) == 0)) break
    if (!is.data.frame(df)) break
    setDT(df)
    total_rows <- total_rows + nrow(df)
    unique_genes <- union(unique_genes, unique(df$gene_id))
    if ("position" %in% names(df)) {
      max_pos <- max(max_pos, max(df$position, na.rm = TRUE))
    }

    # target gene rows
    f <- df[gene_id == target_ensg]
    if (nrow(f) > 0) {
      hits_for_target <- hits_for_target + nrow(f)
      this_min <- min(f$pvalue, na.rm = TRUE)
      if (is.na(min_p_target) || this_min < min_p_target) {
        min_p_target <- this_min
      }
    }

    # best p overall (any gene)
    if ("pvalue" %in% names(df)) {
      this_best <- min(df$pvalue, na.rm = TRUE)
      if (is.na(best_p_overall) || this_best < best_p_overall) {
        best_p_overall <- this_best
        best_gene_overall <- df$gene_id[which.min(df$pvalue)]
      }
    }

    if (nrow(df) < 1000) break
    page <- page + 1L
    if (page >= max_pages) break
    Sys.sleep(0.1)
  }

  list(
    total_rows = total_rows,
    pages = page + 1L,
    unique_genes = length(unique_genes),
    target_rows = hits_for_target,
    min_p_target = min_p_target,
    target_pass_5em6 = !is.na(min_p_target) && min_p_target < 5e-6,
    best_p_overall = best_p_overall,
    best_gene_overall = best_gene_overall,
    max_pos_reached = max_pos
  )
}


cat("===== Phase A2 mini-batch diagnostic =====\n\n")

results <- list()
for (i in seq_along(PROBES)) {
  p <- PROBES[[i]]
  pos_start <- max(1L, p$tss - RADIUS)
  pos_end   <- p$tss + RADIUS

  cat(sprintf("[%d/%d] %-8s in %-30s (chr%s:%d +/-500kb)\n",
              i, length(PROBES), p$g, p$t, p$chr, p$tss))
  res <- scan_window(p$qtd, p$chr, pos_start, pos_end, p$e)
  cat(sprintf("        rows=%d  pages=%d  uniq_genes=%d\n",
              res$total_rows, res$pages, res$unique_genes))
  cat(sprintf("        target rows: %d  min_p_target: %s\n",
              res$target_rows,
              if (is.na(res$min_p_target)) "NA"
              else formatC(res$min_p_target, format="e", digits=2)))
  cat(sprintf("        target passes p<5e-6: %s\n",
              ifelse(isTRUE(res$target_pass_5em6), "YES", "NO")))
  cat(sprintf("        best overall: %s (P=%s)\n",
              res$best_gene_overall %||% "NA",
              if (is.na(res$best_p_overall)) "NA"
              else formatC(res$best_p_overall, format="e", digits=2)))

  # Flag positive control
  if (grepl("POSITIVE", p$t)) {
    if (isTRUE(res$target_pass_5em6)) {
      cat("        >>> POSITIVE CONTROL PASSED: pipeline is working <<<\n")
    } else {
      cat("        >>> POSITIVE CONTROL FAILED: pipeline is broken <<<\n")
    }
  }
  cat("\n")

  results[[i]] <- data.table(
    gene = p$g, tissue = p$t, qtd = p$qtd,
    total_rows = res$total_rows, pages = res$pages,
    unique_genes = res$unique_genes,
    target_rows = res$target_rows,
    min_p_target = res$min_p_target,
    target_pass_5em6 = res$target_pass_5em6,
    best_p_overall = res$best_p_overall,
    best_gene_overall = res$best_gene_overall,
    max_pos_reached = res$max_pos_reached
  )
  Sys.sleep(0.3)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

out <- rbindlist(results, fill = TRUE)
fwrite(out, "C:/Projectbulid/Myopia/CP6_assembly/phase_A2/59_diagnostic_5gene.csv")

cat("\n===== Summary =====\n")
print(out[, .(gene, tissue, total_rows, target_rows,
              min_p_target, target_pass_5em6)])

cat("\nKey verdict:\n")
pos_ctl <- out[grepl("POSITIVE", tissue)]
if (nrow(pos_ctl) > 0) {
  if (isTRUE(pos_ctl$target_pass_5em6[1])) {
    cat("  Pipeline WORKING.  Empty results elsewhere = real biology.\n")
  } else {
    cat("  Pipeline BROKEN.   Empty results elsewhere are NOT trustworthy.\n")
  }
}
cat("\nDone.\n")
