#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# Phase A2 - Quick API syntax sanity check (correct syntax)
# =====================================================================
# Test the EBI-official syntax discovered from the eQTL Catalogue v2
# tutorial:
#   pos={chr}:{start}-{end} + gene_id={ENSG}
#
# Use TGFB1 in fibroblast (QTD000216) as known-positive control
# (TSS chr19:41,330,323 GRCh38).
# =====================================================================

suppressPackageStartupMessages({
  library(httr)
  library(jsonlite)
  library(data.table)
})

QTD <- "QTD000216"
ENSG <- "ENSG00000105329"   # TGFB1
CHR <- "19"
TSS <- 41330323L            # GRCh38
RADIUS <- 500000L
POS_START <- TSS - RADIUS
POS_END   <- TSS + RADIUS

cat("===== Correct-syntax sanity check (pos=chr:start-end) =====\n")

# Variant A: pos + gene_id (full official)
url_A <- sprintf(
  "https://www.ebi.ac.uk/eqtl/api/v2/datasets/%s/associations?pos=%s:%d-%d&gene_id=%s&size=10",
  QTD, CHR, POS_START, POS_END, ENSG)
cat(sprintf("\nA. pos + gene_id\n   %s\n", url_A))
rA <- GET(url_A, accept_json(), timeout(60))
cat(sprintf("   HTTP %d, body length %d\n",
            status_code(rA), nchar(content(rA, "text", encoding="UTF-8"))))
if (status_code(rA) == 200) {
  dfA <- fromJSON(content(rA, "text", encoding="UTF-8"))
  if (is.data.frame(dfA) && nrow(dfA) > 0) {
    setDT(dfA)
    cat(sprintf("   n_rows: %d\n", nrow(dfA)))
    cat(sprintf("   chromosome: %s\n", paste(unique(dfA$chromosome), collapse=",")))
    cat(sprintf("   position range: %d - %d\n",
                min(dfA$position), max(dfA$position)))
    cat(sprintf("   unique gene_ids: %s\n",
                paste(head(unique(dfA$gene_id), 5), collapse=",")))
    cat(sprintf("   target ENSG match: %s\n",
                if (any(dfA$gene_id == ENSG)) "FOUND" else "NOT FOUND"))
    cat(sprintf("   Sample row: rsid=%s, beta=%.4f, pvalue=%.2e\n",
                dfA$rsid[1], dfA$beta[1], dfA$pvalue[1]))
  } else {
    cat("   Empty response or non-tabular\n")
  }
}

# Variant B: pos only (position without gene filter)
url_B <- sprintf(
  "https://www.ebi.ac.uk/eqtl/api/v2/datasets/%s/associations?pos=%s:%d-%d&size=10",
  QTD, CHR, POS_START, POS_END)
cat(sprintf("\nB. pos only\n   %s\n", url_B))
rB <- GET(url_B, accept_json(), timeout(60))
cat(sprintf("   HTTP %d\n", status_code(rB)))
if (status_code(rB) == 200) {
  dfB <- fromJSON(content(rB, "text", encoding="UTF-8"))
  if (is.data.frame(dfB) && nrow(dfB) > 0) {
    setDT(dfB)
    cat(sprintf("   n_rows: %d, chromosome: %s\n",
                nrow(dfB), paste(unique(dfB$chromosome), collapse=",")))
    cat(sprintf("   position range: %d - %d\n",
                min(dfB$position), max(dfB$position)))
  }
}

cat("\nDone.\n")
