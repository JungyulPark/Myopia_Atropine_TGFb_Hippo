#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# Phase A2 - GTEx Portal v2 API direct sanity check
# =====================================================================
# THE DECISIVE TEST: does GTEx Portal v8 itself contain a significant
# cis-eQTL for LATS2 in Cells_Cultured_fibroblasts?  This determines
# whether eQTL Catalogue filtered our genes out (Plan B) or whether
# the genes truly lack strong cis-eQTLs (Plan A).
#
# Endpoint:
#   https://gtexportal.org/api/v2/association/singleTissueEqtl
#     ?gencodeId=ENSGxxxxx
#     &tissueSiteDetailId=Cells_Cultured_fibroblasts
#
# Probes (3 representative genes, fast):
#   1. LATS2 fibroblast       (the gene we just declared NULL)
#   2. YAP1  fibroblast       (Hippo redundancy check)
#   3. DRD2  Brain_Putamen    (dopamine pathway check)
#
# Verdict logic:
#   PASS for ANY probe -> Plan B (GTEx Portal direct full pipeline)
#   FAIL for ALL       -> Plan A confirmed (Negative lock + pQTL pivot)
# =====================================================================

suppressPackageStartupMessages({
  library(httr); library(jsonlite); library(data.table)
})

PROBES <- list(
  list(g="LATS2", e="ENSG00000150457", v="ENSG00000150457.13",
       tissue="Cells_Cultured_fibroblasts"),
  list(g="YAP1",  e="ENSG00000137693", v="ENSG00000137693.20",
       tissue="Cells_Cultured_fibroblasts"),
  list(g="DRD2",  e="ENSG00000149295", v="ENSG00000149295.13",
       tissue="Brain_Putamen_basal_ganglia")
)

cat("===== GTEx Portal v2 API direct sanity check =====\n\n")
cat("Endpoint: https://gtexportal.org/api/v2/association/singleTissueEqtl\n\n")

results <- list()

for (i in seq_along(PROBES)) {
  p <- PROBES[[i]]
  cat(sprintf("[%d/%d] %s (%s) in %s\n",
              i, length(PROBES), p$g, p$v, p$tissue))

  # Try versioned ENSG first (GTEx convention)
  url1 <- sprintf(
    "https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId=%s&tissueSiteDetailId=%s&itemsPerPage=10",
    p$v, p$tissue)
  r1 <- tryCatch(GET(url1, accept_json(), timeout(60)),
                 error = function(e) NULL)
  body1 <- if (!is.null(r1)) content(r1, "text", encoding="UTF-8") else ""

  cat(sprintf("  v1 (versioned): HTTP %s, body length %d\n",
              if (!is.null(r1)) status_code(r1) else "ERR",
              nchar(body1)))

  # Try unversioned ENSG
  url2 <- sprintf(
    "https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId=%s&tissueSiteDetailId=%s&itemsPerPage=10",
    p$e, p$tissue)
  r2 <- tryCatch(GET(url2, accept_json(), timeout(60)),
                 error = function(e) NULL)
  body2 <- if (!is.null(r2)) content(r2, "text", encoding="UTF-8") else ""
  cat(sprintf("  v2 (unversioned): HTTP %s, body length %d\n",
              if (!is.null(r2)) status_code(r2) else "ERR",
              nchar(body2)))

  # Parse whichever variant gave 200
  best_body <- if (!is.null(r1) && status_code(r1) == 200) body1
               else if (!is.null(r2) && status_code(r2) == 200) body2
               else NA_character_

  n_eqtls <- 0L
  min_p <- NA_real_
  best_snp <- NA_character_
  if (!is.na(best_body)) {
    obj <- tryCatch(fromJSON(best_body), error = function(e) NULL)
    if (!is.null(obj)) {
      # GTEx v2 API returns {data: [...], paging_info: {...}}
      if (!is.null(obj$data) && is.data.frame(obj$data) && nrow(obj$data) > 0) {
        d <- as.data.table(obj$data)
        n_eqtls <- nrow(d)
        # Column name varies: pValue, p, pvalue
        p_col <- intersect(c("pValue","pvalue","p"), names(d))
        if (length(p_col) > 0) {
          min_p <- suppressWarnings(min(as.numeric(d[[p_col[1]]]), na.rm=TRUE))
        }
        snp_col <- intersect(c("snpId","variantId","rsId","rsid","snp"), names(d))
        if (length(snp_col) > 0) {
          best_snp <- d[[snp_col[1]]][1]
        }
        cat(sprintf("  Parsed: n_eqtls=%d, min_p=%s, sample SNP=%s\n",
                    n_eqtls,
                    if (is.na(min_p)) "NA" else formatC(min_p, format="e", digits=2),
                    best_snp))
        cat(sprintf("  Columns returned: %s\n", paste(names(d), collapse=", ")))
        cat(sprintf("  Sample first row:\n"))
        print(head(d, 1))
      } else {
        cat("  Response had no 'data' array or data was empty\n")
        cat(sprintf("  Top-level structure: %s\n",
                    paste(names(obj), collapse=", ")))
      }
    } else {
      cat("  Could not parse JSON\n")
    }
  } else {
    cat("  No HTTP 200 response\n")
  }

  passed_5em6 <- !is.na(min_p) && min_p < 5e-6
  if (passed_5em6) {
    cat(sprintf("  >>> %s: GTEx PORTAL HAS THIS eQTL (p<5e-6) <<<\n", p$g))
  } else {
    cat(sprintf("  >>> %s: NO eQTL passing 5e-6 in GTEx Portal <<<\n", p$g))
  }
  cat("\n")

  results[[i]] <- data.table(
    gene = p$g, ensg = p$e, tissue = p$tissue,
    n_eqtls = n_eqtls, min_p = min_p, best_snp = best_snp,
    passes_5em6 = passed_5em6
  )

  Sys.sleep(0.5)
}

out <- rbindlist(results, fill = TRUE)
fwrite(out, "C:/Projectbulid/Myopia/CP6_assembly/phase_A2/60_gtex_portal_sanity.csv")

cat("\n===== Summary =====\n")
print(out)

cat("\n===== Verdict =====\n")
n_pass <- sum(out$passes_5em6, na.rm = TRUE)
if (n_pass >= 1) {
  cat(sprintf("  %d/%d probes have GTEx Portal eQTL.\n", n_pass, nrow(out)))
  cat("  PLAN B JUSTIFIED: eQTL Catalogue filtered our genes out;\n")
  cat("                    GTEx Portal direct API access will recover them.\n")
} else {
  cat(sprintf("  0/%d probes have GTEx Portal eQTL.\n", nrow(out)))
  cat("  PLAN A CONFIRMED: genes truly lack strong cis-eQTLs in GTEx itself.\n")
  cat("                    Pivot to pQTL + Negative-finding lock.\n")
}
cat("\nDone.\n")
