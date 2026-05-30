#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# Quick OpenGWAS GTEx availability check
# Purpose: confirm which GTEx tissues are queryable BEFORE running full
# Phase A2 Step 1.  Run this 1 time only.

suppressPackageStartupMessages({
  library(data.table)
  library(ieugwasr)
})

cat("===== OpenGWAS catalogue scan for GTEx datasets =====\n")

# Query OpenGWAS for ALL GWAS datasets and filter for "GTEx" in trait/note
catalog <- tryCatch(ieugwasr::gwasinfo(),
                    error = function(e) {
                      cat("ERROR connecting to OpenGWAS:\n")
                      print(e); NULL
                    })

if (is.null(catalog)) stop("Cannot reach OpenGWAS. Check JWT and network.")

cat(sprintf("Total OpenGWAS datasets: %d\n", nrow(catalog)))

# Filter for likely GTEx datasets
gtex_rows <- catalog[grepl("GTEx|gtex", catalog$trait, ignore.case = TRUE) |
                     grepl("GTEx|gtex", catalog$note,  ignore.case = TRUE) |
                     grepl("^gtex|^GTEX", catalog$id,  ignore.case = TRUE), ]
cat(sprintf("Datasets matching 'GTEx': %d\n", nrow(gtex_rows)))

if (nrow(gtex_rows) > 0) {
  cat("\nSample IDs (first 20):\n")
  print(head(gtex_rows[, .(id, trait, note)], 20))
}

# Also scan for eQTL datasets
eqtl_rows <- catalog[grepl("eQTL|eqtl", catalog$trait, ignore.case = TRUE) |
                     grepl("^eqtl-", catalog$id), ]
cat(sprintf("\nTotal eQTL datasets in OpenGWAS: %d\n", nrow(eqtl_rows)))
cat("ID prefixes:\n")
prefixes <- substr(eqtl_rows$id, 1, 7)
print(table(prefixes))

# Save catalog for later inspection
fwrite(eqtl_rows,
       "C:/Projectbulid/Myopia/CP6_assembly/phase_A2/opengwas_eqtl_catalog.csv")
cat("\nSaved eQTL catalog to opengwas_eqtl_catalog.csv\n")
