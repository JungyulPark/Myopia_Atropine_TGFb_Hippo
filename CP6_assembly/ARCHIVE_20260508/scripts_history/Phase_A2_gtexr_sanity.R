#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# Phase A2 - gtexr sanity check (Plan B entry)
# =====================================================================
# Verify gtexr (or fall-back manual GTEx Portal v2 API call with
# correct Gencode-versioned ID) works for the TGFB1 Whole_Blood
# positive control before committing to Step 1 v4.
#
# gtexr handles:
#   - Gencode version translation (v26 hardcoded for GTEx v8)
#   - Tissue ID validation via tissueSiteDetailId enum
#   - Pagination internal
# =====================================================================

# --- Try installing gtexr if not present ---
if (!requireNamespace("gtexr", quietly = TRUE)) {
  cat("Installing gtexr ...\n")
  tryCatch(install.packages("gtexr"), error = function(e) {
    cat("CRAN install failed; trying remotes::install_github...\n")
    if (!requireNamespace("remotes", quietly = TRUE))
      install.packages("remotes")
    remotes::install_github("graeme-baldwin/gtexr",
                            quiet = FALSE)
  })
}

ok <- requireNamespace("gtexr", quietly = TRUE)
cat(sprintf("gtexr available: %s\n", ok))

suppressPackageStartupMessages({
  library(httr); library(jsonlite); library(data.table)
  if (ok) library(gtexr)
})


# =====================================================================
# Path 1: gtexr - if available, this is the primary path
# =====================================================================

if (ok) {
  cat("\n===== Path 1: gtexr =====\n")

  # 1a. List available tissues
  cat("\n[1a] Listing GTEx v8 tissues via gtexr...\n")
  tissues <- tryCatch(gtexr::get_tissue_site_detail(), error = function(e) NULL)
  if (!is.null(tissues)) {
    cat(sprintf("  n_tissues: %d\n", nrow(tissues)))
    cat("  Sample IDs:\n")
    print(head(tissues[, c("tissueSiteDetailId", "tissueSiteDetail")], 8))
    target_t <- c("Whole_Blood", "Cells_Cultured_fibroblasts",
                  "Brain_Cortex", "Brain_Putamen_basal_ganglia")
    cat("\n  Phase A2 tissue ID match:\n")
    for (t in target_t) {
      hit <- t %in% tissues$tissueSiteDetailId
      cat(sprintf("    %-35s : %s\n", t, ifelse(hit, "OK", "MISSING")))
    }
  } else {
    cat("  get_tissue_site_detail() failed\n")
  }

  # 1b. Positive control: TGFB1 in Whole_Blood
  cat("\n[1b] Positive control: TGFB1 in Whole_Blood\n")
  # gtexr auto-resolves the gencodeId for a gene symbol
  fn_names <- ls("package:gtexr")
  cat("  gtexr exported functions:\n")
  print(fn_names)

  # Try both common API paths
  res <- NULL
  if ("get_significant_single_tissue_eqtls" %in% fn_names) {
    cat("\n  Trying get_significant_single_tissue_eqtls(...)\n")
    res <- tryCatch(
      gtexr::get_significant_single_tissue_eqtls(
        gencodeId = "ENSG00000105329",
        tissueSiteDetailId = "Whole_Blood",
        itemsPerPage = 50),
      error = function(e) { cat("    ERR:", conditionMessage(e), "\n"); NULL })
  } else if ("get_single_tissue_eqtls" %in% fn_names) {
    cat("\n  Trying get_single_tissue_eqtls(...)\n")
    res <- tryCatch(
      gtexr::get_single_tissue_eqtls(
        gencodeId = "ENSG00000105329",
        tissueSiteDetailId = "Whole_Blood"),
      error = function(e) { cat("    ERR:", conditionMessage(e), "\n"); NULL })
  }

  if (!is.null(res) && nrow(res) > 0) {
    cat(sprintf("\n  >>> POSITIVE CONTROL PASS: %d eQTL rows for TGFB1 in Whole_Blood\n",
                nrow(res)))
    cat("  Sample columns: \n")
    print(head(names(res), 15))
    cat("  Sample row:\n")
    print(head(res, 1))
  } else {
    cat("\n  >>> Positive control via gtexr returned 0 rows.\n")
  }
}


# =====================================================================
# Path 2: fall-back direct API with correct Gencode v26
# =====================================================================
# GTEx v8 uses Gencode v26.  We need the actual versioned ENSG used
# by GTEx, which we can get from the gene-search endpoint.

cat("\n===== Path 2: direct API with gene-search resolution =====\n")

# 2a. Resolve TGFB1 to its GTEx Gencode v26 versioned ID
url_search <- "https://gtexportal.org/api/v2/reference/gene?geneId=TGFB1"
cat(sprintf("\n[2a] Gene search: %s\n", url_search))
r_search <- GET(url_search, accept_json(), timeout(60))
cat(sprintf("  HTTP %d, body length %d\n",
            status_code(r_search),
            nchar(content(r_search, "text", encoding = "UTF-8"))))
body_search <- content(r_search, "text", encoding = "UTF-8")
cat("  Body (first 800 chars):\n")
cat(substr(body_search, 1, 800), "\n")

# Try to extract the gencodeId
obj_s <- tryCatch(fromJSON(body_search), error = function(e) NULL)
gencode_id_resolved <- NA_character_
if (!is.null(obj_s)) {
  # Various possible structures
  if (!is.null(obj_s$data)) {
    if (is.data.frame(obj_s$data) && "gencodeId" %in% names(obj_s$data)) {
      gencode_id_resolved <- obj_s$data$gencodeId[1]
    }
  } else if ("gencodeId" %in% names(obj_s)) {
    gencode_id_resolved <- obj_s$gencodeId[1]
  }
}
cat(sprintf("\n  Resolved gencodeId: %s\n", gencode_id_resolved))

# 2b. If we resolved a versioned ID, try eQTL fetch
if (!is.na(gencode_id_resolved)) {
  url_eqtl <- sprintf(
    "https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId=%s&tissueSiteDetailId=Whole_Blood&itemsPerPage=10",
    gencode_id_resolved)
  cat(sprintf("\n[2b] Refetching with resolved ID: %s\n", url_eqtl))
  r2 <- GET(url_eqtl, accept_json(), timeout(60))
  body2 <- content(r2, "text", encoding = "UTF-8")
  cat(sprintf("  HTTP %d, body length %d\n", status_code(r2), nchar(body2)))
  cat("  Body (first 800 chars):\n")
  cat(substr(body2, 1, 800), "\n")
}

cat("\nDone.\n")
