#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# Phase A2 - GTEx API endpoint exhaustive test (5 min final attempt)
# =====================================================================
# Critical fact discovered: GTEx Portal v2 API now serves Release V10
# data with Gencode ID ENSG00000105329.11 for TGFB1, but our previous
# queries used .9 (which is v8 release).  This explains some empties.
#
# Now we test multiple endpoint variants AND the corrected versioned
# Gencode ID to determine if any API path actually returns eQTL data.
#
# Tests use TGFB1 in Whole_Blood as the positive control (verifiably
# eQTL-rich per GTEx Portal gene page).
#
# If ANY endpoint returns non-empty -> use that for Step 1 v4
# If ALL endpoints empty -> bulk download path is the only option
# =====================================================================

suppressPackageStartupMessages({
  library(httr); library(jsonlite); library(data.table)
})

# Use the V10 versioned ID we just confirmed from the Portal page
ENSG_VERSIONED_V10 <- "ENSG00000105329.11"
ENSG_VERSIONED_V8  <- "ENSG00000105329.9"
ENSG_BARE          <- "ENSG00000105329"
TISSUE             <- "Whole_Blood"

BASE <- "https://gtexportal.org/api/v2"

# Candidate endpoints + parameter shapes
TESTS <- list(
  list(label = "singleTissueEqtl + V10",
       url = sprintf("%s/association/singleTissueEqtl?gencodeId=%s&tissueSiteDetailId=%s&itemsPerPage=10",
                     BASE, ENSG_VERSIONED_V10, TISSUE)),

  list(label = "significantSingleTissueEqtl + V10",
       url = sprintf("%s/association/significantSingleTissueEqtl?gencodeId=%s&tissueSiteDetailId=%s&itemsPerPage=10",
                     BASE, ENSG_VERSIONED_V10, TISSUE)),

  list(label = "significantSingleTissueEqtls (plural) + V10",
       url = sprintf("%s/association/significantSingleTissueEqtls?gencodeId=%s&tissueSiteDetailId=%s&itemsPerPage=10",
                     BASE, ENSG_VERSIONED_V10, TISSUE)),

  list(label = "fineMapping (independent eQTL) + V10",
       url = sprintf("%s/association/fineMapping?gencodeId=%s&tissueSiteDetailId=%s&itemsPerPage=10",
                     BASE, ENSG_VERSIONED_V10, TISSUE)),

  list(label = "ldExpression (LD-pruned eQTL) + V10",
       url = sprintf("%s/association/ldExpression?gencodeId=%s&tissueSiteDetailId=%s&itemsPerPage=10",
                     BASE, ENSG_VERSIONED_V10, TISSUE)),

  list(label = "expressionGene + V10",
       url = sprintf("%s/expression/medianGeneExpression?gencodeId=%s",
                     BASE, ENSG_VERSIONED_V10)),

  list(label = "eqtlGenes (eGene list) + V10",
       url = sprintf("%s/association/eqtlGenes?gencodeId=%s&tissueSiteDetailId=%s",
                     BASE, ENSG_VERSIONED_V10, TISSUE))
)

cat("===== GTEx Portal v2 API endpoint exhaustive test =====\n")
cat(sprintf("Probe: TGFB1 (%s) in %s\n", ENSG_VERSIONED_V10, TISSUE))
cat("(Public GTEx Portal page confirms TGFB1 is an eGene in Whole_Blood)\n\n")

results <- list()

for (i in seq_along(TESTS)) {
  t <- TESTS[[i]]
  cat(sprintf("[%d/%d] %s\n", i, length(TESTS), t$label))
  cat(sprintf("       URL: %s\n", t$url))
  r <- tryCatch(GET(t$url, accept_json(), timeout(60)),
                error = function(e) NULL)
  if (is.null(r)) {
    cat("       NETWORK ERROR\n\n")
    results[[i]] <- data.table(label = t$label, http = NA_integer_,
                               body_len = NA_integer_, has_data = FALSE,
                               n_rows = 0L, top_keys = "")
    next
  }
  body <- content(r, "text", encoding = "UTF-8")
  http <- status_code(r)
  cat(sprintf("       HTTP %d, body length %d\n", http, nchar(body)))

  obj <- tryCatch(fromJSON(body), error = function(e) NULL)
  has_data <- FALSE
  n_rows <- 0L
  top_keys <- ""
  if (!is.null(obj)) {
    top_keys <- paste(names(obj), collapse = ",")
    if (!is.null(obj$data)) {
      if (is.data.frame(obj$data)) {
        n_rows <- nrow(obj$data)
        has_data <- n_rows > 0
      } else if (is.list(obj$data)) {
        n_rows <- length(obj$data)
        has_data <- n_rows > 0
      }
    }
  }
  cat(sprintf("       Top-level keys: %s\n", top_keys))
  cat(sprintf("       n_rows in 'data': %d\n", n_rows))

  if (has_data) {
    cat("       *** NON-EMPTY ***  Sample row:\n")
    if (is.data.frame(obj$data)) {
      print(head(obj$data, 1))
    } else {
      print(obj$data[[1]])
    }
  } else {
    cat(sprintf("       Body (first 300 chars): %s\n",
                substr(body, 1, 300)))
  }
  cat("\n")

  results[[i]] <- data.table(
    label = t$label, http = http, body_len = nchar(body),
    has_data = has_data, n_rows = n_rows, top_keys = top_keys
  )
  Sys.sleep(0.4)
}

out <- rbindlist(results, fill = TRUE)
fwrite(out, "C:/Projectbulid/Myopia/CP6_assembly/phase_A2/61_endpoint_test.csv")

cat("\n===== Summary =====\n")
print(out[, .(label, http, body_len, has_data, n_rows)])

cat("\n===== Verdict =====\n")
n_pass <- sum(out$has_data, na.rm = TRUE)
if (n_pass >= 1) {
  cat(sprintf("  %d endpoint(s) returned data.\n", n_pass))
  passing <- out[has_data == TRUE, label]
  cat(sprintf("  WORKING ENDPOINTS: %s\n", paste(passing, collapse = " | ")))
  cat("  -> Use the simplest passing endpoint for Step 1 v4 (API path).\n")
} else {
  cat("  All endpoints empty.\n")
  cat("  -> GTEx Portal v2 API does not expose eQTL data the way we need.\n")
  cat("  -> Bulk download path required (option (a)).\n")
}
cat("\nDone.\n")
