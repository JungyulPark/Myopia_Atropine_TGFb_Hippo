#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# M-LIGHT Phase A2 - Step 1a/1b: ENSG mapping recovery + API sanity
# =====================================================================
# Two tasks in one script:
#
#   1a. Ensembl REST API lookup for the 11 missing genes
#       (STK3, MOB1A, NF2, WNT7A, LRP6, TH, DDC, DRD2, DRD4,
#        SLC6A3, COMT)
#       and any other gene listed in phaseA2_gene_tissue_map_v2.csv
#       that is absent from gene_to_ensg.csv.
#
#   1b. Sanity-check the eQTL Catalogue v2 API for one KNOWN-good gene
#       (TGFB1, ENSG00000105329) in fibroblast (QTD000216) to confirm
#       that the 43 "no_associations_returned" cases are real (not an
#       API/parameter-syntax bug on our side).
#
# Output:
#   gene_to_ensg.csv  (overwritten with all 37 genes mapped)
#   54_api_sanity_check.csv (TGFB1 fibroblast cis-window -> n_rows)
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(httr)
  library(jsonlite)
})

ROOT      <- "C:/Projectbulid/Myopia/CP6_assembly"
DATA_DIR  <- file.path(ROOT, "data")
PHASE_DIR <- file.path(ROOT, "phase_A2")

MAP_PATH      <- file.path(DATA_DIR, "phaseA2_gene_tissue_map_v2.csv")
ENSG_MAP_PATH <- file.path(DATA_DIR, "gene_to_ensg.csv")
SANITY_PATH   <- file.path(PHASE_DIR, "54_api_sanity_check.csv")

stopifnot(file.exists(MAP_PATH))

map <- fread(MAP_PATH)
if (file.exists(ENSG_MAP_PATH)) {
  existing <- fread(ENSG_MAP_PATH)
  if (!"gene" %in% names(existing) && "symbol" %in% names(existing)) {
    setnames(existing, "symbol", "gene")
  }
} else {
  existing <- data.table(gene = character(), ensg = character())
}

needed <- map$gene
missing <- setdiff(needed, existing$gene)

cat(sprintf("Genes in Phase A2 map: %d\n", length(needed)))
cat(sprintf("Already mapped: %d\n", length(intersect(needed, existing$gene))))
cat(sprintf("Missing ENSG: %d\n", length(missing)))
if (length(missing) > 0) {
  cat("Missing genes:\n")
  cat(paste0("  ", missing, collapse = "\n"), "\n")
}


# =====================================================================
# 1a. Ensembl REST API gene -> ENSG lookup
# =====================================================================
# Endpoint: https://rest.ensembl.org/lookup/symbol/homo_sapiens/{SYMBOL}
# Returns JSON with "id" = ENSG.

ensembl_lookup_symbol <- function(symbol) {
  url <- sprintf(
    "https://rest.ensembl.org/lookup/symbol/homo_sapiens/%s?expand=0",
    symbol)
  r <- tryCatch(
    GET(url, accept_json(), timeout(30)),
    error = function(e) NULL)
  if (is.null(r) || status_code(r) != 200) return(NA_character_)
  body <- content(r, "text", encoding = "UTF-8")
  obj <- tryCatch(fromJSON(body), error = function(e) NULL)
  if (is.null(obj) || is.null(obj$id)) return(NA_character_)
  obj$id
}

if (length(missing) > 0) {
  cat("\n----- Querying Ensembl REST for missing genes -----\n")
  recovered <- list()
  for (sym in missing) {
    cat(sprintf("  %s ... ", sym))
    ensg <- ensembl_lookup_symbol(sym)
    if (is.na(ensg)) {
      cat("NOT FOUND\n")
    } else {
      cat(sprintf("%s\n", ensg))
      recovered[[length(recovered) + 1L]] <- data.table(
        gene = sym, ensg = ensg)
    }
    Sys.sleep(0.15)  # be polite (Ensembl rate-limit ~15 req/sec)
  }
  if (length(recovered) > 0) {
    new_rows <- rbindlist(recovered)
    final_map <- unique(rbind(existing, new_rows), by = "gene")
    fwrite(final_map, ENSG_MAP_PATH)
    cat(sprintf("\nUpdated %s with %d new entries (%d total).\n",
                ENSG_MAP_PATH, nrow(new_rows), nrow(final_map)))
  } else {
    cat("\nWARNING: No genes recovered from Ensembl.\n")
  }
} else {
  cat("\nAll 37 genes already mapped. No recovery needed.\n")
}


# =====================================================================
# 1b. eQTL Catalogue API sanity check
# =====================================================================
# Use TGFB1 in fibroblast (QTD000216) as a known-positive control.
# TGFB1 was the original Phase A anchor (eQTLGen blood) and is highly
# expressed in fibroblasts.  We expect:
#   - HTTP 200
#   - many rows (cis-eQTL for TGFB1 should easily yield SNPs)
# If we get 0 rows here, the bug is on our side (parameter syntax,
# not data absence).

cat("\n----- API sanity check: TGFB1 in QTD000216 -----\n")
TGFB1_ENSG <- "ENSG00000105329"
QTD <- "QTD000216"

# Try several parameter combinations to learn correct syntax
sanity_results <- list()

# Variant 1: bare ENSG (current Step 1 approach)
test_url_1 <- sprintf(
  "https://www.ebi.ac.uk/eqtl/api/v2/datasets/%s/associations?gene_id=%s&size=10",
  QTD, TGFB1_ENSG)
cat(sprintf("Variant 1 (bare ENSG): %s\n", test_url_1))
r1 <- tryCatch(GET(test_url_1, accept_json(), timeout(30)),
               error = function(e) NULL)
if (!is.null(r1)) {
  body1 <- content(r1, "text", encoding = "UTF-8")
  cat(sprintf("  HTTP %d, body length %d chars\n",
              status_code(r1), nchar(body1)))
  cat(sprintf("  First 300 chars: %s\n",
              substr(body1, 1, 300)))
  df1 <- tryCatch(fromJSON(body1), error = function(e) NULL)
  n1 <- if (is.null(df1)) NA_integer_
        else if (is.data.frame(df1)) nrow(df1)
        else length(df1)
  sanity_results[[1]] <- data.table(
    variant = "bare_ENSG", url = test_url_1,
    http = status_code(r1), n_rows = n1)
}

# Variant 2: molecular_trait_id (alternative naming)
test_url_2 <- sprintf(
  "https://www.ebi.ac.uk/eqtl/api/v2/datasets/%s/associations?molecular_trait_id=%s&size=10",
  QTD, TGFB1_ENSG)
cat(sprintf("Variant 2 (molecular_trait_id): %s\n", test_url_2))
r2 <- tryCatch(GET(test_url_2, accept_json(), timeout(30)),
               error = function(e) NULL)
if (!is.null(r2)) {
  body2 <- content(r2, "text", encoding = "UTF-8")
  cat(sprintf("  HTTP %d, body length %d chars\n",
              status_code(r2), nchar(body2)))
  df2 <- tryCatch(fromJSON(body2), error = function(e) NULL)
  n2 <- if (is.null(df2)) NA_integer_
        else if (is.data.frame(df2)) nrow(df2)
        else length(df2)
  sanity_results[[2]] <- data.table(
    variant = "molecular_trait_id", url = test_url_2,
    http = status_code(r2), n_rows = n2)
}

# Variant 3: position-based query (chr19 41,836,812 +/- 100kb)
# TGFB1 TSS = chr19:41,836,812 (GRCh38)
test_url_3 <- sprintf(
  "https://www.ebi.ac.uk/eqtl/api/v2/datasets/%s/associations?chromosome=19&pos_start=41736812&pos_end=41936812&size=10",
  QTD)
cat(sprintf("Variant 3 (position): %s\n", test_url_3))
r3 <- tryCatch(GET(test_url_3, accept_json(), timeout(30)),
               error = function(e) NULL)
if (!is.null(r3)) {
  body3 <- content(r3, "text", encoding = "UTF-8")
  cat(sprintf("  HTTP %d, body length %d chars\n",
              status_code(r3), nchar(body3)))
  df3 <- tryCatch(fromJSON(body3), error = function(e) NULL)
  n3 <- if (is.null(df3)) NA_integer_
        else if (is.data.frame(df3)) nrow(df3)
        else length(df3)
  sanity_results[[3]] <- data.table(
    variant = "pos_range", url = test_url_3,
    http = status_code(r3), n_rows = n3)
}

# Variant 4: ENSG with version suffix (Ensembl returns versioned IDs)
test_url_4 <- sprintf(
  "https://www.ebi.ac.uk/eqtl/api/v2/datasets/%s/associations?molecular_trait_id=%s.20&size=10",
  QTD, TGFB1_ENSG)
cat(sprintf("Variant 4 (versioned ENSG): %s\n", test_url_4))
r4 <- tryCatch(GET(test_url_4, accept_json(), timeout(30)),
               error = function(e) NULL)
if (!is.null(r4)) {
  body4 <- content(r4, "text", encoding = "UTF-8")
  cat(sprintf("  HTTP %d, body length %d chars\n",
              status_code(r4), nchar(body4)))
  df4 <- tryCatch(fromJSON(body4), error = function(e) NULL)
  n4 <- if (is.null(df4)) NA_integer_
        else if (is.data.frame(df4)) nrow(df4)
        else length(df4)
  sanity_results[[5]] <- data.table(
    variant = "versioned_ENSG", url = test_url_4,
    http = status_code(r4), n_rows = n4)
}

if (length(sanity_results) > 0) {
  sanity_dt <- rbindlist(sanity_results, fill = TRUE)
  fwrite(sanity_dt, SANITY_PATH)
  cat("\n----- Sanity-check summary -----\n")
  print(sanity_dt[, .(variant, http, n_rows)])
  cat(sprintf("\nWrote: %s\n", SANITY_PATH))
}

cat("\nDone. Review the variant that returned non-zero n_rows -- that\n")
cat("is the correct query syntax for Phase A2 Step 1 v2.\n")
