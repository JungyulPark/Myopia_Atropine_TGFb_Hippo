# ===== Stage 1, Task 1.3a: PhenoScanner Sanity Check =====
# Goal: test PhenoScanner v2 with single SNP (rs1963413 TGFB1)
#       verify endpoint, response format, column names

library(httr)
library(jsonlite)
library(data.table)

# PhenoScanner v2 API endpoint
# https://github.com/phenoscanner/phenoscanner
# REST endpoint: http://www.phenoscanner.medschl.cam.ac.uk/api/v2/
# 
# Query format:
#   GET http://www.phenoscanner.medschl.cam.ac.uk/api/v2/?query=rs1963413
#                                                       &catalogue=GWAS
#                                                       &p=5E-8
#                                                       &proxies=None
#                                                       &r2=0.8
#                                                       &build=37
# Returns: JSON or HTML depending on Accept header

cat("===== PhenoScanner v2 Sanity Check =====\n\n")

# Test 1: simple GET
test_snp <- "rs1963413"
url <- sprintf(
  "http://www.phenoscanner.medschl.cam.ac.uk/api/v2/?query=%s&catalogue=GWAS&p=5E-8&proxies=None&r2=0.8&build=37",
  test_snp
)
cat(sprintf("Query URL:\n  %s\n\n", url))

t0 <- Sys.time()
r <- tryCatch(
  GET(url, accept_json(), timeout(120)),
  error = function(e) {
    cat(sprintf("Error: %s\n", e$message))
    NULL
  }
)
dt <- as.numeric(Sys.time() - t0, units = "secs")

if (is.null(r)) {
  cat("FAIL: connection error\n")
  cat("Try alternative endpoint or wait + retry\n")
} else {
  cat(sprintf("HTTP %d in %.1f sec\n", status_code(r), dt))
  body_text <- content(r, "text", encoding = "UTF-8")
  cat(sprintf("Body length: %d chars\n", nchar(body_text)))
  
  # Show first 500 chars
  cat("\n===== First 500 chars of body =====\n")
  cat(substr(body_text, 1, 500), "\n")
  
  # Try parse as JSON
  obj <- tryCatch(
    fromJSON(body_text, simplifyVector = FALSE),
    error = function(e) NULL
  )
  
  if (!is.null(obj)) {
    cat("\n===== JSON parse SUCCESS =====\n")
    cat(sprintf("Top-level keys: %s\n",
                paste(names(obj), collapse = ", ")))
    
    # PhenoScanner returns structure with 'snps' and 'results' typically
    if ("results" %in% names(obj)) {
      n_results <- length(obj$results)
      cat(sprintf("Number of results: %d\n", n_results))
      if (n_results > 0) {
        cat("\nFirst result structure:\n")
        print(obj$results[[1]])
      }
    }
    if ("snps" %in% names(obj)) {
      cat("\nSNPs section:\n")
      print(obj$snps)
    }
  } else {
    cat("\n===== JSON parse FAIL =====\n")
    cat("Response is not JSON. Show 1500 chars:\n")
    cat(substr(body_text, 1, 1500), "\n")
    
    # Check if HTML
    if (grepl("<html", body_text, ignore.case = TRUE)) {
      cat("\n[!] Response appears to be HTML (web page, not API)\n")
      cat("    Try alternative endpoint or check phenoscanner_R package\n")
    }
  }
}

cat("\n===== Sanity check complete =====\n")
cat("If HTTP 200 + JSON parse OK + results present:\n")
cat("  -> proceed to Task 1.3b (5 SNP full query)\n")
cat("If anything wrong:\n")
cat("  -> stop here, report to Claude, evaluate alternative endpoint\n")
