# ===== Stage 1, Task 1.4a: Coloc sensitivity sanity check =====
# Goal: 1) verify coloc package, 2) check rds file contents for sensitivity test feasibility

library(data.table)

ROOT <- "C:/Projectbulid/Myopia"
COLOC_PROG <- file.path(ROOT, "CP6_assembly/data/coloc_progress")

# 1. Package check
cat("===== Package check =====\n")
cat(sprintf("coloc installed: %s\n",
            requireNamespace("coloc", quietly = TRUE)))
if (requireNamespace("coloc", quietly = TRUE)) {
  cat(sprintf("coloc version: %s\n",
              as.character(packageVersion("coloc"))))
}

# 2. RDS file inventory
cat("\n===== RDS files in coloc_progress =====\n")
rds_files <- list.files(COLOC_PROG, pattern = "\\.rds$", full.names = TRUE)
for (f in rds_files) {
  cat(sprintf("\n--- %s ---\n", basename(f)))
  obj <- readRDS(f)
  cat(sprintf("Class: %s\n", class(obj)[1]))
  if (is.list(obj)) {
    cat(sprintf("Top-level names: %s\n",
                paste(names(obj), collapse = ", ")))
    # Check for region data
    if ("summary" %in% names(obj)) {
      cat("Has 'summary' (PP values):\n")
      print(obj$summary)
    }
    if ("results" %in% names(obj)) {
      n_res <- if (is.data.frame(obj$results)) nrow(obj$results) else length(obj$results)
      cat(sprintf("Has 'results' (SNP-level): %d entries\n", n_res))
      if (is.data.frame(obj$results)) {
        cat("results columns:\n")
        print(names(obj$results))
        cat("First 3 rows:\n")
        print(head(obj$results, 3))
      }
    }
    if ("row" %in% names(obj)) {
      cat("Has 'row':\n")
      str(obj$row, max.level = 1)
    }
    # Look for raw beta/SE that allow re-running coloc with new priors
    for (key in c("d_expo", "d_outc", "exposure_data", "outcome_data",
                  "expo", "outc", "betaA", "betaB", "varbetaA", "varbetaB")) {
      if (key %in% names(obj)) {
        cat(sprintf("Has '%s': present (rerun possible)\n", key))
      }
    }
  } else {
    str(obj, max.level = 1)
  }
}

cat("\n===== Done =====\n")
cat("If 'd_expo'/'d_outc' or raw beta/varbeta present -> sensitivity feasible.\n")
cat("If only 'summary' + SNP-level PP -> need to refetch from OpenGWAS.\n")
