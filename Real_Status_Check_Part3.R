# ===== M-LIGHT 5-Anchor Real Numbers Check =====

ROOT <- "C:/Projectbulid/Myopia"
DATA <- file.path(ROOT, "CP6_assembly/data")

library(data.table)

# 1. 26_master_numbers_v3.csv - core numbers
cat("===== 26_master_numbers_v3.csv =====\n")
m <- fread(file.path(DATA, "26_master_numbers_v3.csv"))
cat(sprintf("Rows: %d  Cols: %d\n", nrow(m), ncol(m)))
print(names(m))
cat("\n--- First 20 rows ---\n")
print(head(m, 20))

# 2. 41_independent_anchors.csv - the 5 anchors!
cat("\n\n===== 41_independent_anchors.csv =====\n")
if (file.exists(file.path(DATA, "41_independent_anchors.csv"))) {
  a <- fread(file.path(DATA, "41_independent_anchors.csv"))
  cat(sprintf("Rows: %d  Cols: %d\n", nrow(a), ncol(a)))
  print(names(a))
  cat("\n--- All rows ---\n")
  print(a)
}

# 3. 43_coloc_results.csv - colocalization for 4+1 anchors
cat("\n\n===== 43_coloc_results.csv =====\n")
if (file.exists(file.path(DATA, "43_coloc_results.csv"))) {
  c <- fread(file.path(DATA, "43_coloc_results.csv"))
  cat(sprintf("Rows: %d  Cols: %d\n", nrow(c), ncol(c)))
  print(names(c))
  cat("\n--- All rows ---\n")
  print(c)
}

# 4. 39_validated_hits_tier1.csv - Tier 1 validation
cat("\n\n===== 39_validated_hits_tier1.csv =====\n")
if (file.exists(file.path(DATA, "39_validated_hits_tier1.csv"))) {
  v <- fread(file.path(DATA, "39_validated_hits_tier1.csv"))
  cat(sprintf("Rows: %d  Cols: %d\n", nrow(v), ncol(v)))
  print(names(v))
  cat("\n--- All rows ---\n")
  print(v)
}

# 5. 38_expanded_mr_results_tier1_primary.csv - expanded MR
cat("\n\n===== 38_expanded_mr_results_tier1_primary.csv =====\n")
if (file.exists(file.path(DATA, "38_expanded_mr_results_tier1_primary.csv"))) {
  e <- fread(file.path(DATA, "38_expanded_mr_results_tier1_primary.csv"))
  cat(sprintf("Rows: %d  Cols: %d\n", nrow(e), ncol(e)))
  print(names(e))
  cat("\n--- First 15 rows ---\n")
  print(head(e, 15))
}

# 6. Day 1 verdict content
cat("\n\n===== pathy/Day1_RDH5_direction/verdict.md =====\n")
verdict_path <- file.path(ROOT, "pathy/Day1_RDH5_direction/verdict.md")
if (file.exists(verdict_path)) {
  cat(readLines(verdict_path), sep = "\n")
}

cat("\n\n===== DONE =====\n")
