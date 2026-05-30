# ===== Stage 1, Task 1.3b: GWAS Catalog file inventory =====
# Goal: verify what GWAS Catalog data user has locally
#       decide path: bulk local file vs REST API

library(data.table)

ROOT <- "C:/Projectbulid/Myopia"
GWAS <- file.path(ROOT, "pathy/raw_data/GWAS_Catalog")

cat("===== GWAS Catalog folder check =====\n")
cat(sprintf("Folder exists: %s\n", dir.exists(GWAS)))

files <- list.files(GWAS, full.names = FALSE)
cat(sprintf("Files in folder: %d\n", length(files)))
for (f in files) {
  full <- file.path(GWAS, f)
  size_mb <- round(file.size(full) / 1024 / 1024, 1)
  cat(sprintf("  %s  (%.1f MB)\n", f, size_mb))
}

# Check gwas_catalog_full.tsv structure
full_file <- file.path(GWAS, "gwas_catalog_full.tsv")
if (file.exists(full_file)) {
  cat("\n===== gwas_catalog_full.tsv structure =====\n")
  # Read first row only to get columns
  head_dt <- fread(full_file, nrows = 3, sep = "\t",
                   quote = "", fill = TRUE)
  cat(sprintf("Columns (%d): \n", ncol(head_dt)))
  print(names(head_dt))
  cat(sprintf("\nFile size suggests ~%s rows\n",
              format(file.info(full_file)$size / 250, big.mark = ",")))
  
  # Count rows efficiently
  cat("\nCounting total rows...\n")
  total_rows <- length(readLines(full_file))
  cat(sprintf("Total rows: %s\n", format(total_rows, big.mark = ",")))
}

# Check gwas_catalog_myopia.tsv (subset)
myopia_file <- file.path(GWAS, "gwas_catalog_myopia.tsv")
if (file.exists(myopia_file)) {
  cat("\n===== gwas_catalog_myopia.tsv structure =====\n")
  m <- fread(myopia_file, sep = "\t", quote = "", fill = TRUE)
  cat(sprintf("Rows: %d  Cols: %d\n", nrow(m), ncol(m)))
  cat("Columns:\n")
  print(names(m))
  cat("\nFirst 3 rows:\n")
  print(head(m, 3))
}

# Check for our 5 anchor SNPs in full catalog
if (file.exists(full_file)) {
  cat("\n===== Quick SNP check (5 anchors) =====\n")
  full_dt <- fread(full_file, sep = "\t", quote = "", fill = TRUE)
  cat(sprintf("Loaded full catalog: %d rows\n", nrow(full_dt)))
  
  # Identify SNP column (likely SNPS or SNP_ID_CURRENT)
  snp_col_candidates <- c("SNPS", "SNP_ID_CURRENT", "rsID", "rs_id", "snp_id")
  snp_col <- snp_col_candidates[snp_col_candidates %in% names(full_dt)][1]
  if (!is.na(snp_col)) {
    cat(sprintf("Using SNP column: %s\n", snp_col))
    anchor_snps <- c("rs1963413", "rs891376", "rs1722846", "rs56108400", "rs924816")
    for (rs in anchor_snps) {
      n_hits <- sum(grepl(rs, full_dt[[snp_col]], fixed = TRUE),
                    na.rm = TRUE)
      cat(sprintf("  %s : %d hits\n", rs, n_hits))
    }
  } else {
    cat("[!] SNP column not found among expected candidates\n")
    cat("Available columns:\n")
    print(names(full_dt))
  }
}

cat("\n===== Done =====\n")
