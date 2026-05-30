# ===== M-LIGHT Real Status Check Part 2 =====

ROOT <- "C:/Projectbulid/Myopia"

# 1. List ALL CSVs in data/ (full list)
data_dir <- file.path(ROOT, "CP6_assembly/data")
csvs <- list.files(data_dir, pattern = "\\.csv$", recursive = FALSE)
cat(sprintf("===== ALL %d CSVs in data/ =====\n", length(csvs)))
for (c in csvs) cat("  ", c, "\n")

# 2. List all subfolders in data/
cat("\n===== Subfolders in data/ =====\n")
subdirs <- list.dirs(data_dir, recursive = FALSE, full.names = FALSE)
for (d in subdirs) {
  full <- file.path(data_dir, d)
  n_files <- length(list.files(full, recursive = TRUE))
  cat(sprintf("  %s/  (%d files)\n", d, n_files))
}

# 3. List Phase A2 contents
phaseA2 <- file.path(ROOT, "CP6_assembly/phase_A2")
cat("\n===== Phase A2 folder contents =====\n")
pa2_files <- list.files(phaseA2, recursive = TRUE)
cat(sprintf("Total files: %d\n", length(pa2_files)))
# Show first 40
for (f in head(pa2_files, 40)) cat("  ", f, "\n")
if (length(pa2_files) > 40) cat(sprintf("  ... (%d more)\n", length(pa2_files) - 40))

# 4. Check for specific anchor files
cat("\n===== Anchor-related file search =====\n")
anchor_keywords <- c("anchor", "tier1", "CTNNB1", "CD55", "RDH5", "FBN1",
                     "coloc", "5anchor", "master_numbers")
all_files <- list.files(ROOT, recursive = TRUE, full.names = FALSE)
for (kw in anchor_keywords) {
  hits <- all_files[grepl(kw, all_files, ignore.case = TRUE)]
  cat(sprintf("  '%s': %d hits\n", kw, length(hits)))
  for (h in head(hits, 5)) cat("    ", h, "\n")
}

cat("\n===== DONE =====\n")
