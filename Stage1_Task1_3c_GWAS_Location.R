# ===== Stage 1, Task 1.3c: GWAS Catalog file true location =====
# Goal: find where GWAS Catalog files actually are on disk

library(data.table)

ROOT <- "C:/Projectbulid/Myopia"

cat("===== Search for GWAS Catalog files anywhere under ROOT =====\n")

# Recursive search for gwas_catalog file names
gwas_files <- list.files(ROOT, pattern = "gwas.*catalog",
                          recursive = TRUE, full.names = TRUE,
                          ignore.case = TRUE)

cat(sprintf("Found %d files matching 'gwas.*catalog':\n", length(gwas_files)))
for (f in gwas_files) {
  size_mb <- round(file.size(f) / 1024 / 1024, 1)
  cat(sprintf("  %s  (%.1f MB)\n",
              sub(paste0(ROOT, "/"), "", f, fixed = TRUE),
              size_mb))
}

# Also search for raw_data folder
cat("\n===== Search for raw_data folders =====\n")
raw_data_dirs <- list.dirs(ROOT, recursive = TRUE, full.names = TRUE)
raw_data_hits <- raw_data_dirs[grepl("raw_data", raw_data_dirs,
                                     ignore.case = TRUE)]
cat(sprintf("Found %d raw_data folders:\n", length(raw_data_hits)))
for (d in raw_data_hits) {
  n_files <- length(list.files(d, recursive = TRUE))
  cat(sprintf("  %s  (%d files inside)\n",
              sub(paste0(ROOT, "/"), "", d, fixed = TRUE),
              n_files))
  # Show files inside (first 10)
  inside <- list.files(d, recursive = TRUE, full.names = FALSE)
  for (f in head(inside, 10)) cat(sprintf("    + %s\n", f))
  if (length(inside) > 10) cat(sprintf("    ... (%d more)\n",
                                       length(inside) - 10))
}

# Also search for pathy folder
cat("\n===== pathy folder full listing =====\n")
pathy <- file.path(ROOT, "pathy")
if (dir.exists(pathy)) {
  pathy_items <- list.files(pathy, recursive = TRUE,
                             include.dirs = TRUE, full.names = FALSE)
  cat(sprintf("Items in pathy/ : %d\n", length(pathy_items)))
  for (it in head(pathy_items, 30)) cat(sprintf("  %s\n", it))
}

cat("\n===== Done =====\n")
