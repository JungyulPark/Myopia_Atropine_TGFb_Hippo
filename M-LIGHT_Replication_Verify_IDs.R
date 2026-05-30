# ============================================================================
# Path C Step 1 — Verify Tedja 2018 / CREAM OpenGWAS IDs
#
# Goal: Confirm which OpenGWAS ID corresponds to actual Tedja 2018 CREAM
#       myopia/spherical equivalent (not "Prostate cancer" mislabel).
#
# Why this step:
#   - Diagnostic found TGFB1 × ebi-a-GCST006085 = "Prostate cancer" (label error)
#   - GCST006085 is actually Tedja 2018 myopia GWAS in GWAS Catalog
#   - Need to find correct OpenGWAS ID for actual CREAM data
#
# Output: List of verified myopia/refractive error IDs to use for MR
# ============================================================================

suppressPackageStartupMessages({
  library(ieugwasr)
  library(dplyr)
})

cat("====================================================\n")
cat("Path C Step 1: Verify Tedja 2018 / CREAM IDs\n")
cat("====================================================\n\n")

# Fetch available outcomes
cat("Fetching OpenGWAS available outcomes...\n")
ao <- available_outcomes()
cat("Total outcomes:", nrow(ao), "\n\n")

# ============================================================================
# Search 1: GCST006085 through GCST006090 (Tedja 2018 range)
# ============================================================================
cat("--- Search 1: GCST006085-006090 (Tedja 2018 candidate IDs) ---\n")
tedja_ids <- ao[grep("GCST00608[5-9]|GCST006090", ao$id), ]
if (nrow(tedja_ids) > 0) {
  print(tedja_ids[, c("id", "trait", "author", "year", "consortium",
                       "sample_size", "ncase", "ncontrol")])
} else {
  cat("  No GCST006085-006090 IDs found.\n")
}
cat("\n")

# ============================================================================
# Search 2: All Tedja-authored studies in OpenGWAS
# ============================================================================
cat("--- Search 2: All Tedja MS-authored studies ---\n")
tedja_author <- ao[grep("Tedja", ao$author, ignore.case = TRUE), ]
if (nrow(tedja_author) > 0) {
  print(tedja_author[, c("id", "trait", "author", "year", "sample_size")])
} else {
  cat("  No Tedja-authored studies found.\n")
}
cat("\n")

# ============================================================================
# Search 3: CREAM consortium
# ============================================================================
cat("--- Search 3: CREAM consortium ---\n")
cream_consortium <- ao[grep("CREAM", ao$consortium, ignore.case = TRUE), ]
if (nrow(cream_consortium) > 0) {
  print(cream_consortium[, c("id", "trait", "author", "year",
                              "consortium", "sample_size")])
} else {
  cat("  No CREAM consortium studies found.\n")
}
cat("\n")

# ============================================================================
# Search 4: All myopia/refractive error / spherical equivalent
# ============================================================================
cat("--- Search 4: All myopia / refractive / spherical equivalent ---\n")
myopia_all <- ao[grep("myopia|refractive|spherical equivalent",
                      ao$trait, ignore.case = TRUE), ]
cat("Total myopia-related outcomes:", nrow(myopia_all), "\n\n")

# Filter out UKB and ice-cream junk
myopia_non_ukb <- myopia_all[!grepl("ukb-|UK Biobank|cream intake|Ice-cream",
                                     paste(myopia_all$id, myopia_all$consortium,
                                           myopia_all$trait)), ]
if (nrow(myopia_non_ukb) > 0) {
  print(myopia_non_ukb[order(-myopia_non_ukb$sample_size),
                       c("id", "trait", "author", "year", "consortium",
                         "sample_size")])
} else {
  cat("  No non-UKB myopia/refractive outcomes found.\n")
}
cat("\n")

# ============================================================================
# Search 5: Hysi 2020 (UKB-based but large-scale myopia)
# ============================================================================
cat("--- Search 5: Hysi 2020 myopia ---\n")
hysi_search <- ao[grep("Hysi", ao$author, ignore.case = TRUE), ]
hysi_eye <- hysi_search[grep("myopia|refractive|spherical|eye",
                              hysi_search$trait, ignore.case = TRUE), ]
if (nrow(hysi_eye) > 0) {
  print(hysi_eye[, c("id", "trait", "author", "year", "sample_size")])
} else {
  cat("  No Hysi-authored myopia studies found.\n")
}
cat("\n")

# ============================================================================
# Decision summary
# ============================================================================
cat("====================================================\n")
cat("DECISION SUMMARY\n")
cat("====================================================\n\n")

cat("Recommended outcomes for Path C MR analysis:\n\n")
cat("  Layer 1 (True Independent — CREAM/Tedja):\n")
cat("    Look at Search 1, 2, 3 above\n")
cat("    Best candidate: lowest 'year' Tedja-authored with consortium='CREAM'\n\n")
cat("  Layer 2 (True Independent — FinnGen):\n")
cat("    ID: finn-b-H7_MYOPIA (CONFIRMED in previous diagnostic)\n\n")
cat("  Layer 3 (UKB Sensitivity):\n")
cat("    ID: ukb-b-19994 (Spherical power right)\n")
cat("    ID: ukb-b-7500  (Spherical power left)\n\n")
cat("Next: Once Tedja CREAM ID confirmed, run Path C Step 2 (Full MR Engine)\n")
cat("====================================================\n")
