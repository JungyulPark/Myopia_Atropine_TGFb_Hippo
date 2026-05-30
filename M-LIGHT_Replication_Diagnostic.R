# ============================================================================
# M-LIGHT Task A + B: Replication source diagnostic (one-shot)
#
# Goal: 두 가지를 한 R session에서 확인
#   A. CP3 file의 5-anchor 가용성 (이미 분석된 게 있는지)
#   B. OpenGWAS에서 진짜 independent replication source 탐색
#
# Output: 단 5분 안에 다음 단계 결정에 필요한 모든 정보
# ============================================================================

# --- Setup -------------------------------------------------------------------
suppressPackageStartupMessages({
  library(ieugwasr)
})

cat("=========================================================\n")
cat("M-LIGHT Replication Source Diagnostic (Task A + B)\n")
cat("=========================================================\n\n")

# ============================================================================
# Task A: CP3 file 5-anchor 가용성
# ============================================================================
cat("===== TASK A: CP3 5-anchor availability =====\n\n")

cp3_path <- "C:/Projectbulid/Myopia/CP3/results/CREAM_replication.csv"

if (!file.exists(cp3_path)) {
  cat("⚠ CP3 file not found at:", cp3_path, "\n")
} else {
  cp3 <- read.csv(cp3_path)

  cat("Total rows:", nrow(cp3), "\n")
  cat("Columns:", paste(colnames(cp3), collapse = ", "), "\n\n")

  cat("Unique exposures (cis-eQTL gene IDs):\n")
  exposures <- unique(cp3$id.exposure)
  for (e in exposures) cat("  -", e, "\n")
  cat("\n")

  cat("Unique outcomes:\n")
  outcomes <- unique(cp3$id.outcome)
  for (o in outcomes) cat("  -", o, "\n")
  cat("\n")

  # Check if all 5 anchors are present
  anchor_eqtl_ids <- c(
    RDH5   = "eqtl-a-ENSG00000135437",
    CD55   = "eqtl-a-ENSG00000196352",
    TGFB1  = "eqtl-a-ENSG00000105329",
    CTNNB1 = "eqtl-a-ENSG00000168036",
    FBN1   = "eqtl-a-ENSG00000166147"
  )

  cat("5-anchor availability in CP3:\n")
  for (gene in names(anchor_eqtl_ids)) {
    eid <- anchor_eqtl_ids[[gene]]
    n_rows <- sum(cp3$id.exposure == eid)
    n_outcomes <- length(unique(cp3$id.outcome[cp3$id.exposure == eid]))
    cat(sprintf("  %-7s (%s): %d rows, %d outcomes\n",
                gene, eid, n_rows, n_outcomes))
  }

  # Full table
  cat("\nFull CP3 table:\n")
  print(cp3[, c("id.exposure", "id.outcome", "outcome", "nsnp", "b", "se", "pval")])
}

# ============================================================================
# Task B: OpenGWAS independent replication source search
# ============================================================================
cat("\n\n===== TASK B: OpenGWAS replication source search =====\n\n")

cat("Fetching available_outcomes() from OpenGWAS...\n")
ao <- tryCatch(available_outcomes(), error = function(e) {
  cat("⚠ OpenGWAS query failed:", conditionMessage(e), "\n")
  NULL
})

if (is.null(ao)) {
  cat("Cannot query OpenGWAS. Check network/token.\n")
} else {
  cat("Total outcomes available:", nrow(ao), "\n\n")

  # 1. Tedja 2018 CREAM consortium
  cat("--- 1. CREAM consortium / Tedja 2018 ---\n")
  cream_search <- ao[grep("CREAM|Tedja|GCST006085|GCST006086",
                          paste(ao$author, ao$id, ao$trait,
                                ao$consortium, sep = ";"),
                          ignore.case = TRUE), ]
  if (nrow(cream_search) > 0) {
    print(cream_search[, c("id", "trait", "author", "consortium", "sample_size")])
  } else {
    cat("  Not found in OpenGWAS.\n")
  }
  cat("\n")

  # 2. Non-UKB refractive error / myopia
  cat("--- 2. Non-UKB refractive error / myopia ---\n")
  myopia_search <- ao[grep("myopia|refractive|spherical",
                           ao$trait, ignore.case = TRUE), ]
  non_ukb <- myopia_search[!grepl("ukb-|UK Biobank",
                                  paste(myopia_search$id,
                                        myopia_search$consortium)), ]
  if (nrow(non_ukb) > 0) {
    print(head(non_ukb[order(-non_ukb$sample_size),
                       c("id", "trait", "author", "consortium", "sample_size")],
               15))
  } else {
    cat("  No non-UKB myopia/refractive found.\n")
  }
  cat("\n")

  # 3. FinnGen myopia
  cat("--- 3. FinnGen myopia ---\n")
  finngen_search <- ao[grep("finngen", ao$id, ignore.case = TRUE), ]
  finngen_eye <- finngen_search[grep("myopia|refraction|H7",
                                     finngen_search$trait, ignore.case = TRUE), ]
  if (nrow(finngen_eye) > 0) {
    print(finngen_eye[, c("id", "trait", "sample_size")])
  } else {
    cat("  No FinnGen myopia found.\n")
  }
  cat("\n")

  # 4. BBJ
  cat("--- 4. BBJ (Biobank Japan) eye traits ---\n")
  bbj_search <- ao[grep("bbj-", ao$id, ignore.case = TRUE), ]
  bbj_eye <- bbj_search[grep("myopia|refraction|spherical|eye",
                             bbj_search$trait, ignore.case = TRUE), ]
  if (nrow(bbj_eye) > 0) {
    print(bbj_eye[, c("id", "trait", "sample_size")])
  } else {
    cat("  No BBJ myopia/refractive found.\n")
  }
}

# ============================================================================
# Summary
# ============================================================================
cat("\n\n=========================================================\n")
cat("Summary / Next decision:\n")
cat("  Based on Task A: 5-anchor 모두 UKB Spherical R/L에 있는가?\n")
cat("  Based on Task B: 진짜 independent replication source 가용한가?\n")
cat("\n  If both yes \u2192 Path I (UKB sensitivity) + Path II (independent) 모두 진행\n")
cat("  If A yes, B no  \u2192 Path I + Manual Tedja download (Day2c script 재활성)\n")
cat("  If A no, B yes  \u2192 Path II 단독 (진짜 replication)\n")
cat("  If A no, B no   \u2192 Tedja CSV download 시작\n")
cat("=========================================================\n")
