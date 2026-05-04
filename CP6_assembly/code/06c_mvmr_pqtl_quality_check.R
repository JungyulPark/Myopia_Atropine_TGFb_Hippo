# ============================================================================
# 06c_mvmr_pqtl_quality_check.R
# Purpose: STEP 23A-3 - Quality check INTERVAL pQTL instruments before MVMR
#          Verify: cis vs trans, F-stat, framework compatibility
# Author: Park Jungyul
# Date: 2026-04-30
# ============================================================================

required_pkgs <- c("readr", "dplyr", "ieugwasr", "knitr")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
  }
}

library(readr)
library(dplyr)
library(ieugwasr)
library(knitr)

Sys.setlocale("LC_ALL", "C")
set.seed(42)

opengwas_token <- Sys.getenv("OPENGWAS_JWT")
options(ieugwasr_jwt = opengwas_token)

cat("\n=== STEP 23A-3: INTERVAL pQTL QUALITY CHECK ===\n")

# ---- 1. Re-extract INTERVAL pQTL with full statistics ----
cat("\n--- 1. Extracting full statistics for INTERVAL pQTL ---\n")

iv_full <- tryCatch({
  ieugwasr::tophits(
    id = "prot-a-2950",
    pval = 5e-6,
    clump = 0,
    r2 = 0.001,
    kb = 10000
  )
}, error = function(e) {
  cat("Error:", e$message, "\n")
  NULL
})

if (is.null(iv_full)) {
  stop("Could not retrieve INTERVAL pQTL data")
}

cat(sprintf("Raw SNPs: %d\n", nrow(iv_full)))
cat("Columns available:\n")
print(names(iv_full))

# ---- 2. LD clumping ----
cat("\n--- 2. LD clumping ---\n")
clumped <- tryCatch({
  ieugwasr::ld_clump(
    dat = data.frame(rsid = iv_full$rsid, pval = iv_full$p, id = iv_full$id),
    clump_kb = 10000,
    clump_r2 = 0.001,
    clump_p = 5e-6,
    pop = "EUR"
  )
}, error = function(e) {
  cat("Clumping error:", e$message, "\n")
  data.frame(rsid = iv_full$rsid, pval = iv_full$p, id = iv_full$id)
})

cat(sprintf("Clumped SNPs: %d\n", nrow(clumped)))

# ---- 3. Merge with full statistics ----
clumped_full <- iv_full %>%
  filter(rsid %in% clumped$rsid)

cat("\n--- 3. Full statistics for clumped SNPs ---\n")

# Calculate F-statistic if beta and se available
if ("beta" %in% names(clumped_full) && "se" %in% names(clumped_full)) {
  clumped_full$F_stat <- (clumped_full$beta / clumped_full$se)^2
}

# Display key columns
display_cols <- intersect(
  c("rsid", "chr", "position", "ea", "nea", "eaf", "beta", "se", "p", "F_stat"),
  names(clumped_full)
)
print(kable(clumped_full %>% select(all_of(display_cols)),
            format = "pipe", digits = 4))

# ---- 4. Cis vs Trans classification ----
cat("\n--- 4. Cis vs Trans classification ---\n")
# TGFB1 gene location: chr 19, position ~41.3-41.4 Mb (GRCh37)
TGFB1_CHR <- 19
TGFB1_START <- 41330000  # GRCh37
TGFB1_END   <- 41354000  # GRCh37
CIS_WINDOW <- 1000000    # 1 Mb either side

if ("chr" %in% names(clumped_full) && "position" %in% names(clumped_full)) {
  clumped_full$position <- as.numeric(as.character(clumped_full$position))
  clumped_full$chr <- as.character(clumped_full$chr)
  
  clumped_full$is_cis <- clumped_full$chr == as.character(TGFB1_CHR) &
    clumped_full$position >= (TGFB1_START - CIS_WINDOW) &
    clumped_full$position <= (TGFB1_END + CIS_WINDOW)
  
  n_cis <- sum(clumped_full$is_cis, na.rm = TRUE)
  n_trans <- sum(!clumped_full$is_cis, na.rm = TRUE)
  
  cat(sprintf("Cis-pQTL (TGFB1 region, chr 19): %d\n", n_cis))
  cat(sprintf("Trans-pQTL (other regions):      %d\n", n_trans))
  
  cat("\n--- Cis-pQTL details ---\n")
  print(kable(clumped_full %>% filter(is_cis) %>% 
                select(any_of(c("rsid", "chr", "position", "p", "F_stat"))),
              format = "pipe", digits = 4))
  
  cat("\n--- Trans-pQTL by chromosome ---\n")
  if (n_trans > 0) {
    trans_summary <- clumped_full %>% 
      filter(!is_cis) %>% 
      group_by(chr) %>% 
      summarise(N = n(), Min_P = min(p, na.rm = TRUE)) %>%
      arrange(chr)
    print(kable(trans_summary, format = "pipe", digits = 4))
  }
} else {
  cat("Position info not available, cannot classify cis/trans.\n")
}

# ---- 5. F-statistic distribution ----
cat("\n--- 5. F-statistic distribution ---\n")
if ("F_stat" %in% names(clumped_full)) {
  cat(sprintf("F-stat range: %.2f to %.2f\n",
              min(clumped_full$F_stat, na.rm = TRUE),
              max(clumped_full$F_stat, na.rm = TRUE)))
  cat(sprintf("Median F-stat: %.2f\n", median(clumped_full$F_stat, na.rm = TRUE)))
  cat(sprintf("SNPs with F > 10: %d / %d\n",
              sum(clumped_full$F_stat > 10, na.rm = TRUE),
              nrow(clumped_full)))
  cat(sprintf("SNPs with F > 30 (strong): %d / %d\n",
              sum(clumped_full$F_stat > 30, na.rm = TRUE),
              nrow(clumped_full)))
}

# ---- 6. Cis-only filtered set (recommended for MVMR) ----
cat("\n--- 6. Final recommended instrument set ---\n")

if ("is_cis" %in% names(clumped_full)) {
  cis_only <- clumped_full %>% 
    filter(is_cis & (is.na(F_stat) | F_stat > 10))
  
  cat(sprintf("Cis-pQTLs with F > 10: %d\n", nrow(cis_only)))
  
  if (nrow(cis_only) >= 2) {
    cat("\n>> MVMR FEASIBLE with cis-pQTL only (most rigorous)\n")
    cat(">> Proceed to STEP 23B: Outcome harmonization\n")
  } else if (sum(clumped_full$F_stat > 10, na.rm = TRUE) >= 2) {
    cat("\n>> MVMR FEASIBLE with all (cis+trans) pQTLs\n")
    cat(">> Caveat: Trans-pQTLs require pleiotropy assumptions\n")
  } else {
    cat("\n>> MVMR still challenging\n")
  }
}

# ---- 7. Save outputs ----
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/data"
write_csv(clumped_full,
          file.path(output_dir, "06c_pQTL_TGFB1_clumped_full.csv"))

cat("\n=== END OF STEP 23A-3 ===\n")
cat("Output: 06c_pQTL_TGFB1_clumped_full.csv\n")
