# ============================================================================
# 06b_mvmr_gtex_pqtl_scoping.R
# Purpose: STEP 23A-2 - Try GTEx and pQTL alternatives for TGFB1 instruments
#          since eQTLGen alone yielded only 1 independent SNP.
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
if (nchar(opengwas_token) < 10) {
  stop("OPENGWAS_JWT not set")
}
options(ieugwasr_jwt = opengwas_token)

cat("\n=== STEP 23A-2: GTEX + PQTL TGFB1 SCOPING ===\n")

# ---- 1. List all TGFB1-related datasets in OpenGWAS ----
cat("\n--- 1. Searching OpenGWAS for TGFB1 datasets ---\n")

tgfb1_datasets <- tryCatch({
  ieugwasr::gwasinfo() %>%
    filter(grepl("TGFB1|TGF-?beta-?1|ENSG00000105329", trait, ignore.case = TRUE) |
           grepl("ENSG00000105329", id, ignore.case = TRUE))
}, error = function(e) {
  cat("Error retrieving GWAS info:", e$message, "\n")
  data.frame()
})

if (nrow(tgfb1_datasets) > 0) {
  cat(sprintf("Found %d TGFB1-related datasets:\n", nrow(tgfb1_datasets)))
  print(tgfb1_datasets %>%
          select(any_of(c("id", "trait", "consortium", "population", "sample_size"))))
  
  write_csv(tgfb1_datasets,
            "C:/Projectbulid/Myopia/CP6_assembly/data/06b_TGFB1_datasets_search.csv")
} else {
  cat("No TGFB1-specific datasets found via search.\n")
}

# ---- 2. Manually defined alternative sources ----
cat("\n--- 2. Trying known alternative sources ---\n")

# Known alternative TGFB1 instruments sources
alternative_ids <- c(
  "eqtl-a-ENSG00000105329",  # eQTLGen blood (already tried)
  "prot-a-2950",              # INTERVAL TGFB1 pQTL (Sun 2018)
  "prot-c-3175_60_2"          # SomaLogic TGFB1
)

results <- data.frame(
  Source_ID = alternative_ids,
  Description = c("eQTLGen blood (cis-eQTL)",
                  "INTERVAL Sun 2018 pQTL",
                  "SomaLogic pQTL"),
  N_SNPs_at_5e6 = NA_integer_,
  N_clumped = NA_integer_,
  Top_SNP = NA_character_,
  Status = NA_character_,
  stringsAsFactors = FALSE
)

for (i in seq_along(alternative_ids)) {
  src <- alternative_ids[i]
  cat(sprintf("\n>> Trying: %s\n", src))
  
  result <- tryCatch({
    iv <- ieugwasr::tophits(
      id = src,
      pval = 5e-6,
      clump = 0,
      r2 = 0.001,
      kb = 10000
    )
    
    if (is.null(iv) || nrow(iv) == 0) {
      cat("  No SNPs at P < 5e-6\n")
      list(raw = 0, clumped = 0, top = NA, status = "No SNPs")
    } else {
      n_raw <- nrow(iv)
      cat(sprintf("  Raw SNPs: %d\n", n_raw))
      
      clumped <- tryCatch({
        ieugwasr::ld_clump(
          dat = data.frame(rsid = iv$rsid, pval = iv$p, id = iv$id),
          clump_kb = 10000,
          clump_r2 = 0.001,
          clump_p = 5e-6,
          pop = "EUR"
        )
      }, error = function(e) {
        cat("  Clumping failed:", e$message, "\n")
        data.frame(rsid = iv$rsid, pval = iv$p, id = iv$id)
      })
      
      n_c <- nrow(clumped)
      cat(sprintf("  Clumped SNPs: %d\n", n_c))
      
      if (n_c > 0) {
        cat(sprintf("  Top SNP: %s (P=%.2e)\n", clumped$rsid[1], clumped$pval[1]))
      }
      
      list(raw = n_raw, clumped = n_c, 
           top = ifelse(n_c > 0, clumped$rsid[1], NA),
           status = "OK")
    }
  }, error = function(e) {
    cat(sprintf("  ERROR: %s\n", e$message))
    list(raw = NA, clumped = NA, top = NA, status = paste("ERROR:", e$message))
  })
  
  results$N_SNPs_at_5e6[i] <- result$raw
  results$N_clumped[i] <- result$clumped
  results$Top_SNP[i] <- as.character(result$top)
  results$Status[i] <- result$status
}

# ---- 3. Try GTEx-style searches in OpenGWAS ----
cat("\n--- 3. Trying GTEx blood eQTL search ---\n")

gtex_search <- tryCatch({
  ieugwasr::gwasinfo() %>%
    filter(grepl("gtex", id, ignore.case = TRUE) &
           grepl("ENSG00000105329|TGFB1", trait, ignore.case = TRUE))
}, error = function(e) {
  cat("Error:", e$message, "\n")
  data.frame()
})

if (nrow(gtex_search) > 0) {
  cat(sprintf("GTEx-related TGFB1 datasets: %d\n", nrow(gtex_search)))
  print(gtex_search %>% select(any_of(c("id", "trait", "consortium"))))
  
  for (gid in gtex_search$id) {
    cat(sprintf("\n>> Trying GTEx: %s\n", gid))
    
    iv <- tryCatch({
      ieugwasr::tophits(id = gid, pval = 5e-6, clump = 0, r2 = 0.001, kb = 10000)
    }, error = function(e) {
      cat(sprintf("  ERROR: %s\n", e$message))
      NULL
    })
    
    if (!is.null(iv) && nrow(iv) > 0) {
      cat(sprintf("  Raw SNPs: %d\n", nrow(iv)))
      
      clumped <- tryCatch({
        ieugwasr::ld_clump(
          dat = data.frame(rsid = iv$rsid, pval = iv$p, id = iv$id),
          clump_kb = 10000, clump_r2 = 0.001, clump_p = 5e-6, pop = "EUR"
        )
      }, error = function(e) data.frame(rsid = iv$rsid, pval = iv$p))
      
      cat(sprintf("  Clumped: %d SNPs\n", nrow(clumped)))
      if (nrow(clumped) > 0) {
        cat(sprintf("  Top: %s\n", clumped$rsid[1]))
      }
    } else {
      cat("  No SNPs found\n")
    }
  }
} else {
  cat("No GTEx TGFB1-specific datasets found in OpenGWAS catalog.\n")
}

# ---- 4. Summary ----
cat("\n=== SUMMARY: ALL TGFB1 SOURCES ===\n")
print(kable(results, format = "pipe"))

write_csv(results,
          "C:/Projectbulid/Myopia/CP6_assembly/data/06b_TGFB1_alternative_sources.csv")

# ---- 5. Decision ----
total_independent <- sum(results$N_clumped, na.rm = TRUE)

cat("\n=== MVMR FINAL FEASIBILITY ===\n")
cat(sprintf("Total candidate sources tried: %d\n", nrow(results)))
cat(sprintf("Sources with at least 1 instrument: %d\n",
            sum(results$N_clumped >= 1, na.rm = TRUE)))

# Check if combining sources gives ≥2 unique SNPs
unique_top_snps <- unique(na.omit(results$Top_SNP))
cat(sprintf("Unique top SNPs across sources: %d\n", length(unique_top_snps)))
if (length(unique_top_snps) > 0) {
  cat("SNPs:", paste(unique_top_snps, collapse = ", "), "\n")
}

if (length(unique_top_snps) >= 2) {
  cat("\n>> POSSIBLE MVMR: Multiple independent SNPs across sources\n")
  cat(">> Caveat: Cross-source instruments need independence verification\n")
} else {
  cat("\n>> CONFIRMED: MVMR INFEASIBLE\n")
  cat(">> Only", length(unique_top_snps), "unique independent SNP across all sources\n")
  cat(">> Manuscript limitation language fully justified\n")
}

cat("\n=== END OF STEP 23A-2 ===\n")
cat("Output: 06b_TGFB1_alternative_sources.csv\n")
