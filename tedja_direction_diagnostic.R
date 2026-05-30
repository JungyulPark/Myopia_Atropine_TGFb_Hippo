# ============================================================================
# Tedja Direction Diagnostic — Why 4/5 anchors are DISCORDANT
#
# Hypothesis: harmonise_data() is flipping alleles due to EAF mismatch between
#             Tedja (METAL output, lowercase alleles) and OpenGWAS eQTL data
#
# This script does SIDE-BY-SIDE comparison without harmonise_data:
#   For each instrument SNP:
#     1. eQTL: effect_allele, beta_exposure, eaf
#     2. Tedja: Allele1, Z, eaf (Freq1)
#     3. UKB outcome: effect_allele, beta_outcome, eaf
#   Check if alleles match across all three
#   Manually compute Wald ratio with explicit allele direction
# ============================================================================

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(ieugwasr)
})

# ============================================================================
# Locate Tedja file
# ============================================================================
candidate_paths <- c(
  file.path(Sys.getenv("USERPROFILE"), "Downloads/41588_2018_127_MOESM14_ESM.gz"),
  "C:/Projectbulid/Myopia/pathy/Day2_Replication/Tedja2018_Stage3_sumstats.txt",
  file.path(Sys.getenv("USERPROFILE"), "Downloads/Tedja2018_Stage3_sumstats.txt")
)
TEDJA_FILE <- NULL
for (p in candidate_paths) if (file.exists(p)) { TEDJA_FILE <- p; break }
if (is.null(TEDJA_FILE)) stop("Tedja file not found")
cat("Tedja file:", TEDJA_FILE, "\n\n")

# Read Tedja
is_gz <- grepl("\\.gz$", TEDJA_FILE)
con <- if (is_gz) gzfile(TEDJA_FILE) else TEDJA_FILE
tedja <- read.table(con, header = TRUE, sep = "", stringsAsFactors = FALSE)
cat("Tedja loaded:", nrow(tedja), "rows\n\n")

# ============================================================================
# Target SNPs (direct hits only — diagnose the discordance)
# ============================================================================
target_snps <- c(
  "rs56108400",  # RDH5
  "rs891376",    # CD55
  "rs71635166",  # CD55
  "rs1722846",   # CTNNB1
  "rs924816"     # FBN1
)

# ============================================================================
# Step 1: Tedja info per SNP
# ============================================================================
cat("===== Tedja 2018 info =====\n")
tedja_sub <- tedja[tedja$MarkerName %in% target_snps, ]
print(tedja_sub[, c("MarkerName", "Allele1", "Allele2", "Freq1", "Zscore", "P.value")])

# ============================================================================
# Step 2: Fetch each instrument SNP from eQTLGen separately
# ============================================================================
cat("\n===== eQTLGen instrument info =====\n")

anchor_map <- list(
  rs56108400 = "eqtl-a-ENSG00000135437",   # RDH5
  rs891376   = "eqtl-a-ENSG00000196352",   # CD55
  rs71635166 = "eqtl-a-ENSG00000196352",   # CD55
  rs1722846  = "eqtl-a-ENSG00000168036",   # CTNNB1
  rs924816   = "eqtl-a-ENSG00000166147"    # FBN1
)

eqtl_info <- list()
for (snp in target_snps) {
  eid <- anchor_map[[snp]]
  cat(sprintf("  Fetching %s from %s ... ", snp, eid))
  res <- tryCatch({
    associations(variants = snp, id = eid)
  }, error = function(e) NULL)

  if (is.null(res) || (is.data.frame(res) && nrow(res) == 0)) {
    cat("FAILED\n")
    next
  }
  cat("OK\n")
  eqtl_info[[snp]] <- res
}

# ============================================================================
# Step 3: Fetch UKB myopia outcome for each SNP
# ============================================================================
cat("\n===== UKB myopia outcome (ukb-b-6353) info =====\n")
ukb_info <- list()
for (snp in target_snps) {
  cat(sprintf("  Fetching %s from ukb-b-6353 ... ", snp))
  res <- tryCatch({
    associations(variants = snp, id = "ukb-b-6353")
  }, error = function(e) NULL)

  if (is.null(res) || (is.data.frame(res) && nrow(res) == 0)) {
    cat("FAILED\n")
    next
  }
  cat("OK\n")
  ukb_info[[snp]] <- res
}

# ============================================================================
# Step 4: Side-by-side comparison (raw, no harmonise)
# ============================================================================
cat("\n\n===== SIDE-BY-SIDE COMPARISON =====\n")
cat("Format: [source] effect_allele / other_allele | EAF | beta or Z | P\n\n")

for (snp in target_snps) {
  cat(sprintf("---- %s ----\n", snp))

  # Tedja
  t <- tedja[tedja$MarkerName == snp, ]
  if (nrow(t) > 0) {
    cat(sprintf("  [Tedja]    %s / %s | EAF=%.4f | Z=%+.3f | P=%.2e\n",
                t$Allele1, t$Allele2, t$Freq1, t$Zscore, t$P.value))
  } else {
    cat("  [Tedja]    NOT FOUND\n")
  }

  # eQTL
  e <- eqtl_info[[snp]]
  if (!is.null(e) && nrow(e) > 0) {
    cat(sprintf("  [eQTLGen]  %s / %s | EAF=%.4f | beta=%+.5f | SE=%.5f | P=%.2e\n",
                e$ea[1], e$nea[1], e$eaf[1], e$beta[1], e$se[1], e$p[1]))
  } else {
    cat("  [eQTLGen]  NOT FOUND\n")
  }

  # UKB
  u <- ukb_info[[snp]]
  if (!is.null(u) && nrow(u) > 0) {
    cat(sprintf("  [UKB]      %s / %s | EAF=%.4f | beta=%+.5f | SE=%.5f | P=%.2e\n",
                u$ea[1], u$nea[1], u$eaf[1], u$beta[1], u$se[1], u$p[1]))
  } else {
    cat("  [UKB]      NOT FOUND\n")
  }

  # Check allele consistency
  if (nrow(t) > 0 && !is.null(e) && nrow(e) > 0) {
    tedja_ea <- toupper(t$Allele1)
    eqtl_ea  <- toupper(e$ea[1])
    if (tedja_ea == eqtl_ea) {
      cat("  → ALLELE MATCH (Tedja effect = eQTL effect)\n")
    } else if (tedja_ea == toupper(e$nea[1])) {
      cat("  → ALLELE FLIP (Tedja effect = eQTL other)\n")
      cat("    Tedja Z should be NEGATED before MR\n")
    } else {
      cat("  → STRAND DIFFERENCE? Tedja=", tedja_ea, "vs eQTL=", eqtl_ea, "\n")
    }
  }

  # Compare EAF
  if (nrow(t) > 0 && !is.null(u) && nrow(u) > 0) {
    diff <- abs(t$Freq1 - u$eaf[1])
    if (diff < 0.05) {
      cat("  → EAF MATCH Tedja=", round(t$Freq1, 3), " UKB=", round(u$eaf[1], 3), "\n")
    } else if (abs(t$Freq1 - (1 - u$eaf[1])) < 0.05) {
      cat("  → EAF FLIP Tedja=", round(t$Freq1, 3),
          " UKB=", round(u$eaf[1], 3), " (suggests allele swap)\n")
    } else {
      cat("  → EAF MISMATCH Tedja=", round(t$Freq1, 3),
          " UKB=", round(u$eaf[1], 3), "\n")
    }
  }

  cat("\n")
}

# ============================================================================
# Step 5: Manual Wald ratio with explicit allele harmonization
# ============================================================================
cat("\n===== MANUAL Wald ratio (explicit allele check) =====\n")
cat("Method: Use eQTL effect allele as reference; flip Tedja Z if Allele1 ≠ eQTL EA\n\n")

z_to_beta <- function(z, maf, n) z / sqrt(2 * maf * (1 - maf) * n)
z_to_se   <- function(maf, n)    1 / sqrt(2 * maf * (1 - maf) * n)

cat(sprintf("%-12s %-7s %-15s %-15s %-15s %-15s\n",
            "SNP", "Gene", "β_eQTL(ref EA)", "β_Tedja(matched)", "Wald β", "P"))
cat(paste(rep("-", 90), collapse = ""), "\n")

manual_results <- list()
for (snp in target_snps) {
  t <- tedja[tedja$MarkerName == snp, ]
  e <- eqtl_info[[snp]]
  if (nrow(t) == 0 || is.null(e) || nrow(e) == 0) next

  tedja_a1 <- toupper(t$Allele1)
  eqtl_ea  <- toupper(e$ea[1])
  eqtl_oa  <- toupper(e$nea[1])

  # Decide if Tedja Z needs flipping
  if (tedja_a1 == eqtl_ea) {
    z_aligned <- t$Zscore
    note <- "match"
  } else if (tedja_a1 == eqtl_oa) {
    z_aligned <- -t$Zscore  # FLIP
    note <- "FLIPPED"
  } else {
    z_aligned <- NA
    note <- "strand?"
  }

  # Convert Z to beta in Tedja
  beta_t <- z_to_beta(z_aligned, t$Freq1, t$TotalSampleSize)
  se_t   <- z_to_se(t$Freq1, t$TotalSampleSize)

  # Wald ratio
  beta_mr <- beta_t / e$beta[1]
  se_mr   <- se_t  / abs(e$beta[1])
  z_mr    <- beta_mr / se_mr
  p_mr    <- 2 * pnorm(-abs(z_mr))

  gene <- switch(snp,
                 "rs56108400" = "RDH5",
                 "rs891376"   = "CD55",
                 "rs71635166" = "CD55",
                 "rs1722846"  = "CTNNB1",
                 "rs924816"   = "FBN1")

  cat(sprintf("%-12s %-7s %+15.5f %+15.5f %+15.5f %15.2e   [%s]\n",
              snp, gene, e$beta[1], beta_t, beta_mr, p_mr, note))

  manual_results[[snp]] <- list(
    gene = gene, beta_mr = beta_mr, se_mr = se_mr,
    pval = p_mr, note = note
  )
}

# ============================================================================
# Step 6: Direction check vs UKB Discovery (manual results)
# ============================================================================
cat("\n===== Direction check vs UKB Discovery (MANUAL) =====\n")
ukb_disc <- list(rs56108400 = +0.00888, rs891376 = -0.00284,
                 rs71635166 = -0.00284, rs1722846 = -0.00552,
                 rs924816 = +0.00747)

for (snp in names(manual_results)) {
  m <- manual_results[[snp]]
  u <- ukb_disc[[snp]]
  consistent <- sign(m$beta_mr) == sign(u)
  cat(sprintf("  %s (%s): UKB β=%+.5f ↔ Tedja β=%+.5f  [%s]\n",
              snp, m$gene, u, m$beta_mr,
              ifelse(consistent, "CONSISTENT ✓", "DISCORDANT ✗")))
}

cat("\n=================================================\n")
cat("If MANUAL results are CONSISTENT but v3 results were DISCORDANT,\n")
cat("then harmonise_data() was the problem. v4 fix needed.\n")
cat("=================================================\n")
