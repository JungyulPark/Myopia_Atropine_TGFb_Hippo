# ============================================================================
# M-LIGHT — Tedja 2018 CREAM True Replication MR (v2 fixed)
#
# Fix from v1: data.table::fread cannot handle multi-whitespace METAL format
#              → Use read.table(sep="") which handles any whitespace
#
# Goal: True independent replication of 5-anchor MR via Tedja 2018 NatGenet
#       Stage 3 meta-analysis (CREAM + 23andMe, N=160,420)
#       — Independent of UKB Discovery
#
# Method:
#   1. Read Tedja Supplementary Data 3 (Z-score scale meta-analysis)
#   2. Lookup 11 instrument SNPs directly
#   3. For missing SNPs: LD proxy via LDLink API (r² > 0.8)
#   4. Harmonize alleles (Tedja uses METAL Allele1=effect)
#   5. Wald ratio MR per SNP, IVW aggregation for multi-SNP genes
#   6. Output paste-ready Figure 2 R code
#
# Input file:
#   Tedja2018_Stage3_sumstats.txt (decompressed from 41588_2018_127_MOESM14_ESM.gz)
#   Format: METAL output, whitespace-separated, 16 columns, 175,128 SNPs
#   Columns: MarkerName Allele1 Allele2 Freq1 FreqSE MinFreq MaxFreq Weight
#            Zscore P-value Direction HetISq HetChiSq HetDf HetPVal TotalSampleSize
# ============================================================================

# --- Setup -------------------------------------------------------------------
options(stringsAsFactors = FALSE)

required_pkgs <- c("TwoSampleMR", "ieugwasr", "dplyr")
optional_pkgs <- c("LDlinkR")  # only needed for LD proxy
missing_req <- required_pkgs[!sapply(required_pkgs, requireNamespace, quietly = TRUE)]
if (length(missing_req) > 0) {
  cat("Missing required packages:", paste(missing_req, collapse = ", "), "\n")
  cat("Install via:\n")
  cat("  remotes::install_github('MRCIEU/TwoSampleMR')\n")
  cat("  remotes::install_github('MRCIEU/ieugwasr')\n")
  stop("Install missing packages first.")
}
suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(ieugwasr)
  library(dplyr)
})

HAS_LDLINK <- requireNamespace("LDlinkR", quietly = TRUE)
if (HAS_LDLINK) library(LDlinkR)

LDLINK_TOKEN <- Sys.getenv("LDLINK_TOKEN")
USE_LD_PROXY <- HAS_LDLINK && nchar(LDLINK_TOKEN) > 0

# --- Configuration -----------------------------------------------------------
PROJECT_ROOT <- "C:/Projectbulid/Myopia"

# Auto-search Tedja file in common locations (decompressed .txt or compressed .gz)
candidate_paths <- c(
  # Decompressed locations
  file.path(PROJECT_ROOT, "CP6_assembly/PathY/Day2_Replication/Tedja2018_Stage3_sumstats.txt"),
  file.path(PROJECT_ROOT, "Tedja2018_Stage3_sumstats.txt"),
  file.path(PROJECT_ROOT, "Tedja2018_Supplementary_Data_3.txt"),
  file.path(PROJECT_ROOT, "Supplementary_Data_3.txt"),
  # Compressed locations (gz, will be read via gzfile)
  file.path(PROJECT_ROOT, "41588_2018_127_MOESM14_ESM.gz"),
  file.path(PROJECT_ROOT, "CP6_assembly/PathY/Day2_Replication/41588_2018_127_MOESM14_ESM.gz"),
  # Windows Downloads folder (common)
  file.path(Sys.getenv("USERPROFILE"), "Downloads/41588_2018_127_MOESM14_ESM.gz"),
  file.path(Sys.getenv("USERPROFILE"), "Downloads/Tedja2018_Stage3_sumstats.txt"),
  file.path(Sys.getenv("USERPROFILE"), "Downloads/Supplementary_Data_3.txt"),
  # Desktop
  file.path(Sys.getenv("USERPROFILE"), "Desktop/41588_2018_127_MOESM14_ESM.gz"),
  file.path(Sys.getenv("USERPROFILE"), "Desktop/Tedja2018_Stage3_sumstats.txt")
)

TEDJA_FILE <- NULL
for (p in candidate_paths) {
  if (file.exists(p)) {
    TEDJA_FILE <- p
    cat("Found Tedja file at:", p, "\n")
    break
  }
}

if (is.null(TEDJA_FILE)) {
  cat("\n\n[!] Tedja file not found in standard locations.\n")
  cat("Searched:\n")
  for (p in candidate_paths) cat("  -", p, "\n")
  cat("\nPlease specify the exact file path:\n")
  cat("  TEDJA_FILE <- \"YOUR/PATH/HERE\"\n")
  cat("Then re-source this script.\n")
  stop("File not found.")
}

OUT_CSV <- file.path(PROJECT_ROOT,
                     "pathy/Stage2_Assets/Tedja_5anchor_MR_for_Figure2.csv")
dir.create(dirname(OUT_CSV), recursive = TRUE, showWarnings = FALSE)

cat("====================================================\n")
cat("M-LIGHT Tedja 2018 CREAM True Replication (v2)\n")
cat("LDLink proxy enabled:", USE_LD_PROXY, "\n")
cat("====================================================\n\n")

# --- Step 1: Read Tedja file (FIX: use read.table for METAL format) ---------
cat("Step 1: Reading Tedja 2018 supplementary data...\n")
# (File existence already validated during auto-search)

# Read file (handles both .txt and .gz automatically)
is_gz <- grepl("\\.gz$", TEDJA_FILE, ignore.case = TRUE)
if (is_gz) {
  cat("  Reading compressed .gz file...\n")
  con <- gzfile(TEDJA_FILE)
  tedja <- read.table(con, header = TRUE, sep = "",
                      stringsAsFactors = FALSE, comment.char = "")
  # gzfile is auto-closed by read.table
} else {
  cat("  Reading uncompressed text file...\n")
  tedja <- read.table(TEDJA_FILE, header = TRUE, sep = "",
                      stringsAsFactors = FALSE, comment.char = "")
}

cat(sprintf("  Loaded %d rows × %d cols\n", nrow(tedja), ncol(tedja)))
cat("  Columns:", paste(colnames(tedja), collapse = ", "), "\n")
cat("  First row:\n"); print(tedja[1, ])
cat("\n")

# Standardize column names (case-insensitive lookup)
col_map <- list(
  snp = c("MarkerName", "SNP", "rsid"),
  a1  = c("Allele1", "EA", "A1"),
  a2  = c("Allele2", "OA", "A2"),
  freq = c("Freq1", "EAF", "AF"),
  z   = c("Zscore", "Z"),
  p   = c("P-value", "P", "Pval", "P.value"),
  n   = c("TotalSampleSize", "N")
)
resolve <- function(candidates) intersect(candidates, colnames(tedja))[1]
SNP_COL  <- resolve(col_map$snp)
A1_COL   <- resolve(col_map$a1)
A2_COL   <- resolve(col_map$a2)
FREQ_COL <- resolve(col_map$freq)
Z_COL    <- resolve(col_map$z)
P_COL    <- resolve(col_map$p)
N_COL    <- resolve(col_map$n)

if (is.na(SNP_COL)) stop("Cannot find SNP column. Check Tedja file.")
cat(sprintf("  Resolved: SNP=%s, A1=%s, A2=%s, Freq=%s, Z=%s, P=%s, N=%s\n",
            SNP_COL, A1_COL, A2_COL, FREQ_COL, Z_COL, P_COL, N_COL))

# --- Step 2: 5 anchors + eQTL instruments -----------------------------------
cat("\nStep 2: Fetching eQTL instruments for 5 anchors...\n")

anchors <- data.frame(
  gene    = c("RDH5", "CD55", "TGFB1", "CTNNB1", "FBN1"),
  tier    = c("A", "A", "B", "B", "B"),
  eqtl_id = c("eqtl-a-ENSG00000135437",
              "eqtl-a-ENSG00000196352",
              "eqtl-a-ENSG00000105329",
              "eqtl-a-ENSG00000168036",
              "eqtl-a-ENSG00000166147")
)

all_exposures <- list()
for (i in seq_len(nrow(anchors))) {
  gene <- anchors$gene[i]
  e_id <- anchors$eqtl_id[i]
  cat(sprintf("  [%s] fetching ... ", gene))
  exp_dat <- tryCatch({
    extract_instruments(outcomes = e_id, p1 = 5e-8,
                        clump = TRUE, r2 = 0.001, kb = 10000)
  }, error = function(e) {
    tryCatch(extract_instruments(outcomes = e_id, p1 = 5e-6,
                                 clump = TRUE, r2 = 0.001, kb = 10000),
             error = function(e2) NULL)
  })
  if (is.null(exp_dat) || nrow(exp_dat) == 0) {
    cat("FAILED\n"); next
  }
  exp_dat$exposure <- gene
  cat(sprintf("OK (%d SNPs)\n", nrow(exp_dat)))
  all_exposures[[gene]] <- exp_dat
}

# --- Step 3: Lookup in Tedja --------------------------------------------------
cat("\nStep 3: Looking up SNPs in Tedja...\n")

# Combined target SNP list
all_target_snps <- unique(unlist(lapply(all_exposures, function(d) d$SNP)))
cat(sprintf("  Total target SNPs: %d\n", length(all_target_snps)))

# Direct hits
tedja_hits <- tedja[tedja[[SNP_COL]] %in% all_target_snps, ]
cat(sprintf("  Direct hits in Tedja: %d / %d\n",
            nrow(tedja_hits), length(all_target_snps)))

missing_snps <- setdiff(all_target_snps, tedja_hits[[SNP_COL]])
cat(sprintf("  Missing (need LD proxy): %d\n", length(missing_snps)))
if (length(missing_snps) > 0) {
  cat("  Missing SNPs:", paste(missing_snps, collapse = ", "), "\n")
}

# --- Step 4: LD proxy search (if available) ---------------------------------
proxy_map <- list()  # named: original_SNP -> list(proxy_snp, r2, alignment)

if (USE_LD_PROXY && length(missing_snps) > 0) {
  cat("\nStep 4: LD proxy search via LDLink...\n")
  for (snp in missing_snps) {
    cat(sprintf("  Proxying %s ... ", snp))
    proxies <- tryCatch({
      LDproxy(snp = snp, pop = "EUR", r2d = "r2",
              token = LDLINK_TOKEN, genome_build = "grch37")
    }, error = function(e) {
      cat("LDLink error:", conditionMessage(e), "\n"); NULL
    })

    if (is.null(proxies) || !is.data.frame(proxies)) {
      cat("FAILED\n"); next
    }

    # Filter r2 > 0.8, in Tedja
    proxies$RS_Number <- as.character(proxies$RS_Number)
    proxies <- proxies[proxies$R2 > 0.8 &
                       proxies$RS_Number %in% tedja[[SNP_COL]] &
                       proxies$RS_Number != snp, ]
    proxies <- proxies[order(-proxies$R2), ]

    if (nrow(proxies) == 0) {
      cat("NO proxy found in Tedja with r2>0.8\n"); next
    }

    best <- proxies[1, ]
    cat(sprintf("found %s (r2=%.3f)\n", best$RS_Number, best$R2))
    proxy_map[[snp]] <- list(proxy = best$RS_Number, r2 = best$R2,
                              correlation = best$Correlated_Alleles)

    # Add proxy row to tedja_hits with original SNP renamed
    proxy_row <- tedja[tedja[[SNP_COL]] == best$RS_Number, ]
    if (nrow(proxy_row) > 0) {
      proxy_row$original_SNP <- snp
      proxy_row$proxy_r2 <- best$R2
      tedja_hits <- dplyr::bind_rows(tedja_hits, proxy_row)
    }
  }
} else if (length(missing_snps) > 0) {
  cat("\nStep 4: LD proxy SKIPPED (LDLink not available or no token)\n")
  cat("  To enable: install.packages('LDlinkR'); Sys.setenv(LDLINK_TOKEN='...')\n")
}

# --- Step 5: MR per anchor ---------------------------------------------------
cat("\nStep 5: MR analysis per anchor...\n")

# For Z-score outcome:
# β_outcome (per-allele) ≈ Z / sqrt(2 × MAF × (1-MAF) × N)
# SE_outcome ≈ 1 / sqrt(2 × MAF × (1-MAF) × N)
# Wald ratio: β_MR = β_outcome / β_exposure
#             SE_MR = SE_outcome / |β_exposure|

z_to_beta <- function(z, maf, n) {
  if (is.na(maf) || is.na(n) || maf <= 0 || maf >= 1 || n <= 0) return(NA)
  z / sqrt(2 * maf * (1 - maf) * n)
}
z_to_se <- function(maf, n) {
  if (is.na(maf) || is.na(n) || maf <= 0 || maf >= 1 || n <= 0) return(NA)
  1 / sqrt(2 * maf * (1 - maf) * n)
}

all_results <- list()

for (gene in names(all_exposures)) {
  exp_dat <- all_exposures[[gene]]
  cat(sprintf("\n  [%s] %d instruments\n", gene, nrow(exp_dat)))

  # Match each instrument SNP to Tedja row (direct or via proxy)
  matched_rows <- list()
  for (j in seq_len(nrow(exp_dat))) {
    snp <- exp_dat$SNP[j]

    # Direct hit?
    direct <- tedja_hits[tedja_hits[[SNP_COL]] == snp &
                         !("original_SNP" %in% colnames(tedja_hits) |
                            (is.na(tedja_hits$original_SNP)
                             %||% (length(tedja_hits$original_SNP) == 0))), ]
    if (is.null(direct) || nrow(direct) == 0) {
      direct <- tedja_hits[tedja_hits[[SNP_COL]] == snp, ]
    }

    if (nrow(direct) > 0) {
      r <- direct[1, ]
      matched_rows[[snp]] <- list(
        snp = snp, source = "direct",
        a1 = r[[A1_COL]], a2 = r[[A2_COL]],
        freq = as.numeric(r[[FREQ_COL]]),
        z = as.numeric(r[[Z_COL]]),
        p = as.numeric(r[[P_COL]]),
        n = as.numeric(r[[N_COL]])
      )
    } else if (!is.null(proxy_map[[snp]])) {
      p_snp <- proxy_map[[snp]]$proxy
      r <- tedja_hits[tedja_hits[[SNP_COL]] == p_snp, ][1, ]
      matched_rows[[snp]] <- list(
        snp = snp, source = sprintf("proxy:%s(r2=%.2f)", p_snp,
                                     proxy_map[[snp]]$r2),
        a1 = r[[A1_COL]], a2 = r[[A2_COL]],
        freq = as.numeric(r[[FREQ_COL]]),
        z = as.numeric(r[[Z_COL]]),
        p = as.numeric(r[[P_COL]]),
        n = as.numeric(r[[N_COL]])
      )
    }
  }

  if (length(matched_rows) == 0) {
    cat("    No matches in Tedja. Skipping.\n")
    next
  }

  # Build outcome dataframe for TwoSampleMR
  out_df <- data.frame(
    SNP = sapply(matched_rows, function(x) x$snp),
    effect_allele.outcome = toupper(sapply(matched_rows, function(x) x$a1)),
    other_allele.outcome  = toupper(sapply(matched_rows, function(x) x$a2)),
    eaf.outcome = sapply(matched_rows, function(x) x$freq),
    pval.outcome = sapply(matched_rows, function(x) x$p),
    samplesize.outcome = sapply(matched_rows, function(x) x$n),
    stringsAsFactors = FALSE
  )
  # Compute beta/se from Z + MAF + N
  out_df$beta.outcome <- mapply(z_to_beta,
                                 sapply(matched_rows, function(x) x$z),
                                 out_df$eaf.outcome,
                                 out_df$samplesize.outcome)
  out_df$se.outcome <- mapply(z_to_se,
                              out_df$eaf.outcome,
                              out_df$samplesize.outcome)
  out_df$outcome <- "Tedja2018_CREAM"
  out_df$id.outcome <- "Tedja2018_Stage3"
  out_df$mr_keep.outcome <- TRUE

  cat(sprintf("    Matched: %d SNPs\n", nrow(out_df)))
  for (k in seq_along(matched_rows)) {
    cat(sprintf("      %s [%s] Z=%+.3f P=%.2e\n",
                matched_rows[[k]]$snp, matched_rows[[k]]$source,
                matched_rows[[k]]$z, matched_rows[[k]]$p))
  }

  # Harmonise with exposure
  dat <- harmonise_data(exp_dat, out_df, action = 2)
  n_keep <- sum(dat$mr_keep)
  cat(sprintf("    After harmonization: %d SNPs\n", n_keep))
  if (n_keep == 0) next

  # MR
  method <- if (n_keep == 1) "mr_wald_ratio" else "mr_ivw"
  res <- mr(dat, method_list = method)
  if (nrow(res) == 0) next

  ci_lo <- res$b - 1.96 * res$se
  ci_hi <- res$b + 1.96 * res$se

  cat(sprintf("    RESULT: β=%+.5f (%+.5f, %+.5f), P=%.2e, n_SNP=%d [%s]\n",
              res$b, ci_lo, ci_hi, res$pval, res$nsnp, res$method))

  all_results[[gene]] <- data.frame(
    gene = gene, outcome = "Tedja2018_CREAM", n_snp = res$nsnp,
    beta = res$b, se = res$se,
    ci_lo = ci_lo, ci_hi = ci_hi,
    pval = res$pval, method = res$method,
    stringsAsFactors = FALSE
  )
}

# --- Step 6: Direction consistency vs UKB Discovery -------------------------
cat("\n\n====================================================\n")
cat("Direction consistency vs UKB Discovery\n")
cat("(Both continuous Spherical Equivalent → expected CONSISTENT)\n")
cat("====================================================\n")

ukb_discovery <- list(
  RDH5   = +0.00888,
  CD55   = -0.00284,
  TGFB1  = -0.02710,
  CTNNB1 = -0.00552,
  FBN1   = +0.00747
)

for (gene in names(ukb_discovery)) {
  if (!is.null(all_results[[gene]])) {
    ukb_b <- ukb_discovery[[gene]]
    tj_b  <- all_results[[gene]]$beta
    tj_p  <- all_results[[gene]]$pval
    consistent <- sign(ukb_b) == sign(tj_b)
    cat(sprintf("  %-7s UKB \u03b2=%+.5f \u2194 Tedja \u03b2=%+.5f (P=%.2e) [%s]\n",
                gene, ukb_b, tj_b, tj_p,
                ifelse(consistent, "CONSISTENT", "DISCORDANT")))
  } else {
    cat(sprintf("  %-7s UKB \u03b2=%+.5f \u2194 Tedja: NOT COMPUTED\n",
                gene, ukb_discovery[[gene]]))
  }
}

# --- Step 7: Save + paste-ready output --------------------------------------
if (length(all_results) > 0) {
  final <- do.call(rbind, all_results)
  write.csv(final, OUT_CSV, row.names = FALSE)
  cat(sprintf("\nSaved: %s (%d rows)\n", OUT_CSV, nrow(final)))
}

cat("\n\n========== PASTE INTO Figure 2 R code ==========\n\n")

gene_order <- c("RDH5", "CD55", "TGFB1", "CTNNB1", "FBN1")
nsnp_order <- c(2, 5, 1, 3, 1)

cat("# Panel B: Tedja 2018 CREAM true independent replication\n")
cat("# Source: Tedja et al. NatGenet 2018; N=160,420 (CREAM + 23andMe)\n")
cat("# Effect scale: per-allele \u0394 standardized SphE (from Z-score conversion)\n")
cat("tedja_data <- data.frame(\n")
cat("  gene  = c('RDH5', 'CD55', 'TGFB1', 'CTNNB1', 'FBN1'),\n")
cat("  tier  = c('A', 'A', 'B', 'B', 'B'),\n")

nsnps  <- integer(5)
betas  <- lowers <- uppers <- numeric(5)
pvals  <- character(5)
for (j in seq_along(gene_order)) {
  g <- gene_order[j]
  if (!is.null(all_results[[g]])) {
    nsnps[j]  <- all_results[[g]]$n_snp
    betas[j]  <- all_results[[g]]$beta
    lowers[j] <- all_results[[g]]$ci_lo
    uppers[j] <- all_results[[g]]$ci_hi
    pvals[j]  <- formatC(all_results[[g]]$pval, format = "e", digits = 1)
  } else {
    nsnps[j]  <- NA
    betas[j]  <- NA; lowers[j] <- NA; uppers[j] <- NA
    pvals[j]  <- "NA"
  }
}

cat("  nSNP  = c(", paste(nsnps, collapse = ", "), "),\n", sep = "")
cat("  beta  = c(", paste(sprintf("%+.5f", betas), collapse = ", "), "),\n", sep = "")
cat("  lower = c(", paste(sprintf("%+.5f", lowers), collapse = ", "), "),\n", sep = "")
cat("  upper = c(", paste(sprintf("%+.5f", uppers), collapse = ", "), "),\n", sep = "")
cat("  pval  = c(", paste(sprintf("'%s'", pvals), collapse = ", "), "),\n", sep = "")
cat("  stringsAsFactors = FALSE\n)\n\n")

cat("=================================================\n")
cat("Done.\n")
if (USE_LD_PROXY) {
  cat("LD proxy used:", length(proxy_map), "SNPs substituted\n")
  for (s in names(proxy_map)) {
    cat(sprintf("  %s \u2192 %s (r2=%.3f)\n",
                s, proxy_map[[s]]$proxy, proxy_map[[s]]$r2))
  }
} else if (length(missing_snps) > 0) {
  cat("Note: LD proxy NOT used. Missing SNPs may have reduced power.\n")
}
cat("=================================================\n")

# Helper for null coalesce
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
