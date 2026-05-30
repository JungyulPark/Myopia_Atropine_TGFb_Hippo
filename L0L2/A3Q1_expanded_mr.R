#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# M-LIGHT Phase A3-Q1 - Expanded Mendelian Randomization
# =====================================================================
# Pre-specified post-hoc expansion of the original 8-gene a priori MR
# panel. Tests whether additional genes beyond TGFB1 show causal effects
# on human myopia, with strict pre-specified interpretation rules to
# prevent fishing.
#
# Pre-specified Analysis Plan (locked 2026-05-06)
# -----------------------------------------------
# Candidate sources (S1 union S2 union S3, deduplicated):
#   S1: GWAS Catalog myopia/refractive error/SE/axial length genes
#   S2: CTD myopia (D009216) high-confidence subset
#   S3: Scleral biology curated list (locked)
#
# Candidate handling:
#   - Previously tested 8-gene panel and 8-gene Hippo set retained in
#     master candidate table but EXCLUDED from new MR testing
#     denominator (multiple testing correction is applied separately).
#
# Multiple testing:
#   - Original 8-gene a priori panel: Bonferroni alpha = 0.05 / 8
#   - Expanded newly tested genes:    Bonferroni alpha = 0.05 / N_new
#
# Interpretation tiers:
#   T1 STRONG SECONDARY ANCHOR
#       Bonferroni-passing AND Steiger correct AND reverse MR null
#       AND CREAM directional consistency (both eyes)
#   T2 MR-supported, not colocalization-supported
#       MR pass but coloc PP.H4 < 0.5
#   T3 SUGGESTIVE
#       Nominal P < 0.05 but not Bonferroni
#       (excluded from abstract / main claims)
#   T4 GENETICALLY UNTESTED
#       No usable cis-eQTL instrument
#       (described as untested, NOT refuted)
#
# Outputs
# -------
#   36_expanded_mr_candidates.csv
#   37_expanded_mr_instrument_availability.csv
#   38_expanded_mr_results.csv
#   39_expanded_mr_validated_hits.csv
#   A3Q1_summary.txt
#
# Dependencies (install once if missing)
# --------------------------------------
#   install.packages(c("data.table", "dplyr", "remotes"))
#   remotes::install_github("MRCIEU/TwoSampleMR")
#   remotes::install_github("MRCIEU/ieugwasr")
#   install.packages("coloc")
#
# Author:  M-LIGHT pipeline
# Phase:   A3-Q1
# Locked:  2026-05-06
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(TwoSampleMR)
  library(ieugwasr)
})

Sys.setenv(OPENGWAS_JWT = "eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiJvcGhqeXBAbmF2ZXIuY29tIiwiaWF0IjoxNzc4MDM2OTA1LCJleHAiOjE3NzkyNDY1MDV9.UetSetzQHimMy88SsnGW2fhfD4csK97BvZojJ-qUP7q7NW4mesHiQFElPyRnkw7g8K_nkSLa2FVtpNMJWZxdV1YE5lwqgA6g2BeAttyP9oVHv50MtVYgESBjsmWf_FJO12EqL7UAquTT8eDjF8y9dXRthzP4RJSFo72OPzTNRdJjPgXoTo4dfvwf5GCqpE0IMaSFZjLcebuBpKdEfddMlTDfLDemvcD620H0-aweVd_V7LXHOgvaZRH6FrUP3jDI2GHnlSYqE3LD8g-TR3wNbbHGTiv9gNp0MZJflochSkJuFXxyQHBQVz9QH5kYlPN4S7o1WSqocJedNxRUh0i2oA")

# =====================================================================
# CONFIG
# =====================================================================

OUT_DIR  <- "C:/Projectbulid/Myopia/CP6_assembly/data"
CTD_PATH <- "C:/Projectbulid/Myopia/CP1/gene/CTD_D009216_genes_20260410051458.csv"
GWAS_CATALOG_PATH <- "C:/Projectbulid/Myopia/raw_data/GWAS_Catalog/gwas_catalog_myopia.tsv"
PREVIOUS_RESULTS_PATH <- "C:/Projectbulid/Myopia/CP3/results/8gene_panel_results.csv"

# eQTL exposure source and outcome
EXPOSURE_OUTCOME_LIST <- list(
  outcome_ukb       = "ukb-b-6353",      # UKB self-reported myopia
  outcome_cream_R   = "ukb-b-19994",     # CREAM R eye spherical power
  outcome_cream_L   = "ukb-b-7500",      # CREAM L eye spherical power
  exposure_eqtlgen  = "eqtl-a-"          # eQTLGen prefix
)

INSTRUMENT_P_PRIMARY <- 5e-8
INSTRUMENT_P_RELAXED <- 5e-6
CLUMP_R2 <- 0.001
CLUMP_KB <- 10000

# Previously tested genes - retained in candidate table, excluded from
# expanded testing denominator
EIGHT_GENE_PANEL <- c("TGFB1", "LATS2", "HIF1A", "COMT",
                      "CHRM3", "ADRA2A", "LOX", "VEGFA")
HIPPO_8GENE      <- c("LATS1", "LATS2", "YAP1", "WWTR1",
                      "TEAD1", "TEAD2", "TEAD3", "TEAD4")
PREVIOUSLY_TESTED <- unique(c(EIGHT_GENE_PANEL, HIPPO_8GENE))

# CTD inclusion criteria
CTD_MIN_REFCOUNT <- 5
CTD_TOP_DECILE   <- TRUE   # take top 10% by Inference Score in addition

# =====================================================================
# SOURCE 3 - SCLERAL BIOLOGY CURATED (LOCKED LIST)
# =====================================================================

S3_SCLERAL_BIOLOGY <- c(
  # ECM structural
  "COL1A1", "COL1A2", "COL2A1", "COL3A1", "COL4A1",
  "COL5A1", "COL5A2", "COL11A1", "COL18A1",
  "FBN1", "ELN", "LUM", "DCN", "BGN", "FN1", "SPARC", "POSTN",
  # ECM remodeling and cross-linking
  "MMP1", "MMP2", "MMP3", "MMP9", "MMP14",
  "TIMP1", "TIMP2", "TIMP3",
  "LOX", "LOXL1", "LOXL2", "PXDN", "PLOD1", "PLOD2", "SERPINH1",
  # TGFb superfamily and fibrosis
  "TGFB1", "TGFB2", "TGFB3", "TGFBR1", "TGFBR2", "TGFBI",
  "BMP2", "BMP4",
  "SMAD2", "SMAD3", "SMAD4", "SMAD7",
  "SERPINE1", "THBS1",
  # Growth factors
  "IGF1", "IGF2", "IGFBP3",
  "FGF2", "FGF7",
  "VEGFA", "VEGFB", "HGF",
  # Hypoxia / HIF
  "HIF1A", "EPAS1", "EGLN1",
  # Mechanotransduction / Hippo / integrin
  "YAP1", "WWTR1",
  "TEAD1", "TEAD2", "TEAD3", "TEAD4",
  "LATS1", "LATS2",
  "ITGA11", "ITGB1",
  # Myofibroblast phenotype
  "ACTA2",
  # ECM-Wnt-related
  "WNT5A", "CCN1", "CCN2", "LRP5"
)

cat(sprintf("[S3] Scleral biology list: %d genes\n", length(S3_SCLERAL_BIOLOGY)))

# =====================================================================
# HELPER FUNCTIONS
# =====================================================================

safe_log <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))
}

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)


# =====================================================================
# STEP 1 - BUILD CANDIDATE LIST FROM 3 SOURCES
# =====================================================================

safe_log("STEP 1: Building candidate list from 3 sources")

# ---- Source 1: GWAS Catalog ----
# Expected file: tab-separated download from
#   https://www.ebi.ac.uk/gwas/search/myopia
# (or refractive error / spherical equivalent / axial length)
# Required columns: REPORTED.GENE.S., MAPPED_GENE, P.VALUE, DISEASE.TRAIT
S1_GWAS <- character(0)
if (file.exists(GWAS_CATALOG_PATH)) {
  gwas <- tryCatch(
    fread(GWAS_CATALOG_PATH, sep = "\t", quote = "", fill = TRUE,
          encoding = "UTF-8"),
    error = function(e) {
      safe_log("WARN: GWAS Catalog read failed: %s", e$message); NULL
    }
  )
  if (!is.null(gwas) && nrow(gwas) > 0) {
    gwas[, P.VALUE := as.numeric(`P-VALUE`)]
    gwas <- gwas[P.VALUE < 5e-8 & !is.na(P.VALUE)]
    g_reported <- unique(unlist(strsplit(gwas$`REPORTED GENE(S)`,
                                          ",\\s*")))
    g_mapped   <- unique(unlist(strsplit(gwas$MAPPED_GENE,
                                          "[,;\\s\\-]+")))
    S1_GWAS <- unique(c(g_reported, g_mapped))
    S1_GWAS <- S1_GWAS[nchar(S1_GWAS) > 1 & !grepl("^[Nn][Aa]$", S1_GWAS)]
    S1_GWAS <- S1_GWAS[!grepl("^(intergenic|LOC[0-9]|MIR|LINC)", S1_GWAS)]
  }
}
safe_log("S1 GWAS Catalog: %d genes", length(S1_GWAS))

# ---- Source 2: CTD myopia genes ----
S2_CTD <- character(0)
if (file.exists(CTD_PATH)) {
  ctd <- fread(CTD_PATH)
  setnames(ctd, make.names(names(ctd)))
  # filter
  S2_direct  <- ctd[!is.na(Direct.Evidence) & Direct.Evidence != "",
                    Gene.Symbol]
  S2_refs    <- ctd[Reference.Count >= CTD_MIN_REFCOUNT, Gene.Symbol]
  if (CTD_TOP_DECILE) {
    score_thr <- quantile(ctd$Inference.Score,
                          0.90, na.rm = TRUE)
    S2_score <- ctd[Inference.Score >= score_thr &
                    !is.na(Inference.Score), Gene.Symbol]
  } else {
    S2_score <- character(0)
  }
  S2_CTD <- unique(c(S2_direct, S2_refs, S2_score))
}
safe_log("S2 CTD: %d genes (direct + refs>=%d + top-decile inference)",
         length(S2_CTD), CTD_MIN_REFCOUNT)

# ---- Source 3: scleral biology curated ----
S3 <- S3_SCLERAL_BIOLOGY
safe_log("S3 Scleral biology: %d genes", length(S3))

# ---- Union and dedupe ----
all_candidates <- unique(c(S1_GWAS, S2_CTD, S3))
all_candidates <- all_candidates[nchar(all_candidates) > 0]
safe_log("Union (deduplicated): %d candidate genes", length(all_candidates))

# ---- Build master candidate table ----
master_dt <- data.table(
  gene = all_candidates,
  in_S1_GWAS = all_candidates %in% S1_GWAS,
  in_S2_CTD  = all_candidates %in% S2_CTD,
  in_S3_scleral_curated = all_candidates %in% S3,
  previously_tested_8gene_panel = all_candidates %in% EIGHT_GENE_PANEL,
  previously_tested_hippo_8gene = all_candidates %in% HIPPO_8GENE
)
master_dt[, n_sources := in_S1_GWAS + in_S2_CTD + in_S3_scleral_curated]
master_dt[, in_expanded_testing :=
            !(previously_tested_8gene_panel |
              previously_tested_hippo_8gene)]

# ---- Output 36 ----
fwrite(master_dt, file.path(OUT_DIR, "36_expanded_mr_candidates.csv"))
safe_log("WRITE 36_expanded_mr_candidates.csv (%d rows)", nrow(master_dt))


# =====================================================================
# STEP 2 - INSTRUMENT AVAILABILITY CHECK (eQTLGen via OpenGWAS API)
# =====================================================================

safe_log("STEP 2: Instrument availability check via eQTLGen / OpenGWAS")
safe_log("    Note: this step queries OpenGWAS API (~10 q/min rate limit)")

# Build a static table of available eQTLGen ENSG IDs would be ideal.
# For practical purposes we attempt extract_instruments per gene by
# querying possible eQTL phenotype IDs. The cleanest path is to use
# a pre-built Ensembl-symbol mapping; if not available, the script
# tries OpenGWAS phenotype search.

# Approach: for each gene, try query with available_outcomes() filter
# OR pre-built map. We will construct the map at first call.

# Get all eQTLGen phenotype info (one-time, cached)
EQTL_CACHE <- file.path(OUT_DIR, "eqtlgen_phenotype_cache.csv")
if (!file.exists(EQTL_CACHE)) {
  safe_log("    Fetching eQTLGen phenotype catalog (one-time)...")
  ao <- available_outcomes()
  setDT(ao)
  ao_eqtl <- ao[grepl("^eqtl-a-", id)]
  fwrite(ao_eqtl, EQTL_CACHE)
  safe_log("    Cached %d eQTLGen phenotypes", nrow(ao_eqtl))
} else {
  ao_eqtl <- fread(EQTL_CACHE)
  safe_log("    Loaded cache: %d eQTLGen phenotypes", nrow(ao_eqtl))
}

ens_map_path <- file.path(OUT_DIR, "gene_to_ensg.csv")
ens_map <- data.table()
if (file.exists(ens_map_path)) ens_map <- fread(ens_map_path)

match_eqtl_id <- function(g) {
  ens <- ens_map[gene == g, ensg]
  if (length(ens) > 0 && !is.na(ens[1])) {
    eid <- paste0("eqtl-a-", ens[1])
    if (eid %in% ao_eqtl$id) return(eid)
  }
  return(NA_character_)
}

master_dt[, eqtl_id := vapply(gene, match_eqtl_id, character(1))]
safe_log("Genes with eQTL ID match: %d / %d",
         sum(!is.na(master_dt$eqtl_id)), nrow(master_dt))

# Try extract_instruments for each (only for genes in_expanded_testing
# OR previously tested for redocumentation)
test_genes <- master_dt[!is.na(eqtl_id)]

availability <- list()
for (i in seq_len(nrow(test_genes))) {
  g <- test_genes$gene[i]
  eid <- test_genes$eqtl_id[i]
  inst <- tryCatch(
    extract_instruments(outcomes = eid,
                        p1 = INSTRUMENT_P_PRIMARY,
                        clump = TRUE, r2 = CLUMP_R2,
                        kb = CLUMP_KB),
    error = function(e) NULL
  )
  threshold_used <- INSTRUMENT_P_PRIMARY
  if (is.null(inst) || nrow(inst) == 0) {
    inst <- tryCatch(
      extract_instruments(outcomes = eid,
                          p1 = INSTRUMENT_P_RELAXED,
                          clump = TRUE, r2 = CLUMP_R2,
                          kb = CLUMP_KB),
      error = function(e) NULL
    )
    threshold_used <- INSTRUMENT_P_RELAXED
    if (is.null(inst) || nrow(inst) == 0) threshold_used <- NA
  }

  availability[[g]] <- data.table(
    gene = g, eqtl_id = eid,
    n_instruments = if (is.null(inst)) 0 else nrow(inst),
    threshold_used = threshold_used,
    instrument_ok = (!is.null(inst) && nrow(inst) > 0)
  )
  if (i %% 10 == 0)
    safe_log("    instruments queried: %d / %d", i, nrow(test_genes))
}

avail_dt <- rbindlist(availability)
avail_dt <- merge(master_dt, avail_dt, by = c("gene", "eqtl_id"),
                  all.x = TRUE)
avail_dt[is.na(n_instruments), n_instruments := 0]
avail_dt[is.na(instrument_ok), instrument_ok := FALSE]

fwrite(avail_dt, file.path(OUT_DIR,
                            "37_expanded_mr_instrument_availability.csv"))
safe_log("WRITE 37_expanded_mr_instrument_availability.csv")

# Genes eligible for new MR
new_test <- avail_dt[in_expanded_testing == TRUE & instrument_ok == TRUE]
N_NEW <- nrow(new_test)
ALPHA_BONF_NEW <- 0.05 / max(N_NEW, 1)
safe_log("Genes eligible for NEW expanded MR: %d", N_NEW)
safe_log("Bonferroni alpha for expanded panel: %.5e", ALPHA_BONF_NEW)


# =====================================================================
# STEP 3 - RUN EXPANDED MR vs UKB MYOPIA
# =====================================================================

safe_log("STEP 3: Running MR for %d new candidates vs UKB ukb-b-6353",
         N_NEW)

mr_results <- list()
for (i in seq_len(N_NEW)) {
  g <- new_test$gene[i]
  eid <- new_test$eqtl_id[i]
  thr <- new_test$threshold_used[i]

  inst <- tryCatch(
    extract_instruments(outcomes = eid, p1 = thr,
                        clump = TRUE, r2 = CLUMP_R2,
                        kb = CLUMP_KB),
    error = function(e) NULL
  )
  if (is.null(inst) || nrow(inst) == 0) next

  out <- tryCatch(
    extract_outcome_data(snps = inst$SNP,
                         outcomes = EXPOSURE_OUTCOME_LIST$outcome_ukb),
    error = function(e) NULL
  )
  if (is.null(out) || nrow(out) == 0) next

  dat <- harmonise_data(exposure_dat = inst, outcome_dat = out)
  if (nrow(dat) == 0) next

  res <- mr(dat,
            method_list = if (nrow(dat) >= 2)
              c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
            else "mr_wald_ratio")

  # F-statistic for instrument strength
  Fstat <- mean((dat$beta.exposure / dat$se.exposure)^2,
                na.rm = TRUE)

  # Steiger directionality
  steiger_p <- NA
  steiger_correct <- NA
  steiger_try <- tryCatch(
    directionality_test(dat),
    error = function(e) NULL
  )
  if (!is.null(steiger_try) && nrow(steiger_try) > 0) {
    steiger_p <- steiger_try$steiger_pval[1]
    steiger_correct <- steiger_try$correct_causal_direction[1]
  }

  primary <- res[res$method %in%
                  c("Inverse variance weighted", "Wald ratio"), ][1, ]

  mr_results[[g]] <- data.table(
    gene = g,
    eqtl_id = eid,
    n_snps = primary$nsnp,
    method = primary$method,
    F_statistic = Fstat,
    beta = primary$b,
    se = primary$se,
    pval = primary$pval,
    bonferroni_alpha = ALPHA_BONF_NEW,
    bonferroni_pass = (primary$pval < ALPHA_BONF_NEW),
    steiger_pval = steiger_p,
    steiger_correct = steiger_correct
  )

  if (i %% 5 == 0)
    safe_log("    MR completed: %d / %d", i, N_NEW)

  Sys.sleep(0.2)  # be polite to API
}

mr_dt <- rbindlist(mr_results, fill = TRUE)
fwrite(mr_dt, file.path(OUT_DIR, "38_expanded_mr_results.csv"))
safe_log("WRITE 38_expanded_mr_results.csv (%d rows)", nrow(mr_dt))


# =====================================================================
# STEP 4 - VALIDATE BONFERRONI-PASSING GENES
# =====================================================================

safe_log("STEP 4: Validating Bonferroni-passing genes")

bonf_pass <- mr_dt[bonferroni_pass == TRUE]
if (nrow(bonf_pass) == 0) {
  safe_log("No Bonferroni-passing genes in expanded panel.")
} else {
  safe_log("Bonferroni-passing genes (%d): %s",
           nrow(bonf_pass),
           paste(bonf_pass$gene, collapse = ", "))
}

validated <- list()
for (i in seq_len(nrow(bonf_pass))) {
  g <- bonf_pass$gene[i]
  eid <- bonf_pass$eqtl_id[i]
  thr <- avail_dt[gene == g, threshold_used][1]

  inst <- extract_instruments(outcomes = eid, p1 = thr,
                              clump = TRUE, r2 = CLUMP_R2,
                              kb = CLUMP_KB)

  # CREAM R eye
  out_R <- tryCatch(
    extract_outcome_data(snps = inst$SNP,
                         outcomes = EXPOSURE_OUTCOME_LIST$outcome_cream_R),
    error = function(e) NULL
  )
  cream_R_beta <- NA; cream_R_p <- NA
  if (!is.null(out_R) && nrow(out_R) > 0) {
    dat_R <- harmonise_data(inst, out_R)
    if (nrow(dat_R) > 0) {
      r_R <- mr(dat_R, method_list =
                  if (nrow(dat_R) >= 2) "mr_ivw"
                  else "mr_wald_ratio")[1, ]
      cream_R_beta <- r_R$b; cream_R_p <- r_R$pval
    }
  }

  # CREAM L eye
  out_L <- tryCatch(
    extract_outcome_data(snps = inst$SNP,
                         outcomes = EXPOSURE_OUTCOME_LIST$outcome_cream_L),
    error = function(e) NULL
  )
  cream_L_beta <- NA; cream_L_p <- NA
  if (!is.null(out_L) && nrow(out_L) > 0) {
    dat_L <- harmonise_data(inst, out_L)
    if (nrow(dat_L) > 0) {
      r_L <- mr(dat_L, method_list =
                  if (nrow(dat_L) >= 2) "mr_ivw"
                  else "mr_wald_ratio")[1, ]
      cream_L_beta <- r_L$b; cream_L_p <- r_L$pval
    }
  }

  # Reverse MR
  rev_p <- NA
  rev_try <- tryCatch({
    out_inst <- extract_instruments(outcomes =
                  EXPOSURE_OUTCOME_LIST$outcome_ukb,
                  p1 = 5e-8, clump = TRUE,
                  r2 = CLUMP_R2, kb = CLUMP_KB)
    if (!is.null(out_inst) && nrow(out_inst) > 0) {
      out_g <- extract_outcome_data(snps = out_inst$SNP, outcomes = eid)
      dat_rev <- harmonise_data(out_inst, out_g)
      if (nrow(dat_rev) > 0) {
        rev_res <- mr(dat_rev,
                      method_list = if (nrow(dat_rev) >= 2)
                        "mr_ivw" else "mr_wald_ratio")
        return(rev_res$pval[1])
      }
    }
    NA
  }, error = function(e) NA)
  rev_p <- rev_try

  # Directional consistency check
  ukb_beta_sign <- sign(bonf_pass$beta[i])
  cream_R_sign <- if (!is.na(cream_R_beta)) sign(cream_R_beta) else NA
  cream_L_sign <- if (!is.na(cream_L_beta)) sign(cream_L_beta) else NA
  cream_consistent <- (!is.na(cream_R_sign) && !is.na(cream_L_sign) &&
                        cream_R_sign == cream_L_sign &&
                        cream_R_sign == -ukb_beta_sign)

  validated[[g]] <- data.table(
    gene = g,
    bonferroni_pass = TRUE,
    steiger_correct = bonf_pass$steiger_correct[i],
    reverse_mr_pval = rev_p,
    reverse_mr_null = (is.na(rev_p) || rev_p > 0.05),
    cream_R_beta = cream_R_beta, cream_R_pval = cream_R_p,
    cream_L_beta = cream_L_beta, cream_L_pval = cream_L_p,
    cream_directional_consistency = cream_consistent,
    tier_T1_strong_secondary =
      (bonf_pass$bonferroni_pass[i] &&
       isTRUE(bonf_pass$steiger_correct[i]) &&
       (is.na(rev_p) || rev_p > 0.05) &&
       cream_consistent)
  )
}

if (length(validated) > 0) {
  validated_dt <- rbindlist(validated, fill = TRUE)
  fwrite(validated_dt,
         file.path(OUT_DIR, "39_expanded_mr_validated_hits.csv"))
  safe_log("WRITE 39_expanded_mr_validated_hits.csv (%d rows)",
           nrow(validated_dt))
} else {
  validated_dt <- data.table()
}


# =====================================================================
# SUMMARY (paste this back to the chat)
# =====================================================================

summary_path <- file.path(OUT_DIR, "A3Q1_summary.txt")
sink(summary_path)
cat("M-LIGHT Phase A3-Q1 - Expanded MR summary\n")
cat(strrep("=", 60), "\n", sep = "")
cat(sprintf("Date: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
cat(sprintf("Pre-specified rules: LOCKED 2026-05-06\n\n"))

cat(sprintf("Candidate sources (after deduplication): %d genes\n",
             nrow(master_dt)))
cat(sprintf("  S1 GWAS Catalog:        %d\n", sum(master_dt$in_S1_GWAS)))
cat(sprintf("  S2 CTD high-confidence: %d\n", sum(master_dt$in_S2_CTD)))
cat(sprintf("  S3 Scleral curated:     %d\n",
            sum(master_dt$in_S3_scleral_curated)))
cat(sprintf("  Previously tested:      %d\n",
            sum(master_dt$previously_tested_8gene_panel |
                master_dt$previously_tested_hippo_8gene)))
cat(sprintf("  In expanded testing:    %d\n\n",
            sum(master_dt$in_expanded_testing)))

cat(sprintf("Instrument availability (expanded subset):\n"))
cat(sprintf("  Eligible candidates:    %d\n",
            sum(master_dt$in_expanded_testing)))
cat(sprintf("  With usable instrument: %d\n", N_NEW))
cat(sprintf("  Bonferroni alpha:       %.5e\n\n", ALPHA_BONF_NEW))

cat("MR results (expanded panel):\n")
cat(sprintf("  Genes tested:           %d\n", nrow(mr_dt)))
cat(sprintf("  Bonferroni-passing:     %d\n", sum(mr_dt$bonferroni_pass,
                                                    na.rm = TRUE)))
cat(sprintf("  Nominal P<0.05 only:    %d\n",
            sum(mr_dt$pval < 0.05 &
                  !mr_dt$bonferroni_pass, na.rm = TRUE)))

if (nrow(mr_dt) > 0) {
  top <- mr_dt[order(pval)][1:min(10, nrow(mr_dt))]
  cat("\nTop 10 by P-value:\n")
  for (i in seq_len(nrow(top))) {
    cat(sprintf("  %-10s n_snps=%d  beta=%.4f  P=%.2e  bonf=%s\n",
                top$gene[i], top$n_snps[i], top$beta[i],
                top$pval[i],
                if (isTRUE(top$bonferroni_pass[i])) "PASS" else "fail"))
  }
}

cat("\n=== TIER T1 (STRONG SECONDARY ANCHORS) ===\n")
if (nrow(validated_dt) > 0) {
  t1 <- validated_dt[tier_T1_strong_secondary == TRUE]
  if (nrow(t1) > 0) {
    cat(sprintf("Strong secondary anchors: %d\n", nrow(t1)))
    for (i in seq_len(nrow(t1))) {
      cat(sprintf("  %s\n", t1$gene[i]))
      cat(sprintf("    Steiger: correct=%s\n",
                  t1$steiger_correct[i]))
      cat(sprintf("    Reverse MR P: %.4f\n",
                  t1$reverse_mr_pval[i]))
      cat(sprintf("    CREAM R: beta=%.4f P=%.2e\n",
                  t1$cream_R_beta[i], t1$cream_R_pval[i]))
      cat(sprintf("    CREAM L: beta=%.4f P=%.2e\n",
                  t1$cream_L_beta[i], t1$cream_L_pval[i]))
      cat(sprintf("    Directional consistency: %s\n",
                  t1$cream_directional_consistency[i]))
    }
  } else {
    cat("None.\n")
  }
} else {
  cat("None (no Bonferroni-passing genes in expanded panel).\n")
}

cat("\n=== DECISION (pre-specified) ===\n")
cat("If T1 anchors found AND biologically plausible:\n")
cat("  Title revision: 'TGFB1 and [X] as causally protective nodes'\n")
cat("If TGFB1 alone strong; secondaries suggestive only:\n")
cat("  Keep Option D framing; suggestive listed in Discussion\n")
cat("If no T1 secondaries:\n")
cat("  Keep Option D framing; TGFB1 as sole validated anchor\n")

cat("\nOutputs in:", OUT_DIR, "\n")
cat("  36_expanded_mr_candidates.csv\n")
cat("  37_expanded_mr_instrument_availability.csv\n")
cat("  38_expanded_mr_results.csv\n")
cat("  39_expanded_mr_validated_hits.csv\n")
cat("  A3Q1_summary.txt\n")

sink()

safe_log("DONE - paste A3Q1_summary.txt back to chat for review")
