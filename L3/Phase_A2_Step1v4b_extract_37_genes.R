#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# M-LIGHT Phase A2 - Step 1 v4b: Extract 37 target genes
# =====================================================================
# After Step 1 v4a downloaded 11 tissue-specific signif files, this
# script extracts our 37 Phase A2 genes from each tissue and builds
# the final instrument table identical in shape to Phase A2 v3 output
# (so Step 2 MR script runs unchanged).
#
# GTEx v8 signif_variant_gene_pairs.txt.gz columns:
#   gene_id              ENSG (Gencode v26 versioned, e.g. ENSG00000150457.13)
#   variant_id           chr_pos_ref_alt_b38
#   tss_distance         signed distance from TSS
#   ma_samples           samples carrying minor allele
#   ma_count             total minor allele count
#   maf                  minor allele freq
#   pval_nominal         P-value
#   slope                effect size (= beta for MR)
#   slope_se             SE
#   pval_nominal_threshold  per-eGene threshold
#   min_pval_nominal     best p in cis for that eGene
#   pval_beta            permutation-corrected
#
# Output:
#   56_phaseA2_instruments_v2.csv   (same path as v3 -> Step 2 unchanged)
#   56_raw_associations_v2/
#     {gene}_{role}_{qtd}.csv.gz    (per pair raw)
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(R.utils)   # for fread on .gz with skip
  library(ieugwasr)
})

ROOT      <- "C:/Projectbulid/Myopia/CP6_assembly"
DATA_DIR  <- file.path(ROOT, "data")
PHASE_DIR <- file.path(ROOT, "phase_A2")
GTEX_DIR  <- file.path(PHASE_DIR, "gtex_v8_signif")
RAW_DIR   <- file.path(PHASE_DIR, "56_raw_associations_v2")
dir.create(RAW_DIR, showWarnings = FALSE, recursive = TRUE)

MAP_PATH      <- file.path(DATA_DIR, "phaseA2_gene_tissue_map_v2.csv")
ENSG_MAP_PATH <- file.path(DATA_DIR, "gene_to_ensg.csv")
OUT_PATH      <- file.path(PHASE_DIR, "56_phaseA2_instruments_v2.csv")

stopifnot(file.exists(MAP_PATH), file.exists(ENSG_MAP_PATH))
map      <- fread(MAP_PATH)
ensg_map <- fread(ENSG_MAP_PATH)

# Phase A2 tissue label -> GTEx file basename
TISSUE_TO_FILE <- list(
  "Cells_Cultured_fibroblasts"    = "Cells_Cultured_fibroblasts",
  "Skin_Sun_Exposed"              = "Skin_Sun_Exposed_Lower_leg",
  "Skin_Sun_Exposed_Lower_leg"    = "Skin_Sun_Exposed_Lower_leg",
  "Brain_Cortex"                  = "Brain_Cortex",
  "Brain_Frontal_Cortex"          = "Brain_Frontal_Cortex_BA9",
  "Brain_Frontal_Cortex_BA9"      = "Brain_Frontal_Cortex_BA9",
  "Brain_Cerebellum"              = "Brain_Cerebellum",
  "Brain_Putamen"                 = "Brain_Putamen_basal_ganglia",
  "Brain_Putamen_basal_ganglia"   = "Brain_Putamen_basal_ganglia",
  "Brain_Caudate"                 = "Brain_Caudate_basal_ganglia",
  "Brain_Caudate_basal_ganglia"   = "Brain_Caudate_basal_ganglia",
  "Brain_Substantia_nigra"        = "Brain_Substantia_nigra",
  "Adipose_Subcutaneous"          = "Adipose_Subcutaneous",
  "Whole_Blood"                   = "Whole_Blood",
  "Heart_Left_Ventricle"          = "Heart_Left_Ventricle"
)

# Pre-load each tissue file into memory once -> dramatically faster
# than re-reading per gene.  Each file is small (~50-200 MB).
cat("===== Loading 11 GTEx tissue signif files into memory =====\n")
tissue_files_loaded <- new.env()

unique_files <- unique(unlist(TISSUE_TO_FILE))

# === UNIVERSAL TAR EXTRACTION PATCH ===
TAR_PATH <- "C:/Projectbulid/Myopia/FinalR/GTEx_Analysis_v8_eQTL.tar"
files_to_extract <- sprintf("GTEx_Analysis_v8_eQTL/%s.v8.signif_variant_gene_pairs.txt.gz", unique_files)

# Check if we need to extract
needs_extract <- FALSE
for (tf in unique_files) {
  fpath <- file.path(GTEX_DIR, sprintf("%s.v8.signif_variant_gene_pairs.txt.gz", tf))
  if (!file.exists(fpath)) {
    needs_extract <- TRUE
    break
  }
}

if (needs_extract) {
  if (file.exists(TAR_PATH)) {
    cat("  [!] Extracted files missing. Found .tar archive. Extracting 11 needed tissues...\n")
    # Extract specifically the needed files to GTEX_DIR
    # R's untar will create GTEX_DIR/GTEx_Analysis_v8_eQTL/
    untar(TAR_PATH, files = files_to_extract, exdir = GTEX_DIR)
    
    # Move files up one level and clean up
    extracted_subdir <- file.path(GTEX_DIR, "GTEx_Analysis_v8_eQTL")
    for (f in list.files(extracted_subdir, full.names = TRUE)) {
      file.rename(f, file.path(GTEX_DIR, basename(f)))
    }
    unlink(extracted_subdir, recursive = TRUE)
    cat("  [+] Extraction complete.\n")
  } else {
    cat("  [!] Extracted files missing AND .tar archive not found at", TAR_PATH, "\n")
  }
}
# ======================================


unique_files <- unique(unlist(TISSUE_TO_FILE))
for (tf in unique_files) {
  fpath <- file.path(GTEX_DIR,
                     sprintf("%s.v8.signif_variant_gene_pairs.txt.gz", tf))
  if (!file.exists(fpath)) {
    cat(sprintf("  [!] %s : MISSING -- run Step 1 v4a first\n", tf))
    next
  }
  cat(sprintf("  Loading %s ... ", tf))
  t0 <- Sys.time()
  d <- tryCatch(fread(fpath), error = function(e) NULL)
  dt <- round(as.numeric(Sys.time() - t0, units = "secs"), 1)
  if (!is.null(d)) {
    cat(sprintf("%d rows, %.1f sec\n", nrow(d), dt))
    tissue_files_loaded[[tf]] <- d
  } else {
    cat("FAILED\n")
  }
}

cat(sprintf("\nLoaded %d tissue files\n", length(ls(tissue_files_loaded))))


# =====================================================================
# Helper: extract one gene from one tissue file
# =====================================================================

extract_gene_tissue <- function(d, target_ensg_bare) {
  # GTEx gene_id is Gencode-versioned: 'ENSG00000150457.13'
  # Match by stripping the version suffix.
  if (is.null(d) || nrow(d) == 0) return(NULL)
  if (!"gene_id" %in% names(d)) return(NULL)
  d_target <- d[startsWith(gene_id, paste0(target_ensg_bare, "."))]
  if (nrow(d_target) == 0) return(NULL)
  d_target
}


# =====================================================================
# Build instrument: extract -> F-stat -> LD clump
# =====================================================================

build_instrument <- function(d_target, gene, tissue, gtex_file) {
  res <- list(
    gene = gene, tissue = tissue, qtd = gtex_file,
    n_window_total = 0L, n_target_pass_p = 0L,
    n_post_F = 0L, n_post_clump = 0L,
    F_mean = NA_real_, p_min = NA_real_,
    lead_SNP = NA_character_, lead_beta = NA_real_, lead_se = NA_real_,
    instrument_status = NA_character_
  )

  if (is.null(d_target) || nrow(d_target) == 0) {
    res$instrument_status <- "no_eGene_in_tissue"
    return(list(res = as.data.table(res), kept_hits = NULL))
  }

  res$n_target_pass_p <- nrow(d_target)

  d_target[, F_stat := (slope / slope_se)^2]
  hits <- d_target[F_stat >= 10 & pval_nominal < 5e-6]
  res$n_post_F <- nrow(hits)
  if (nrow(hits) == 0) {
    res$instrument_status <- "no_signal_below_5e-6"
    return(list(res = as.data.table(res), kept_hits = NULL))
  }

  res$F_mean    <- mean(hits$F_stat, na.rm = TRUE)
  res$p_min     <- min(hits$pval_nominal, na.rm = TRUE)
  lead_idx      <- which.min(hits$pval_nominal)
  res$lead_SNP  <- hits$variant_id[lead_idx]
  res$lead_beta <- hits$slope[lead_idx]
  res$lead_se   <- hits$slope_se[lead_idx]

  # Pseudo-LD-pruning: by physical distance, keep one SNP per 500 kb.
  # GTEx's per-eGene cis-window is 1 Mb; signif SNPs typically cluster
  # within 200 kb of TSS, so this approximates LD-pruning.  Step 2's
  # MR proceeds with the strongest SNP per 500-kb bin as instrument.
  hits <- hits[order(pval_nominal)]
  parse_pos <- function(v) {
    parts <- strsplit(v, "_", fixed = TRUE)
    sapply(parts, function(p) as.integer(p[2]))
  }
  hits[, pos := parse_pos(variant_id)]
  kept <- hits[1]
  for (j in 2:nrow(hits)) {
    if (isTRUE(min(abs(kept$pos - hits$pos[j]), na.rm = TRUE) >= 500000L)) {
      kept <- rbind(kept, hits[j])
    }
  }
  res$n_post_clump <- nrow(kept)

  res$instrument_status <- if (nrow(kept) >= 2L) "OK_multi_SNP"
                           else                    "single_instrument"

  list(res = as.data.table(res), kept_hits = hits)
}


# =====================================================================
# Main loop
# =====================================================================

results <- list()
n_pairs <- nrow(map) * 2L
counter <- 0L

for (i in seq_len(nrow(map))) {
  target_gene  <- map$gene[i]
  group <- map$group[i]

  ensg_row <- ensg_map[gene == target_gene]
  if (nrow(ensg_row) == 0) {
    cat(sprintf("[!] %s: ENSG missing -- skipping\n", target_gene))
    next
  }
  ensg_bare <- ensg_row$ensg[1]

  for (role in c("primary", "secondary")) {
    counter <- counter + 1L
    tissue_short <- if (role == "primary") map$primary_tissue[i]
                    else                    map$secondary_tissue[i]

    gtex_file <- TISSUE_TO_FILE[[tissue_short]]
    if (is.null(gtex_file) || !exists(gtex_file, envir = tissue_files_loaded)) {
      cat(sprintf("[%d/%d] %s | %s: tissue file not loaded\n",
                  counter, n_pairs, target_gene, tissue_short))
      next
    }

    d <- tissue_files_loaded[[gtex_file]]
    d_target <- extract_gene_tissue(d, ensg_bare)

    cat(sprintf("[%2d/%d] %-10s | %s | %-10s | %-30s ... ",
                counter, n_pairs, target_gene, group, role, tissue_short))

    if (is.null(d_target)) {
      cat("not_eGene\n")
      results[[length(results) + 1L]] <- data.table(
        group = group, gene = target_gene, ensg = ensg_bare,
        tissue = tissue_short, tissue_role = role, qtd = gtex_file,
        n_window_total = 0L, n_target_pass_p = 0L,
        n_post_F = 0L, n_post_clump = 0L,
        F_mean = NA_real_, p_min = NA_real_,
        lead_SNP = NA_character_,
        lead_beta = NA_real_, lead_se = NA_real_,
        instrument_status = "not_eGene_in_GTEx"
      )
      next
    }

    bld <- build_instrument(d_target, target_gene, tissue_short, gtex_file)
    inst <- bld$res
    inst[, `:=`(group = group, ensg = ensg_bare, tissue_role = role,
                n_window_total = nrow(d_target))]
    setcolorder(inst, c("group", "gene", "ensg",
                        "tissue", "tissue_role", "qtd",
                        "n_window_total", "n_target_pass_p",
                        "n_post_F", "n_post_clump",
                        "F_mean", "p_min",
                        "lead_SNP", "lead_beta", "lead_se",
                        "instrument_status"))
    results[[length(results) + 1L]] <- inst

    # Save kept hits for Step 2
    if (!is.null(bld$kept_hits)) {
      raw_path <- file.path(RAW_DIR,
        sprintf("%s_%s_%s.csv.gz", target_gene, role, gtex_file))
      fwrite(bld$kept_hits, raw_path)
    }

    cat(sprintf("%s (n_target=%d, n_post_F=%d, n_clump=%d)\n",
                inst$instrument_status,
                inst$n_target_pass_p,
                inst$n_post_F,
                inst$n_post_clump))
  }
}

inst_dt <- rbindlist(results, fill = TRUE)
fwrite(inst_dt, OUT_PATH)
cat(sprintf("\nWrote: %s (%d rows)\n", OUT_PATH, nrow(inst_dt)))


cat("\n===== Phase A2 Step 1 v4 - GTEx bulk extraction summary =====\n")
cat(sprintf("Total gene-tissue pairs: %d\n", nrow(inst_dt)))

cat("\nBy instrument_status:\n")
print(inst_dt[, .N, by = instrument_status][order(-N)])

cat("\nGenes with usable instrument anywhere:\n")
ok_genes <- inst_dt[grepl("^OK|^single_instrument", instrument_status),
                    unique(gene)]
cat(sprintf("  n = %d / 37\n", length(ok_genes)))
cat(paste(sort(ok_genes), collapse = ", "), "\n")

cat("\nGenes with NO usable instrument:\n")
unusable <- setdiff(map$gene, ok_genes)
cat(sprintf("  n = %d / 37\n", length(unusable)))
if (length(unusable) > 0) cat(paste(unusable, collapse = ", "), "\n")

cat("\nBy group, n genes with usable instrument:\n")
print(inst_dt[grepl("^OK|^single_instrument", instrument_status),
              .(n_with_inst = uniqueN(gene)), by = group][order(group)])

cat("\nDone. Step 2 MR can now be run.\n")
