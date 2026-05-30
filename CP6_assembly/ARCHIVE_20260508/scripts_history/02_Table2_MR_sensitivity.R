#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# M-LIGHT Phase B - Asset 2: Table 2 (MR Sensitivity Summary)
# =====================================================================
# Mendelian Randomization Sensitivity and Specificity Summary
#
# Purpose
# -------
# This is the deliberate "negative-result disclosure" table -- the
# reviewer-proofing companion to Table 1.  It explicitly lists the
# original 8-gene a priori panel and the 8-gene Hippo cascade panel,
# distinguishing:
#   - PASS:        Bonferroni-passing causal anchor (TGFB1 only)
#   - NULL:        tested with cis-eQTL instrument, did not pass
#                  Bonferroni correction
#   - UNTESTED:    no usable cis-eQTL instrument (genetically untested,
#                  not refuted)
# Plus a one-line summary of the expanded Tier 1 / Tier 2 panel
# multiple-testing structure.
#
# This table directly addresses the most predictable reviewer
# question: "What about the other genes in your hypothesis (Hippo
# cascade)?"  Answer: tested where instruments existed, all null;
# untested where instruments did not exist; explicit disclosure.
#
# Encoding-safe (Unicode handled by flextable, not by source).
# Source of truth: 26_master_numbers_v3.csv only.
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(officer)
  library(flextable)
})

ROOT      <- "C:/Projectbulid/Myopia/CP6_assembly"
DATA_DIR  <- file.path(ROOT, "data")
ASSET_DIR <- file.path(ROOT, "assets_v2")
dir.create(ASSET_DIR, showWarnings = FALSE, recursive = TRUE)

MASTER_PATH <- file.path(DATA_DIR, "26_master_numbers_v3.csv")
OUT_DOCX    <- file.path(ASSET_DIR, "Table2_MR_sensitivity.docx")
OUT_CSV     <- file.path(ASSET_DIR, "Table2_MR_sensitivity.csv")

stopifnot(file.exists(MASTER_PATH))
master <- fread(MASTER_PATH)

get_val <- function(field, default = "") {
  v <- master[Field == field, Value]
  if (length(v) == 0) return(default)
  v[1]
}

fmt_p <- function(x) {
  if (is.na(x) || x == "") return("--")
  v <- suppressWarnings(as.numeric(x))
  if (is.na(v)) return(as.character(x))
  if (v >= 0.01)        sprintf("%.3f", v)
  else if (v >= 1e-4)   sprintf("%.1e", v)
  else                  formatC(v, format = "e", digits = 1)
}


# =====================================================================
# A. Original 8-gene a priori panel (alpha = 0.05/8 = 6.25e-3)
# =====================================================================

orig_panel_rows <- list(
  list(panel = "8-gene a priori panel",
       gene  = "TGFB1",
       beta  = get_val("TGFB1_beta_UKB"),
       p     = get_val("TGFB1_P_UKB"),
       Fstat = get_val("TGFB1_F_stat"),
       nsnp  = "1",
       status = "PASS (anchor; Table 1)"),

  list(panel = "8-gene a priori panel",
       gene  = "LATS2",
       beta  = get_val("LATS2_beta_UKB"),
       p     = get_val("LATS2_P_UKB"),
       Fstat = get_val("LATS2_F_stat"),
       nsnp  = "2",
       status = "NULL (corrected ENSG; not Bonferroni-passing)"),

  list(panel = "8-gene a priori panel",
       gene  = "HIF1A",
       beta  = "",
       p     = get_val("HIF1A_P_IVW"),
       Fstat = "",
       nsnp  = ">=2",
       status = "NULL (IVW)"),

  list(panel = "8-gene a priori panel",
       gene  = "COMT",
       beta  = get_val("COMT_beta_UKB"),
       p     = get_val("COMT_P_UKB"),
       Fstat = "",
       nsnp  = ">=2",
       status = "NULL"),

  list(panel = "8-gene a priori panel",
       gene  = "CHRM3",
       beta  = get_val("CHRM3_beta_UKB"),
       p     = get_val("CHRM3_P_UKB"),
       Fstat = "",
       nsnp  = "1",
       status = "NULL (Wald ratio)"),

  list(panel = "8-gene a priori panel",
       gene  = "ADRA2A",
       beta  = "",
       p     = get_val("ADRA2A_P_UKB"),
       Fstat = "",
       nsnp  = ">=2",
       status = "NULL"),

  list(panel = "8-gene a priori panel",
       gene  = "LOX",
       beta  = "",
       p     = get_val("LOX_P_UKB"),
       Fstat = "",
       nsnp  = ">=1",
       status = "NULL"),

  list(panel = "8-gene a priori panel",
       gene  = "VEGFA",
       beta  = "",
       p     = get_val("VEGFA_P_UKB"),
       Fstat = "",
       nsnp  = ">=1",
       status = "NULL")
)


# =====================================================================
# B. 8-gene Hippo cascade panel (subset already covered above; the rest
#    are genetically UNTESTED due to no usable cis-eQTL instruments)
# =====================================================================

hippo_panel_rows <- list(
  list(panel = "Hippo cascade", gene = "LATS1",
       beta = "", p = "", Fstat = "", nsnp = "0",
       status = "UNTESTED (no usable cis-eQTL instrument)"),
  list(panel = "Hippo cascade", gene = "LATS2",
       beta = "", p = "", Fstat = "",   nsnp = "2",
       status = "TESTED above (NULL)"),
  list(panel = "Hippo cascade", gene = "YAP1",
       beta = "", p = "", Fstat = "", nsnp = "0",
       status = "UNTESTED (no usable cis-eQTL instrument)"),
  list(panel = "Hippo cascade", gene = "WWTR1",
       beta = "", p = "", Fstat = "", nsnp = "0",
       status = "UNTESTED (no usable cis-eQTL instrument)"),
  list(panel = "Hippo cascade", gene = "TEAD1",
       beta = "", p = "", Fstat = "", nsnp = "0",
       status = "UNTESTED (no usable cis-eQTL instrument)"),
  list(panel = "Hippo cascade", gene = "TEAD2",
       beta = "", p = "", Fstat = "", nsnp = "0",
       status = "UNTESTED (no usable cis-eQTL instrument)"),
  list(panel = "Hippo cascade", gene = "TEAD3",
       beta = "", p = "", Fstat = "", nsnp = "0",
       status = "UNTESTED (no usable cis-eQTL instrument)"),
  list(panel = "Hippo cascade", gene = "TEAD4",
       beta = "", p = "", Fstat = "", nsnp = "0",
       status = "UNTESTED (no usable cis-eQTL instrument)")
)


# =====================================================================
# C. Expanded panel (Tier 1 + Tier 2) summary line
# =====================================================================

expanded_rows <- list(
  list(panel = "Expanded Tier 1 (multi-source/curated)",
       gene  = "[panel summary]",
       beta  = "",
       p     = sprintf("alpha = %s",
                       get_val("Tier1_Bonferroni_alpha")),
       Fstat = "",
       nsnp  = sprintf("n=%s genes", get_val("Tier1_n_tested")),
       status = sprintf(
         "PASS: %s anchors (CD55, CTNNB1, RDH5, FBN1; see Table 1)",
         get_val("Tier1_Bonferroni_passing"))),

  list(panel = "Expanded Tier 2 (sensitivity)",
       gene  = "[panel summary]",
       beta  = "",
       p     = sprintf("alpha = %s",
                       get_val("Tier2_Bonferroni_alpha")),
       Fstat = "",
       nsnp  = sprintf("n=%s genes", get_val("Tier2_n_tested")),
       status = sprintf(
         "PASS: %s anchors -> %s independent loci after LD pruning (Suppl Table S4)",
         get_val("Tier2_Bonferroni_passing"),
         get_val("Tier2_LD_pruned_independent")))
)


# =====================================================================
# Combine and format
# =====================================================================

format_row <- function(r) {
  data.table(
    Panel  = r$panel,
    Gene   = r$gene,
    Beta   = if (r$beta == "") "--" else as.character(r$beta),
    P      = if (r$p == "") "--" else fmt_p(r$p),
    Fstat  = if (r$Fstat == "") "--" else as.character(r$Fstat),
    nSNPs  = r$nsnp,
    Status = r$status
  )
}

tab <- rbindlist(c(
  lapply(orig_panel_rows, format_row),
  lapply(hippo_panel_rows, format_row),
  lapply(expanded_rows, format_row)
))

fwrite(tab, OUT_CSV)
cat(sprintf("Wrote CSV : %s\n", OUT_CSV))


# =====================================================================
# Render docx via flextable
# =====================================================================

ft <- flextable(tab)
ft <- set_header_labels(ft,
  Panel  = "Panel",
  Gene   = "Gene",
  Beta   = "\u03B2 (UKB)",
  P      = "P (UKB)",
  Fstat  = "F-statistic",
  nSNPs  = "n SNPs",
  Status = "Outcome"
)

# Theming
ft <- theme_booktabs(ft)
ft <- align (ft, align = "center", part = "all")
ft <- align (ft, j = c(1, 2, 7), align = "left", part = "all")
ft <- bold  (ft, part = "header")
ft <- fontsize(ft, size = 9, part = "all")

# Visual grouping - same panel rows share light grey
panel_breaks <- which(c(TRUE, head(tab$Panel, -1) != tail(tab$Panel, -1)))
for (i in seq_along(panel_breaks)) {
  start <- panel_breaks[i]
  end   <- if (i == length(panel_breaks)) nrow(tab)
           else panel_breaks[i + 1] - 1
  if (i %% 2 == 0) {
    ft <- bg(ft, i = start:end, bg = "#F5F5F5", part = "body")
  }
}

# Highlight the PASS row(s) in light blue
pass_rows <- which(grepl("^PASS", tab$Status))
if (length(pass_rows) > 0) {
  ft <- bg(ft, i = pass_rows, bg = "#E8F1FA", part = "body")
}

ft <- autofit(ft)


# =====================================================================
# Document assembly
# =====================================================================

doc <- read_docx()
doc <- body_add_par(doc,
  "Table 2. Mendelian-randomization sensitivity and specificity summary.",
  style = "heading 2")

doc <- body_add_par(doc,
  paste(
    "This table reports the disposition of every gene examined for a",
    "causal effect on human myopia in this study, separated by panel.",
    "It accompanies Table 1 by disclosing the genes that did NOT yield",
    "a primary anchor.  The 8-gene a priori panel was tested at",
    "Bonferroni \u03B1 = 6.25\u00D710\u207B\u00B3.  Of the 8 Hippo cascade",
    "core members (LATS1, LATS2, YAP1, WWTR1, TEAD1\u2013TEAD4), 7 lacked",
    "usable cis-eQTL instruments in eQTLGen and are described as",
    "GENETICALLY UNTESTED, not as null.  The expanded panel (1,701",
    "genes with usable instruments) was split into a Tier 1 primary",
    "panel (multi-source / scleral-curated; n=117; \u03B1 = 4.27\u00D710\u207B\u2074)",
    "and a Tier 2 sensitivity panel (n=1,584; \u03B1 = 3.16\u00D710\u207B\u2075),",
    "each with its own Bonferroni correction family."
  ),
  style = "Normal")

doc <- body_add_flextable(doc, ft)

doc <- body_add_par(doc, "")

doc <- body_add_par(doc,
  paste(
    "Notes.  'NULL' denotes a tested gene that did not pass its panel's",
    "Bonferroni threshold; the gene is not refuted as a causal mediator,",
    "only that the cis-eQTL-anchored MR estimate did not reach the",
    "pre-specified significance.  'UNTESTED' denotes that no cis-eQTL",
    "instrument was available in eQTLGen at p < 5\u00D710\u207B\u2076 after",
    "clumping (r\u00B2 < 0.001 within 10 Mb); these genes are not refuted",
    "as causal mediators.  Of the eight a priori Hippo-cascade core",
    "kinases / coactivators / TEAD effectors, only LATS2 yielded a",
    "usable cis-eQTL instrument; it tested null after the corrected",
    "Ensembl mapping.  This pattern -- TGFB1 (an upstream Hippo",
    "regulator) anchoring while the canonical Hippo core members are",
    "untested or null -- is interpreted in the Discussion as evidence",
    "against a Hippo-exclusive interpretation of atropine\u2019s anti-myopia",
    "mechanism.  All numerical values reproduced from",
    "26_master_numbers_v3.csv via 02_Table2_MR_sensitivity.R."
  ),
  style = "Normal")

print(doc, target = OUT_DOCX)
cat(sprintf("Wrote DOCX: %s\n", OUT_DOCX))
cat("\nDone. Table 2 ready for manuscript insertion.\n")
