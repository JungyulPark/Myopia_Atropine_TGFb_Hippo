#!/usr/bin/env Rscript
# -*- coding: ascii -*-
# =====================================================================
# M-LIGHT Phase B - Asset 2 (v2): Table 2 (MR Sensitivity Summary)
# =====================================================================
# Redesigned to maximize information density and completely remove
# sparse/empty cells.

suppressPackageStartupMessages({
  library(data.table)
  library(officer)
  library(flextable)
})

# -- Paths --
ROOT      <- "C:/Projectbulid/Myopia/CP6_assembly"
ASSET_DIR <- file.path(ROOT, "assets_v2")
dir.create(ASSET_DIR, showWarnings = FALSE, recursive = TRUE)
OUT_CSV   <- file.path(ASSET_DIR, "Table2_MR_sensitivity.csv")
OUT_DOCX  <- file.path(ASSET_DIR, "Table2_MR_sensitivity.docx")

# Build data table row by row
tab <- data.table(
  Panel = c(
    rep("8-gene a priori panel", 8),
    rep("Hippo cascade", 5)
  ),
  Gene = c(
    "TGFB1", "LATS2", "HIF1A", "COMT", "CHRM3", "ADRA2A", "LOX", "VEGFA",
    "LATS1", "LATS2", "YAP1", "WWTR1", "TEAD1-4"
  ),
  `Tested?` = c(
    "Yes", "Yes", "Yes", "Yes", "Yes", "Yes", "Yes", "Yes",
    "No", "Yes", "No", "No", "No"
  ),
  "Bonferroni \u03B1" = c(
    rep("6.25e-3", 8),
    "-", "6.25e-3", "-", "-", "-"
  ),
  Result = c(
    "PASS", "NULL", "NULL", "NULL", "NULL", "NULL", "NULL", "NULL",
    "UNTESTED", "NULL", "UNTESTED", "UNTESTED", "UNTESTED"
  ),
  Notes = c(
    "Anchor (see Table 1)",
    "Corrected ENSG; \u03B2=-0.001 (P=0.528)",
    "IVW P=0.154",
    "IVW P=0.191",
    "Wald ratio P=0.403",
    "IVW P=0.796",
    "Wald ratio P=0.743",
    "IVW P=0.805",
    "No usable cis-eQTL instrument",
    "Tested in 8-gene panel (see above)",
    "No usable cis-eQTL instrument",
    "No usable cis-eQTL instrument",
    "No usable cis-eQTL instruments"
  )
)

fwrite(tab, OUT_CSV)
cat(sprintf("Wrote CSV : %s\n", OUT_CSV))

# Render with flextable
ft <- flextable(tab)

# Apply header with unicode
ft <- set_header_labels(ft, "Bonferroni \u03B1" = "Bonferroni \u03B1")

# Group formatting
ft <- merge_v(ft, j = "Panel")
ft <- theme_booktabs(ft)
ft <- align(ft, align = "center", part = "all")
ft <- align(ft, j = c("Panel", "Gene", "Notes"), align = "left", part = "all")
ft <- valign(ft, j = "Panel", valign = "top")

# Background coloring for sections
ft <- bg(ft, i = tab$Panel == "8-gene a priori panel", bg = "white", part = "body")
ft <- bg(ft, i = tab$Panel == "Hippo cascade", bg = "#F2F2F2", part = "body")

# Highlight PASS row
ft <- bg(ft, i = tab$Result == "PASS", bg = "#E8F1FA", part = "body")
ft <- bold(ft, i = tab$Result == "PASS", part = "body")

ft <- fontsize(ft, size = 9, part = "all")
ft <- autofit(ft)

# Add caption
ft <- set_caption(ft, "Table 2. Mendelian randomization sensitivity and specificity summary. The 8-gene a priori panel tested the core literature-derived hypotheses, with only TGFB1 passing the Bonferroni threshold. The remaining Hippo cascade genes were predominantly untested due to a strict lack of valid cis-eQTL instruments in whole blood, precluding a definitive MR refutation or confirmation of the cascade as a whole.")

doc <- read_docx()
doc <- body_add_par(doc, "Table 2 - MR Sensitivity", style = "heading 1")
doc <- body_add_flextable(doc, ft)
print(doc, target = OUT_DOCX)

cat(sprintf("Wrote DOCX: %s\n", OUT_DOCX))
