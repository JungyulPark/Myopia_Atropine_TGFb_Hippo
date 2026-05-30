# ===== Stage 2.3: Figure 1 Workflow Diagram =====
# Goal: produce workflow diagram showing v1 evolution + Stage 1+2 integration
#       output: SVG + PNG (2400px) + PDF
#       order in manuscript: FIRST visual
# Date: 2026-05-12

# 1. Install packages if needed
cat("===== Package check =====\n")
need_pkgs <- c("DiagrammeR", "DiagrammeRsvg", "rsvg")
for (p in need_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    cat(sprintf("Installing %s...\n", p))
    install.packages(p, dependencies = TRUE)
  } else {
    cat(sprintf("  %s : OK\n", p))
  }
}

library(DiagrammeR)
library(DiagrammeRsvg)
library(rsvg)

# 2. Setup paths
ROOT <- "C:/Projectbulid/Myopia"
OUT_DIR <- file.path(ROOT, "pathy/Stage2_Assets")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

cat("\n===== Stage 2.3: Figure 1 Workflow =====\n")
cat(sprintf("Output directory: %s\n\n", OUT_DIR))

# 3. DOT graph definition
# Color scheme:
#   Stage 0 Data:        soft blue       (#E8F0F8)
#   Stage 1 Network:     soft orange     (#F5E8DC) -- v1 layer
#   Stage 2 Expanded MR: soft red        (#FCEBE0) -- NEW
#   Stage 3 Validation:  soft green      (#E5F4E8) -- NEW
#   Stage 4 Tier A/B:    soft gold       (#FFF8DC) -- HIGHLIGHT
#   Stage 5 Docking:     soft orange     (#F5E8DC) -- v1 layer
#   Conclusion:          soft pink       (#FFDDDD)

fig1_dot <- '
digraph M_LIGHT_workflow {
  graph [layout = dot, rankdir = TB, splines = ortho, fontsize = 11,
         nodesep = 0.6, ranksep = 0.8, bgcolor = "white",
         label = "Figure 1. M-LIGHT analytical workflow:\\nan atropine-motivated MR framework integrating network pharmacology, expanded MR, and Bayesian colocalization",
         labelloc = "t", fontname = "Helvetica-Bold"]
  node  [shape = box, style = "rounded,filled", fontname = "Helvetica",
         fontsize = 10, width = 5.5, penwidth = 1.5]
  edge  [color = "gray35", arrowsize = 1.0, penwidth = 1.8]

  /* STAGE 0: Data Sources */
  data [label = <<B>STAGE 0: DATA SOURCES</B><BR/>
                Atropine targets (n=128, CTD)<BR/>
                Myopia genes (n=195, CTD)<BR/>
                eQTLGen blood cis-eQTL (n=31,684)<BR/>
                UK Biobank myopia GWAS (N=460,536)<BR/>
                CREAM consortium (N=542,934, INDEPENDENT)>,
        fillcolor = "#E8F0F8", color = "#3A6CA9"]

  /* STAGE 1: Network Pharmacology - v1 LAYER */
  network [label = <<B>STAGE 1: NETWORK PHARMACOLOGY</B> [v1 layer]<BR/>
                  47 intersection genes (STRING &#8805; 0.7)<BR/>
                  44 connected + 3 singletons, 191 edges<BR/>
                  Permutation P = 0.010 (10,000 iter)<BR/>
                  4 receptor classes &#8594; Hippo-YAP convergence>,
           fillcolor = "#F5E8DC", color = "#A37347"]

  /* STAGE 2: Expanded MR - NEW LAYER */
  emr [label = <<B>STAGE 2: EXPANDED MENDELIAN RANDOMIZATION</B><BR/>
              117 candidates &#8594; 112 with instruments<BR/>
              Bonferroni P &lt; 4.27e-4 + Steiger + Reverse MR<BR/>
              <B>4 Tier 1 hits: RDH5, CD55, CTNNB1, FBN1</B><BR/>
              + TGFB1 (Phase A original) = <B>5 anchors</B>>,
       fillcolor = "#FCEBE0", color = "#C77B65"]

  /* STAGE 3: Validation - NEW LAYER */
  valid [label = <<B>STAGE 3: VALIDATION LAYER (6-fold)</B><BR/>
                (1) CREAM independent cohort (R + L eye)<BR/>
                (2) Bayesian colocalization (coloc.abf)<BR/>
                (3) 3-prior sensitivity (def/cons/lib)<BR/>
                (4) GWAS Catalog PheWAS (1.1M associations)<BR/>
                (5) Phase A2 multi-tissue specificity (37 genes NULL)<BR/>
                (6) TGFB1 MVMR with height (93.8% direct)>,
         fillcolor = "#E5F4E8", color = "#5A9B6A"]

  /* STAGE 4: Tier Classification - HIGHLIGHT */
  tier [label = <<B>STAGE 4: TIER CLASSIFICATION</B><BR/>
               <B>Tier A (colocalization-supported):</B><BR/>
               &nbsp;&nbsp;RDH5 (PP.H4 = 0.991, robust)<BR/>
               &nbsp;&nbsp;CD55 (PP.H4 = 0.801, prior-dependent)<BR/>
               <B>Tier B (distinct variants, MR-supported):</B><BR/>
               &nbsp;&nbsp;TGFB1 (PP.H1 = 0.944) &middot; CTNNB1 (PP.H3 = 0.767) &middot; FBN1 (PP.H1 = 0.702)>,
        fillcolor = "#FFF8DC", color = "#B59B3F", fontsize = 11, penwidth = 2.5]

  /* STAGE 5: Docking - v1 LAYER */
  dock [label = <<B>STAGE 5: MOLECULAR DOCKING</B> [v1 layer]<BR/>
              4&times;4 affinity matrix:<BR/>
              Atropine / Scopolamine / Tropicamide / Caffeine<BR/>
              &times; 5BRK / 3KFD / 3KYS / 5CXV (Hippo PPI)<BR/>
              Tropane scaffold dependency at TGF&beta;-Hippo PPI>,
        fillcolor = "#F5E8DC", color = "#A37347"]

  /* Conclusion */
  conclusion [label = <<B>ATROPINE-MOTIVATED GENETIC ANCHOR MAP</B><BR/>
                     RDH5 + CD55 + TGFB1/CTNNB1/FBN1 axis<BR/>
                     <B>Atropine direct molecular target: UNRESOLVED</B> (honest)<BR/>
                     Future: tissue-specific (retinal) eQTL validation>,
              fillcolor = "#FFDDDD", color = "#C04040",
              fontsize = 11, penwidth = 2.5]

  /* Edges */
  data -> network
  data -> emr [style = dashed, label = " IV: cis-eQTL ", fontsize = 9, fontcolor = "gray30"]
  network -> emr [label = " Constrained\\n candidates ", fontsize = 9, fontcolor = "gray30"]
  emr -> valid
  valid -> tier
  tier -> dock [label = " Tier B TGFB1 ", fontsize = 9, fontcolor = "gray30"]
  tier -> conclusion
  dock -> conclusion
}
'

# 4. Generate diagram
cat("===== Generating diagram =====\n")
g <- grViz(fig1_dot)

# 5. Export paths
svg_path <- file.path(OUT_DIR, "Figure1_workflow.svg")
png_path <- file.path(OUT_DIR, "Figure1_workflow.png")
pdf_path <- file.path(OUT_DIR, "Figure1_workflow.pdf")

# 6. Save SVG
svg_xml <- export_svg(g)
writeLines(svg_xml, svg_path)
cat(sprintf("  SVG: %s\n", svg_path))

# 7. Convert to PNG (publication 2400px width)
rsvg::rsvg_png(svg_path, file = png_path, width = 2400)
cat(sprintf("  PNG (2400px): %s\n", png_path))

# 8. Convert to PDF (vector)
rsvg::rsvg_pdf(svg_path, file = pdf_path)
cat(sprintf("  PDF: %s\n", pdf_path))

# 9. Verify file sizes
cat("\n===== Output file sizes =====\n")
for (f in c(svg_path, png_path, pdf_path)) {
  if (file.exists(f)) {
    sz <- round(file.size(f) / 1024, 1)
    cat(sprintf("  %s : %.1f KB\n", basename(f), sz))
  } else {
    cat(sprintf("  %s : MISSING\n", basename(f)))
  }
}

cat("\n===== Done =====\n")
cat("Next: open Figure1_workflow.png in image viewer to verify structure.\n")
cat("For Stage 4 BioRender refinement: use Figure1_workflow.svg as template.\n")
cat("\nWorkflow design notes:\n")
cat("  - Stage 0 (Data): soft blue - foundation\n")
cat("  - Stage 1 Network (v1 layer): soft orange\n")
cat("  - Stage 2 Expanded MR (NEW): soft red - novelty\n")
cat("  - Stage 3 Validation (NEW): soft green - rigor\n")
cat("  - Stage 4 Tier A/B (HIGHLIGHT): soft gold - core finding\n")
cat("  - Stage 5 Docking (v1 layer): soft orange\n")
cat("  - Conclusion: soft pink - synthesis\n")
