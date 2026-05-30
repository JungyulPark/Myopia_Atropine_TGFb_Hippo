# ===== Stage 2, Task 2.2: Figure 1 Workflow =====
# Goal: produce workflow diagram for manuscript v2
#       output: PDF + PNG (BioRender refinement at Stage 4)

# Try to load DiagrammeR; install if missing
if (!requireNamespace("DiagrammeR", quietly = TRUE)) {
  cat("Installing DiagrammeR...\n")
  install.packages("DiagrammeR")
}
if (!requireNamespace("DiagrammeRsvg", quietly = TRUE)) {
  install.packages("DiagrammeRsvg")
}
if (!requireNamespace("rsvg", quietly = TRUE)) {
  install.packages("rsvg")
}

library(DiagrammeR)
library(DiagrammeRsvg)
library(rsvg)

ROOT <- "C:/Projectbulid/Myopia"
OUT_DIR <- file.path(ROOT, "pathy/Stage2_Assets")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Figure 1: Workflow diagram (DOT graph)
fig1_dot <- '
digraph M_LIGHT_workflow {
  graph [layout = dot, rankdir = TB, splines = ortho, fontsize = 10,
         nodesep = 0.5, ranksep = 0.7]
  node  [shape = box, style = "rounded,filled", fontname = Helvetica,
         fontsize = 10, width = 4.5]
  edge  [color = gray40, arrowsize = 0.8]

  data [label = "DATA SOURCES\n\nAtropine targets (n=128, CTD)\nMyopia genes (n=195, CTD)\neQTLGen blood eQTL (n=31,684)\nUK Biobank myopia GWAS (N=460,536)\nCREAM consortium (N=542,934)",
        fillcolor = "#E8F0F8"]

  phaseB1 [label = "PHASE B: Network Pharmacology\n\n47 intersection genes (STRING >=0.7)\nReceptor-Hippo convergence P=0.010\n4 receptor classes -> Hippo-YAP",
           fillcolor = "#F5E8DC"]

  phaseA [label = "PHASE A + A2: Expanded MR\n\n112 candidate genes (cis-eQTL)\nBonferroni P < 4.27e-4\nSteiger + Reverse MR\n4 Tier 1 hits: CD55, CTNNB1, FBN1, RDH5\n+ TGFB1 (Phase A, P=0.003)",
           fillcolor = "#FCEBE0"]

  validation [label = "VALIDATION LAYER\n\nCREAM R + L eye replication\nBayesian colocalization (coloc.abf)\n3-prior sensitivity (def/cons/lib)\nGWAS Catalog PheWAS (5 SNPs)\nPhase A2 multi-tissue specificity (37 atropine-relevant genes)",
              fillcolor = "#E5F4E8"]

  tier [label = "TIER CLASSIFICATION\n\nTier A (coloc-supported): RDH5, CD55\nTier B (distinct variants): TGFB1, CTNNB1, FBN1",
        fillcolor = "#FFF8DC", fontsize = 11]

  docking [label = "PHASE B: Molecular Docking\n\n4x4 affinity matrix\nTropane scaffold vs PPI interfaces\n(5BRK, 3KFD, 3KYS, 5CXV)",
           fillcolor = "#F5E8DC"]

  conclusion [label = "ATROPINE-MOTIVATED GENETIC ANCHOR MAP\n\nRDH5 + CD55 + TGFB1-CTNNB1-FBN1 axis\nAtropine direct target: unresolved\nFuture work: tissue-specific (retinal) eQTL validation",
              fillcolor = "#FFDDDD", fontsize = 11]

  data -> phaseB1
  data -> phaseA
  phaseB1 -> phaseA
  phaseA -> validation
  validation -> tier
  tier -> docking
  tier -> conclusion
  docking -> conclusion
}
'

# Generate
g <- grViz(fig1_dot)

# Save as SVG and PNG
svg_path <- file.path(OUT_DIR, "Figure1_workflow.svg")
png_path <- file.path(OUT_DIR, "Figure1_workflow.png")
pdf_path <- file.path(OUT_DIR, "Figure1_workflow.pdf")

svg_xml <- export_svg(g)
writeLines(svg_xml, svg_path)
cat(sprintf("Wrote SVG: %s\n", svg_path))

# Convert SVG to PNG (300 DPI for publication)
rsvg::rsvg_png(svg_path, file = png_path, width = 2400)
cat(sprintf("Wrote PNG: %s\n", png_path))

# Convert SVG to PDF (vector, infinite resolution)
rsvg::rsvg_pdf(svg_path, file = pdf_path)
cat(sprintf("Wrote PDF: %s\n", pdf_path))

# Verify file sizes
cat("\n===== Output file sizes =====\n")
for (f in c(svg_path, png_path, pdf_path)) {
  if (file.exists(f)) {
    sz <- round(file.size(f) / 1024, 1)
    cat(sprintf("  %s : %.1f KB\n", basename(f), sz))
  }
}

cat("\n===== Done =====\n")
cat("Preview: open Figure1_workflow.png in image viewer\n")
cat("For BioRender refinement (Stage 4): use Figure1_workflow.svg as template\n")
