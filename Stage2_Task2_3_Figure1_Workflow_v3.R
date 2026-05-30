# ===== Figure 1 v2: Quality fixes =====
# Fix 1: Wider page + title not cut off
# Fix 2: [v1 layer] / [NEW] label on same line
# Fix 3: Conclusion box fontsize fix
# Fix 4: Cleaner layout, IOVS-grade styling

library(DiagrammeR)
library(DiagrammeRsvg)
library(rsvg)

ROOT <- "C:/Projectbulid/Myopia"
OUT_DIR <- file.path(ROOT, "pathy/Stage2_Assets")

cat("===== Figure 1 v2: Quality fixes =====\n")

fig1_dot_v2 <- '
digraph M_LIGHT_workflow {
  graph [layout = dot, rankdir = TB, splines = ortho,
         nodesep = 0.5, ranksep = 0.6, bgcolor = "white",
         pad = "0.5",
         label = <<B>Figure 1.</B> M-LIGHT analytical workflow: an atropine-motivated<BR/>Mendelian randomization framework for human myopia>,
         labelloc = "t", fontname = "Helvetica", fontsize = 14]
  node  [shape = box, style = "rounded,filled", fontname = "Helvetica",
         fontsize = 11, width = 6.5, height = 1.3, penwidth = 1.2,
         margin = "0.2,0.1"]
  edge  [color = "gray40", arrowsize = 0.9, penwidth = 1.5, fontname = "Helvetica", fontsize = 10]

  /* STAGE 0 */
  data [label = <<B>STAGE 0 &middot; DATA SOURCES</B><BR ALIGN="CENTER"/>
                <FONT POINT-SIZE="10">
                Atropine targets (n=128, CTD) &middot; Myopia genes (n=195, CTD)<BR/>
                eQTLGen blood cis-eQTL (n=31,684) &middot; UK Biobank GWAS (N=460,536)<BR/>
                CREAM consortium (N=542,934, independent replication)
                </FONT>>,
        fillcolor = "#E8F0F8", color = "#3A6CA9"]

  /* STAGE 1: v1 layer */
  network [label = <<B>STAGE 1 &middot; NETWORK PHARMACOLOGY</B>  <FONT COLOR="#A37347" POINT-SIZE="9"><I>(v1 layer)</I></FONT><BR ALIGN="CENTER"/>
                  <FONT POINT-SIZE="10">
                  47 intersection genes (STRING &#8805; 0.7) &middot; 44 connected + 3 singletons<BR/>
                  191 edges &middot; Permutation P = 0.010 (10,000 iter)<BR/>
                  4 receptor classes &#8594; Hippo-YAP convergence
                  </FONT>>,
           fillcolor = "#F5E8DC", color = "#A37347"]

  /* STAGE 2: NEW */
  emr [label = <<B>STAGE 2 &middot; EXPANDED MENDELIAN RANDOMIZATION</B><BR ALIGN="CENTER"/>
              <FONT POINT-SIZE="10">
              117 candidates &#8594; 112 with instruments<BR/>
              Bonferroni P &lt; 4.27e-4 &middot; Steiger &middot; Reverse MR<BR/>
              <B>4 Tier 1 hits: RDH5, CD55, CTNNB1, FBN1</B> + TGFB1 = <B>5 anchors</B>
              </FONT>>,
       fillcolor = "#FCEBE0", color = "#C77B65"]

  /* STAGE 3: NEW */
  valid [label = <<B>STAGE 3 &middot; VALIDATION LAYER (6-fold)</B><BR ALIGN="CENTER"/>
                <FONT POINT-SIZE="10">
                (1) CREAM replication (R+L eye) &middot; (2) Bayesian colocalization<BR/>
                (3) 3-prior sensitivity &middot; (4) GWAS Catalog PheWAS (1.1M assoc)<BR/>
                (5) Phase A2 multi-tissue specificity &middot; (6) TGFB1 MVMR (93.8% direct)
                </FONT>>,
         fillcolor = "#E5F4E8", color = "#5A9B6A"]

  /* STAGE 4: HIGHLIGHT */
  tier [label = <<B>STAGE 4 &middot; TIER CLASSIFICATION</B><BR ALIGN="CENTER"/>
               <FONT POINT-SIZE="10">
               <B>Tier A (colocalization-supported):</B><BR/>
               RDH5 (PP.H4 = 0.991, robust) &middot; CD55 (PP.H4 = 0.801, prior-dependent)<BR/>
               <B>Tier B (distinct variants):</B><BR/>
               TGFB1 (PP.H1 = 0.944) &middot; CTNNB1 (PP.H3 = 0.767) &middot; FBN1 (PP.H1 = 0.702)
               </FONT>>,
        fillcolor = "#FFF8DC", color = "#B59B3F", penwidth = 2.0, height = 1.7]

  /* STAGE 5: v1 layer */
  dock [label = <<B>STAGE 5 &middot; MOLECULAR DOCKING</B>  <FONT COLOR="#A37347" POINT-SIZE="9"><I>(v1 layer)</I></FONT><BR ALIGN="CENTER"/>
              <FONT POINT-SIZE="10">
              4&times;4 affinity matrix:<BR/>
              Atropine / Scopolamine / Tropicamide / Caffeine<BR/>
              &times; 5BRK / 3KFD / 3KYS / 5CXV (Hippo PPI interfaces)
              </FONT>>,
        fillcolor = "#F5E8DC", color = "#A37347"]

  /* Conclusion */
  conclusion [label = <<B>ATROPINE-MOTIVATED GENETIC ANCHOR MAP</B><BR ALIGN="CENTER"/>
                     <FONT POINT-SIZE="10">
                     RDH5 + CD55 + TGFB1 / CTNNB1 / FBN1 axis<BR/>
                     <B>Atropine direct molecular target: UNRESOLVED</B>  <I>(honest disclosure)</I><BR/>
                     Future: tissue-specific (retinal) eQTL validation
                     </FONT>>,
              fillcolor = "#FFDDDD", color = "#C04040", penwidth = 1.8, height = 1.4]

  /* Edges */
  data -> network
  data -> emr [style = dashed, label = "IV: cis-eQTL", fontcolor = "gray30"]
  network -> emr [label = "Constrained candidates", fontcolor = "gray30"]
  emr -> valid
  valid -> tier
  tier -> dock [label = "Tier B TGFB1", fontcolor = "gray30"]
  tier -> conclusion
  dock -> conclusion
}
'

g <- grViz(fig1_dot_v2)

svg_path <- file.path(OUT_DIR, "Figure1_workflow_v2.svg")
png_path <- file.path(OUT_DIR, "Figure1_workflow_v2.png")
pdf_path <- file.path(OUT_DIR, "Figure1_workflow_v2.pdf")

svg_xml <- export_svg(g)
writeLines(svg_xml, svg_path)
cat(sprintf("  SVG: %s\n", svg_path))

rsvg::rsvg_png(svg_path, file = png_path, width = 2800)
cat(sprintf("  PNG (2800px): %s\n", png_path))

rsvg::rsvg_pdf(svg_path, file = pdf_path)
cat(sprintf("  PDF: %s\n", pdf_path))

cat("\n===== File sizes =====\n")
for (f in c(svg_path, png_path, pdf_path)) {
  if (file.exists(f)) {
    cat(sprintf("  %s : %.1f KB\n", basename(f), round(file.size(f)/1024, 1)))
  }
}

cat("\n===== Done =====\n")
