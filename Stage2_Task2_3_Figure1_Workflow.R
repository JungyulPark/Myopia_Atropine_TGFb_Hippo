# ============================================================================
# M-LIGHT Stage 2.3 — Figure 1: Workflow Diagram (5-stage flow)
# Output: pathy/Stage2_Assets/Figure1_workflow.svg + .png (2400px) + .pdf
# ============================================================================

# --- Packages ----------------------------------------------------------------
required_pkgs <- c("DiagrammeR", "DiagrammeRsvg", "rsvg")
for (p in required_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(DiagrammeR)
library(DiagrammeRsvg)
library(rsvg)

# --- Output paths ------------------------------------------------------------
out_dir <- "pathy/Stage2_Assets"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_svg <- file.path(out_dir, "Figure1_workflow.svg")
out_png <- file.path(out_dir, "Figure1_workflow.png")
out_pdf <- file.path(out_dir, "Figure1_workflow.pdf")

# --- Diagram (Graphviz DOT) --------------------------------------------------
# Stage 0: Data sources (cyan)
# Stage 1: Network pharmacology (blue)
# Stage 2: Expanded MR (orange)
# Stage 3: Validation (green)
# Stage 4: Tier classification (purple)
# Stage 5: Docking (red)
# Conclusion (gold)

dot <- "
digraph MLIGHT_workflow {
  graph [layout = dot, rankdir = TB, splines = ortho, nodesep = 0.5, ranksep = 0.6,
         fontname = 'Arial', bgcolor = 'white']
  node  [shape = box, style = 'filled,rounded', fontname = 'Arial', fontsize = 11,
         penwidth = 1.5, margin = '0.18,0.10']
  edge  [color = '#444444', penwidth = 1.4, arrowsize = 0.9]

  // ===== Stage 0: Data sources =====
  subgraph cluster_s0 {
    label = 'Stage 0  |  Data sources'; style = 'rounded,filled'; color = '#CCCCCC';
    fillcolor = '#F5F5F5'; fontname = 'Arial-Bold'; fontsize = 12;
    d1 [label = 'Atropine targets\\nn = 128\\n(CTD, DrugBank, ChEMBL, BindingDB)',
        fillcolor = '#B3E5FC', color = '#0277BD']
    d2 [label = 'Myopia genes\\nn = 195\\n(CTD D009216, GWAS)',
        fillcolor = '#B3E5FC', color = '#0277BD']
    d3 [label = 'eQTLGen blood\\nn = 31,684\\n(cis-eQTL)',
        fillcolor = '#B3E5FC', color = '#0277BD']
    d4 [label = 'UK Biobank GWAS\\nN = 460,536\\n(myopia, ukb-b-6353)',
        fillcolor = '#B3E5FC', color = '#0277BD']
    d5 [label = 'CREAM consortium\\nN = 542,934\\n(refractive error, independent)',
        fillcolor = '#B3E5FC', color = '#0277BD']
  }

  // ===== Stage 1: Network pharmacology =====
  subgraph cluster_s1 {
    label = 'Stage 1  |  Network pharmacology'; style = 'rounded,filled'; color = '#CCCCCC';
    fillcolor = '#F0F4FF'; fontname = 'Arial-Bold'; fontsize = 12;
    s1a [label = '47-gene intersection\\n(atropine ∩ myopia)',
         fillcolor = '#9FA8DA', color = '#283593']
    s1b [label = 'STRING PPI (≥ 0.7)\\n44 connected, 3 singletons\\n191 edges',
         fillcolor = '#9FA8DA', color = '#283593']
    s1c [label = 'Receptor → Hippo-YAP\\npath analysis\\n(≤ 4 steps)',
         fillcolor = '#9FA8DA', color = '#283593']
    s1d [label = 'Permutation null\\nP = 0.010 (10,000 perms)\\nP_combined = 0.048',
         fillcolor = '#7986CB', color = '#1A237E', fontcolor = 'white']
  }

  // ===== Stage 2: Expanded MR =====
  subgraph cluster_s2 {
    label = 'Stage 2  |  Expanded Mendelian randomization'; style = 'rounded,filled';
    color = '#CCCCCC'; fillcolor = '#FFF3E0'; fontname = 'Arial-Bold'; fontsize = 12;
    s2a [label = '117 candidate genes\\n(Hippo-YAP + receptor-class\\n+ ECM remodeling)',
         fillcolor = '#FFCC80', color = '#E65100']
    s2b [label = 'Two-sample MR\\nWald / IVW\\n(eQTLGen → UKB)',
         fillcolor = '#FFCC80', color = '#E65100']
    s2c [label = '112 with instruments\\nBonferroni α = 4.27e-4\\n→ 4 Tier 1 + TGFB1',
         fillcolor = '#FFA726', color = '#BF360C', fontcolor = 'white']
  }

  // ===== Stage 3: Validation =====
  subgraph cluster_s3 {
    label = 'Stage 3  |  Validation (Stage 1 lock × 6 tasks)'; style = 'rounded,filled';
    color = '#CCCCCC'; fillcolor = '#E8F5E9'; fontname = 'Arial-Bold'; fontsize = 12;
    v1 [label = 'Steiger directionality\\n+ reverse MR (null)',
        fillcolor = '#A5D6A7', color = '#1B5E20']
    v2 [label = 'CREAM replication\\nboth eyes',
        fillcolor = '#A5D6A7', color = '#1B5E20']
    v3 [label = 'Bayesian colocalization\\n3-prior sensitivity\\n(default / cons / lib)',
        fillcolor = '#A5D6A7', color = '#1B5E20']
    v4 [label = 'PheWAS audit\\nGWAS Catalog 5 SNPs\\n× 1.1M associations',
        fillcolor = '#A5D6A7', color = '#1B5E20']
    v5 [label = 'MVMR with height\\nTGFB1 direct 93.8%\\nSobel Z = −3.30',
        fillcolor = '#A5D6A7', color = '#1B5E20']
    v6 [label = 'Phase A2 multi-tissue\\n37 receptor genes NULL\\nacross GTEx tissues',
        fillcolor = '#A5D6A7', color = '#1B5E20']
  }

  // ===== Stage 4: Tier classification =====
  subgraph cluster_s4 {
    label = 'Stage 4  |  Tier A / B classification'; style = 'rounded,filled';
    color = '#CCCCCC'; fillcolor = '#F3E5F5'; fontname = 'Arial-Bold'; fontsize = 12;
    t_a [label = 'Tier A — coloc-supported\\nRDH5 (PP.H4 = 0.991)\\nCD55 (PP.H4 = 0.801, prior-dep.)',
         fillcolor = '#CE93D8', color = '#4A148C', fontcolor = 'white']
    t_b [label = 'Tier B — distinct variants\\nTGFB1 (PP.H1 = 0.944)\\nCTNNB1 (PP.H3 = 0.767)\\nFBN1 (PP.H1 = 0.702)',
         fillcolor = '#BA68C8', color = '#4A148C', fontcolor = 'white']
  }

  // ===== Stage 5: Docking =====
  subgraph cluster_s5 {
    label = 'Stage 5  |  Structural complementarity (in silico)'; style = 'rounded,filled';
    color = '#CCCCCC'; fillcolor = '#FFEBEE'; fontname = 'Arial-Bold'; fontsize = 12;
    dk [label = 'CB-Dock2 / FitDock\\n4 × 4 affinity matrix\\nTropane vs non-tropane\\nP = 0.004, d = −2.72',
        fillcolor = '#EF9A9A', color = '#B71C1C']
  }

  // ===== Conclusion =====
  concl [label = 'Atropine-motivated genetic anchor map\\nRDH5 + CD55 (Tier A) | TGFB1 + CTNNB1 + FBN1 (Tier B)\\nAtropine direct molecular target: UNRESOLVED',
         shape = box, style = 'filled,rounded,bold',
         fillcolor = '#FFD54F', color = '#E65100', fontsize = 12, penwidth = 2.5,
         fontname = 'Arial-Bold']

  // ===== Edges =====
  d1 -> s1a; d2 -> s1a; s1a -> s1b -> s1c -> s1d
  d2 -> s2a; s1c -> s2a; d3 -> s2b; d4 -> s2b; s2a -> s2b -> s2c
  s2c -> v1; s2c -> v2; d5 -> v2; s2c -> v3; s2c -> v4; s2c -> v5; s2c -> v6
  v1 -> t_a; v2 -> t_a; v3 -> t_a; v4 -> t_a; v5 -> t_a; v6 -> t_a
  v1 -> t_b; v2 -> t_b; v3 -> t_b; v4 -> t_b; v5 -> t_b; v6 -> t_b
  t_a -> dk; t_b -> dk
  t_a -> concl; t_b -> concl; dk -> concl
}
"

# --- Render ------------------------------------------------------------------
g <- DiagrammeR::grViz(dot)
svg_str <- DiagrammeRsvg::export_svg(g)

# Write SVG
writeLines(svg_str, out_svg)

# Convert to PNG (2400 px wide for publication)
rsvg::rsvg_png(charToRaw(svg_str), out_png, width = 2400)

# Convert to PDF (vector, for editor rebuild)
rsvg::rsvg_pdf(charToRaw(svg_str), out_pdf)

# --- Console output (lock report) --------------------------------------------
cat("\n========== Figure 1 Workflow — LOCK REPORT ==========\n")
cat("SVG:", out_svg, "—", file.size(out_svg), "bytes\n")
cat("PNG:", out_png, "—", file.size(out_png), "bytes (width 2400 px)\n")
cat("PDF:", out_pdf, "—", file.size(out_pdf), "bytes\n")
cat("\nStages embedded: 0 (data), 1 (network), 2 (expanded MR), 3 (validation × 6),\n")
cat("                 4 (Tier A/B), 5 (docking) → Conclusion\n")
cat("Conservative language preserved:\n")
cat("  - 'atropine-motivated genetic anchor map' (NOT 'drug discovery')\n")
cat("  - 'atropine direct molecular target: UNRESOLVED' (honest disclosure)\n")
cat("  - 'Tier A coloc-supported' / 'Tier B distinct variants'\n")
cat("=====================================================\n")
