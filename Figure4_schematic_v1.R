# ============================================================================
# M-LIGHT Figure 4 (NEW) — Biological Interpretation Schematic
# Created: May 19, 2026
#
# REPLACES the previous STRING network figure (now Supplementary Figure S1).
#
# This is an interpretive schematic translating the genetic evidence
# (Figures 2-3) into three biological axes. It is NOT a data plot;
# all content is verifiable from:
#   - Figure 3 colocalization tiers (RDH5 robust, CD55 prior-sensitive,
#     TGFB1/CTNNB1/FBN1 Tier B)
#   - Established gene biology (textbook molecular function)
#   - CP-1/Step5 receptor reachability (exploratory, P = 0.010 unmatched)
#
# Title: "Figure 4. Biological context of atropine-motivated myopia genetic anchors"
#
# Layout (top -> bottom):
#   1. Top box:    Atropine-motivated genetic framework
#   2. Header box: Prioritized human myopia genetic anchors
#   3. Three axis boxes:
#        Axis 1 (Tier A red): Visual-cycle / RPE  -> RDH5
#        Axis 2 (Tier A red): Complement / immune -> CD55
#        Axis 3 (Tier B navy): Scleral ECM remodeling -> TGFB1, CTNNB1, FBN1
#   4. Small box:  Exploratory receptor/Hippo network context
#   5. Conclusion strip
#
# OUTPUT:
#   pathy/Stage2_Assets/Figure4_schematic_v1.{svg,png,pdf}
# ============================================================================

if (!requireNamespace("svglite", quietly = TRUE)) install.packages("svglite")
library(grid)

ROOT     <- "C:/Projectbulid/Myopia"
ASSETS   <- file.path(ROOT, "pathy/Stage2_Assets")
OUT_BASE <- file.path(ASSETS, "Figure4_schematic_v1")

# --- Colors (IOVS clean, restrained; consistent with Figures 2-3) -----------
COL_TEXT        <- "#2C2C2C"
COL_TEXT_SOFT   <- "#555555"
COL_TIER_A      <- "#C0392B"   # red (Tier A) — consistent with Fig 2/3
COL_TIER_B      <- "#34495E"   # navy (Tier B)
COL_ARROW       <- "#888888"

# Axis fill tints (very light)
COL_AXIS1_FILL  <- "#EAF6F5"   # pale teal — visual cycle
COL_AXIS1_EDGE  <- "#16A085"
COL_AXIS2_FILL  <- "#EAF5EC"   # pale green — complement
COL_AXIS2_EDGE  <- "#27AE60"
COL_AXIS3_FILL  <- "#FDF1E7"   # pale orange — ECM remodeling
COL_AXIS3_EDGE  <- "#E67E22"

COL_TOP_FILL    <- "#F4F4F4"   # neutral light gray
COL_HEADER_FILL <- "#ECF0F1"   # light slate
COL_EXPL_FILL   <- "#F7F7F7"   # pale gray (visually weak)
COL_EXPL_EDGE   <- "#AAAAAA"
COL_CONCL_FILL  <- "#EAEEF2"   # light navy tint
COL_CONCL_EDGE  <- COL_TIER_B

# --- Geometry helpers --------------------------------------------------------
PLOT_W_INCH <- 12
PLOT_H_INCH <- 13.5

# Rounded rectangle helper
rrect <- function(x, y, w, h, fill, edge, lwd = 1.2, r = 0.012) {
  grid.roundrect(x = x, y = y, width = w, height = h,
                 r = unit(r, "snpc"),
                 gp = gpar(fill = fill, col = edge, lwd = lwd))
}

# Arrow (vertical, downward)
v_arrow <- function(x, y0, y1, col = COL_ARROW, lwd = 1.6) {
  grid.lines(x = c(x, x), y = c(y0, y1),
             arrow = arrow(length = unit(2.5, "mm"), ends = "last", type = "closed"),
             gp = gpar(col = col, lwd = lwd, fill = col))
}

# Multi-line centered text block
text_block <- function(x, y, lines, gp_list, line_h = 0.018) {
  n <- length(lines)
  y_start <- y + (n - 1) / 2 * line_h
  for (i in seq_along(lines)) {
    g <- if (length(gp_list) == 1) gp_list[[1]] else gp_list[[i]]
    grid.text(lines[i], x = x, y = y_start - (i - 1) * line_h, gp = g)
  }
}

# ============================================================================
# Render
# ============================================================================
render_fig4 <- function() {
  grid.newpage()
  pushViewport(viewport(width = 0.96, height = 0.97))

  # ===== Title =====
  grid.text("Figure 4. Biological context of atropine-motivated myopia genetic anchors",
            x = 0.02, y = 0.982, just = "left",
            gp = gpar(fontsize = 16, fontface = "bold", col = COL_TEXT))
  grid.text("Interpretive schematic translating the genetic evidence (Figures 2-3) into three biological axes.",
            x = 0.02, y = 0.960, just = "left",
            gp = gpar(fontsize = 10.5, fontface = "italic", col = COL_TEXT_SOFT))

  # ===== 1. Top box: Atropine-motivated framework =====
  TOP_Y <- 0.918
  rrect(0.5, TOP_Y, 0.42, 0.040, COL_TOP_FILL, COL_TEXT_SOFT, lwd = 1.0)
  grid.text("Atropine-motivated genetic framework",
            x = 0.5, y = TOP_Y,
            gp = gpar(fontsize = 12, fontface = "bold", col = COL_TEXT))

  v_arrow(0.5, TOP_Y - 0.022, 0.882)

  # ===== 2. Header box: Prioritized anchors =====
  HDR_Y <- 0.858
  rrect(0.5, HDR_Y, 0.52, 0.044, COL_HEADER_FILL, COL_TIER_B, lwd = 1.4)
  grid.text("Prioritized human myopia genetic anchors",
            x = 0.5, y = HDR_Y,
            gp = gpar(fontsize = 13, fontface = "bold", col = COL_TEXT))

  # Three arrows fanning down to axis boxes
  AXIS_TOP <- 0.788
  axis_cx  <- c(0.20, 0.50, 0.80)
  for (cx in axis_cx) {
    grid.lines(x = c(0.5, cx), y = c(HDR_Y - 0.024, AXIS_TOP + 0.006),
               arrow = arrow(length = unit(2.3, "mm"), ends = "last", type = "closed"),
               gp = gpar(col = COL_ARROW, lwd = 1.5, fill = COL_ARROW))
  }

  # ===== 3. Three axis boxes =====
  AXIS_W  <- 0.295
  AXIS_H  <- 0.300
  AXIS_CY <- AXIS_TOP - AXIS_H/2

  draw_axis <- function(cx, fill, edge, tier_col, tier_lwd,
                        axis_title, gene_lines, gene_col,
                        biology_lines, interp_line) {
    # Box with tier-colored outline
    rrect(cx, AXIS_CY, AXIS_W, AXIS_H, fill, tier_col, lwd = tier_lwd, r = 0.010)

    top_in <- AXIS_CY + AXIS_H/2

    # Axis title (colored band feel)
    grid.text(axis_title, x = cx, y = top_in - 0.030,
              gp = gpar(fontsize = 12, fontface = "bold", col = edge))

    # Gene name(s) — large, tier-colored
    gene_y <- top_in - 0.078
    text_block(cx, gene_y, gene_lines,
               list(gpar(fontsize = 15, fontface = "bold", col = gene_col)),
               line_h = 0.026)

    # Divider
    grid.lines(x = c(cx - AXIS_W/2 + 0.020, cx + AXIS_W/2 - 0.020),
               y = c(top_in - 0.150, top_in - 0.150),
               gp = gpar(col = "#CCCCCC", lwd = 0.8))

    # Biology labels
    bio_y <- top_in - 0.185
    text_block(cx, bio_y, biology_lines,
               list(gpar(fontsize = 9.5, col = COL_TEXT_SOFT)),
               line_h = 0.020)

    # Interpretation (italic, bottom)
    grid.text(interp_line, x = cx, y = AXIS_CY - AXIS_H/2 + 0.028,
              gp = gpar(fontsize = 9.5, fontface = "italic", col = COL_TEXT),
              just = "centre")
  }

  # Axis 1: Visual-cycle / RPE — RDH5 — Tier A robust
  draw_axis(
    cx = axis_cx[1], fill = COL_AXIS1_FILL, edge = COL_AXIS1_EDGE,
    tier_col = COL_TIER_A, tier_lwd = 2.2,
    axis_title = "Visual-cycle / RPE",
    gene_lines = c("RDH5"),
    gene_col = COL_TIER_A,
    biology_lines = c("Tier A - robust coloc", "visual cycle",
                      "retinoid metabolism", "retinal / RPE signaling"),
    interp_line = "Retinal/RPE-origin growth signal"
  )

  # Axis 2: Complement / immune — CD55 — Tier A prior-sensitive
  draw_axis(
    cx = axis_cx[2], fill = COL_AXIS2_FILL, edge = COL_AXIS2_EDGE,
    tier_col = COL_TIER_A, tier_lwd = 2.2,
    axis_title = "Complement / immune",
    gene_lines = c("CD55"),
    gene_col = COL_TIER_A,
    biology_lines = c("Tier A - prior-sensitive coloc", "complement regulation",
                      "decay-accelerating factor", "inflammation-induced myopia"),
    interp_line = "Complement-inflammatory control"
  )

  # Axis 3: Scleral ECM remodeling — TGFB1/CTNNB1/FBN1 — Tier B
  draw_axis(
    cx = axis_cx[3], fill = COL_AXIS3_FILL, edge = COL_AXIS3_EDGE,
    tier_col = COL_TIER_B, tier_lwd = 2.2,
    axis_title = "Scleral ECM remodeling",
    gene_lines = c("TGFB1 . CTNNB1", "FBN1"),
    gene_col = COL_TIER_B,
    biology_lines = c("Tier B - MR-supported", "TGF-beta / Wnt-beta-catenin",
                      "fibrillin / ECM", "scleral remodeling, axial elongation"),
    interp_line = "Remodeling & biomechanical axis"
  )

  # Convergence arrows from axes down to exploratory + conclusion
  EXPL_TOP <- 0.300
  for (cx in axis_cx) {
    grid.lines(x = c(cx, 0.5), y = c(AXIS_CY - AXIS_H/2 - 0.004, EXPL_TOP + 0.072),
               gp = gpar(col = "#CCCCCC", lwd = 1.0))
  }

  # ===== 4. Small exploratory box (visually weak) =====
  EXPL_Y <- 0.250
  rrect(0.5, EXPL_Y, 0.62, 0.094, COL_EXPL_FILL, COL_EXPL_EDGE, lwd = 1.0, r = 0.008)
  grid.text("Exploratory receptor / Hippo network context",
            x = 0.5, y = EXPL_Y + 0.032,
            gp = gpar(fontsize = 10.5, fontface = "bold", col = COL_TEXT_SOFT))
  grid.text("Muscarinic / nicotinic / adrenergic / dopaminergic receptor classes; network reachability to remodeling / Hippo nodes",
            x = 0.5, y = EXPL_Y + 0.010,
            gp = gpar(fontsize = 9, col = COL_TEXT_SOFT))
  grid.text("Unmatched permutation P = 0.010  -  hypothesis-generating only",
            x = 0.5, y = EXPL_Y - 0.010,
            gp = gpar(fontsize = 9, fontface = "italic", col = COL_TEXT_SOFT))
  grid.text("Did not resolve atropine's direct molecular target",
            x = 0.5, y = EXPL_Y - 0.030,
            gp = gpar(fontsize = 9, fontface = "italic", col = COL_TIER_A))

  v_arrow(0.5, EXPL_Y - 0.050, 0.165)

  # ===== 5. Conclusion strip =====
  CONCL_Y <- 0.110
  rrect(0.5, CONCL_Y, 0.74, 0.105, COL_CONCL_FILL, COL_CONCL_EDGE, lwd = 1.6, r = 0.008)
  grid.text("Human myopia anchor map",
            x = 0.5, y = CONCL_Y + 0.038,
            gp = gpar(fontsize = 11, fontface = "bold", col = COL_TEXT))
  grid.text("RDH5  +  CD55  +  TGFB1 / CTNNB1 / FBN1",
            x = 0.5, y = CONCL_Y + 0.016,
            gp = gpar(fontsize = 12, fontface = "bold", col = COL_TIER_B))
  grid.text("Atropine direct molecular target: unresolved",
            x = 0.5, y = CONCL_Y - 0.008,
            gp = gpar(fontsize = 10, fontface = "italic", col = COL_TIER_A))
  grid.text("Next validation: retinal / RPE and scleral functional assays",
            x = 0.5, y = CONCL_Y - 0.030,
            gp = gpar(fontsize = 10, col = COL_TEXT))

  # ===== Footnote =====
  grid.text("Tier classification from colocalization analysis (Figure 3): RDH5 robust Tier A; CD55 prior-sensitive Tier A; TGFB1, CTNNB1, FBN1 Tier B. Gene-biology axes reflect established molecular function. The exploratory receptor/Hippo network and docking analyses (Supplementary Figure S1) are hypothesis-generating and did not resolve atropine's direct molecular target.",
            x = 0.02, y = 0.022, just = "left",
            gp = gpar(fontsize = 8, fontface = "italic", col = "#888888"))

  popViewport()
}

# ============================================================================
# Render (PNG first, safe handling)
# ============================================================================
out_svg <- paste0(OUT_BASE, ".svg")
out_png <- paste0(OUT_BASE, ".png")
out_pdf <- paste0(OUT_BASE, ".pdf")

while (dev.cur() > 1) try(dev.off(), silent = TRUE)

safe_render <- function(open_fn, label) {
  cat(sprintf("\n--- Rendering %s ---\n", label))
  tryCatch({
    open_fn(); render_fig4(); dev.off()
    cat(sprintf("  [OK] %s\n", label)); TRUE
  }, error = function(e) {
    cat(sprintf("  !!! [FAIL] %s: %s\n", label, conditionMessage(e)))
    while (dev.cur() > 1) try(dev.off(), silent = TRUE); FALSE
  })
}

png_ok <- safe_render(function() png(out_png, width = PLOT_W_INCH*200,
                                     height = PLOT_H_INCH*200, res = 200), "PNG")
pdf_ok <- safe_render(function() pdf(out_pdf, width = PLOT_W_INCH,
                                     height = PLOT_H_INCH), "PDF")
svg_ok <- safe_render(function() svglite::svglite(out_svg, width = PLOT_W_INCH,
                                                  height = PLOT_H_INCH), "SVG")

cat("\n========== Figure 4 (NEW schematic) v1 — REPORT ==========\n")
cat(sprintf("PNG: %s  %s\n", if (png_ok) "[OK]" else "[FAIL]", out_png))
if (png_ok) cat(sprintf("     size: %d bytes\n", file.size(out_png)))
cat(sprintf("PDF: %s  %s\n", if (pdf_ok) "[OK]" else "[FAIL]", out_pdf))
cat(sprintf("SVG: %s  %s\n", if (svg_ok) "[OK]" else "[FAIL]", out_svg))
cat("\nDesign: 3-axis biological interpretation schematic\n")
cat("  Axis 1: Visual-cycle/RPE   -> RDH5 (Tier A robust)\n")
cat("  Axis 2: Complement/immune  -> CD55 (Tier A prior-sensitive)\n")
cat("  Axis 3: Scleral ECM        -> TGFB1/CTNNB1/FBN1 (Tier B)\n")
cat("  + exploratory receptor/Hippo box (weak)\n")
cat("  + conclusion strip\n")
cat("Previous STRING network -> Supplementary Figure S1\n")
cat("==========================================================\n")
if (png_ok) cat("\n>>> PNG generated. View it now. <<<\n")
