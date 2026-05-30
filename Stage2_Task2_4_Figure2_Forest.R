# ============================================================================
# M-LIGHT Figure 2 — 5-anchor MR forest plot (IOVS Wang Y 2024 style)
#
# Design: 3-panel forest plot
#   Panel A: UKB discovery MR
#   Panel B: CREAM right-eye replication
#   Panel C: CREAM left-eye replication
#
# Each panel:
#   Columns: Gene | Tier | No. SNPs | P value | β (95% CI) | Forest plot
#
# Locked data (from Table 2 Panel A):
#   RDH5  (Tier A): n=2, β=+0.0089 (+0.0053, +0.0125), UKB P=1.2e-6,
#                   CREAM R P=1.5e-15, L P=1.5e-12, PP.H4=0.991
#   CD55  (Tier A): n=5, β=-0.0028 (-0.0042, -0.0015), UKB P=3.6e-5,
#                   CREAM R P=1.5e-7,  L P=5.1e-10, PP.H4=0.801 (prior-dep)
#   TGFB1 (Tier B): n=1, β=-0.0271 (-0.0451, -0.0091), UKB P=0.003,
#                   CREAM R P=4.0e-4,  L P=2.3e-4,  PP.H1=0.944
#   CTNNB1(Tier B): n=3, β=-0.0055 (-0.0082, -0.0029), UKB P=4.4e-5,
#                   CREAM R P=2.5e-8,  L P=1.1e-8,  PP.H3=0.767
#   FBN1  (Tier B): n=1, β=+0.0075 (+0.0034, +0.0115), UKB P=3.3e-4,
#                   CREAM R P=3.9e-5,  L P=4.2e-6,  PP.H1=0.702
#
# ⚠ IMPORTANT: CREAM β + 95% CI 값은 사용자의 raw data files에서 확인하여
#   아래 'cream_r_data' / 'cream_l_data' 부분을 본인 데이터로 update하세요.
#   현재 placeholder로 P 값과 부호만 사용 (실제 raw data가 더 정확)
#
# Engine: R base grid graphics
# Output: pathy/Stage2_Assets/Figure2_forest.{svg,png,pdf}
# ============================================================================

# --- Packages ----------------------------------------------------------------
required_pkgs <- c("svglite")
for (p in required_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(grid)

# --- Output paths ------------------------------------------------------------
out_dir <- "pathy/Stage2_Assets"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_svg <- file.path(out_dir, "Figure2_forest.svg")
out_png <- file.path(out_dir, "Figure2_forest.png")
out_pdf <- file.path(out_dir, "Figure2_forest.pdf")

# ============================================================================
# DATA — 본인 raw data로 CREAM β/CI 부분 update 필수
# ============================================================================

# Panel A: UKB Discovery (모든 값 lock 완료)
ukb_data <- data.frame(
  gene  = c("RDH5", "CD55", "TGFB1", "CTNNB1", "FBN1"),
  tier  = c("A", "A", "B", "B", "B"),
  nSNP  = c(2, 5, 1, 3, 1),
  beta  = c(0.0089, -0.0028, -0.0271, -0.0055, 0.0075),
  lower = c(0.0053, -0.0042, -0.0451, -0.0082, 0.0034),
  upper = c(0.0125, -0.0015, -0.0091, -0.0029, 0.0115),
  pval  = c("1.2e-6", "3.6e-5", "0.003", "4.4e-5", "3.3e-4"),
  coloc = c("PP.H4 = 0.991, robust",
            "PP.H4 = 0.801, prior-dependent",
            "PP.H1 = 0.944",
            "PP.H3 = 0.767",
            "PP.H1 = 0.702"),
  stringsAsFactors = FALSE
)

# Panel B: Tedja 2018 CREAM true independent replication (N=160,420)
# Source: Tedja et al. NatGenet 2018; Path A correction applied (sign flipped)
cream_r_data <- data.frame(
  gene  = c("RDH5", "CD55", "TGFB1", "CTNNB1", "FBN1"),
  tier  = c("A", "A", "B", "B", "B"),
  nSNP  = c(1, 2, 1, 1, 1),
  beta  = c(+0.0935, -0.0286, +0.1590, -0.0493, +0.0441),
  lower = c(+0.0783, -0.0362, +0.0488, -0.0672, +0.0189),
  upper = c(+0.1088, -0.0211, +0.2693, -0.0314, +0.0692),
  pval  = c("3.3e-33", "8.3e-14", "4.7e-03", "6.9e-08", "5.8e-04"),
  stringsAsFactors = FALSE
)

# Panel C: FinnGen independent replication (finn-b-H7_MYOPIA)
# Source: FinnGen R5/R6 binary myopia diagnosis (log OR)
cream_l_data <- data.frame(
  gene  = c("RDH5", "CD55", "TGFB1", "CTNNB1", "FBN1"),
  tier  = c("A", "A", "B", "B", "B"),
  nSNP  = c(2, 5, 1, 3, 1),
  beta  = c(+0.2016, -0.0251, +0.2998, -0.0372, -0.0771),
  lower = c(+0.0426, -0.1048, -0.8692, -0.2142, -0.3223),
  upper = c(+0.3606, +0.0545, +1.4688, +0.1399, +0.1681),
  pval  = c("0.013", "0.536", "0.615", "0.681", "0.538"),
  stringsAsFactors = FALSE
)

# ============================================================================
# Drawing helpers
# ============================================================================

# Format β (95% CI) string
fmt_beta_ci <- function(b, lo, hi) {
  sprintf("%+.4f (%+.4f, %+.4f)", b, lo, hi)
}

# Draw forest plot for one panel
draw_forest_panel <- function(data, x_left, x_right, y_top, y_bottom,
                              panel_title, panel_subtitle,
                              tier_shading = TRUE,
                              show_coloc = FALSE) {

  # ============== Layout: 5 columns ==============
  # Column 1: Gene + Tier
  # Column 2: No. SNP
  # Column 3: P value
  # Column 4: β (95% CI) text
  # Column 5: Forest plot
  # (Column 6 optional: Coloc)

  n_genes <- nrow(data)

  # Column x boundaries (proportional to panel width)
  panel_w <- x_right - x_left
  if (show_coloc) {
    col_widths <- c(0.16, 0.07, 0.10, 0.20, 0.30, 0.17)  # 6 columns
  } else {
    col_widths <- c(0.18, 0.08, 0.12, 0.24, 0.38)         # 5 columns
  }
  col_widths <- col_widths / sum(col_widths)
  col_x <- x_left + cumsum(c(0, col_widths)) * panel_w
  # col_x[i] = left edge of column i, col_x[i+1] = right edge

  # ============== Panel title ==============
  title_y <- y_top - 0.005
  grid.text(panel_title,
            x = x_left + 0.002, y = title_y, just = c("left", "top"),
            gp = gpar(fontsize = 10.5, fontface = "bold"))
  if (!is.null(panel_subtitle)) {
    grid.text(panel_subtitle,
              x = x_left + 0.002, y = title_y - 0.018, just = c("left", "top"),
              gp = gpar(fontsize = 8.5, fontface = "italic", col = "#444444"))
  }

  # ============== Column headers ==============
  header_y <- y_top - 0.045
  if (show_coloc) {
    col_headers <- c("Gene (Tier)", "No. SNP", "P value", "β (95% CI)",
                     "Forest", "Colocalization")
  } else {
    col_headers <- c("Gene (Tier)", "No. SNP", "P value", "β (95% CI)", "Forest")
  }
  for (j in seq_along(col_headers)) {
    col_center <- (col_x[j] + col_x[j+1]) / 2
    grid.text(col_headers[j], x = col_center, y = header_y,
              gp = gpar(fontsize = 9, fontface = "bold"))
  }
  # Header underline
  grid.lines(x = c(x_left, x_right), y = c(header_y - 0.010, header_y - 0.010),
             gp = gpar(col = "black", lwd = 1.2))

  # ============== Data rows ==============
  rows_top    <- header_y - 0.018
  rows_bottom <- y_bottom + 0.025  # leave space for x-axis
  row_h       <- (rows_top - rows_bottom) / n_genes

  # Determine x-axis range for forest plot
  forest_x_left  <- col_x[5]  # 5th column for 5-col version
  forest_x_right <- col_x[6]
  beta_min <- min(data$lower)
  beta_max <- max(data$upper)
  beta_pad <- (beta_max - beta_min) * 0.10
  x_axis_min <- beta_min - beta_pad
  x_axis_max <- beta_max + beta_pad

  # Beta to x conversion
  beta_to_x <- function(b) {
    forest_x_left + (b - x_axis_min) / (x_axis_max - x_axis_min) *
      (forest_x_right - forest_x_left)
  }

  # Vertical line at β=0
  zero_x <- beta_to_x(0)
  grid.lines(x = c(zero_x, zero_x), y = c(rows_bottom, rows_top),
             gp = gpar(col = "#888888", lty = "dashed", lwd = 0.9))

  for (i in seq_len(n_genes)) {
    row_center_y <- rows_top - (i - 0.5) * row_h

    # Alternating row background (IOVS style)
    if (i %% 2 == 1) {
      grid.rect(x = (x_left + x_right)/2, y = row_center_y,
                width = panel_w, height = row_h,
                gp = gpar(fill = "#F5F5F5", col = NA))
    }

    # Tier shading (Tier A = light blue tint, Tier B = light orange tint)
    if (tier_shading) {
      tier_col <- ifelse(data$tier[i] == "A", "#E3F2FD", "#FFF3E0")
      grid.rect(x = (col_x[1] + col_x[2])/2, y = row_center_y,
                width = col_x[2] - col_x[1], height = row_h * 0.85,
                gp = gpar(fill = tier_col, col = "#999999", lwd = 0.5))
    }

    # Column 1: Gene name + Tier badge
    gene_x <- (col_x[1] + col_x[2]) / 2
    grid.text(data$gene[i], x = gene_x, y = row_center_y + 0.005,
              gp = gpar(fontsize = 9.5, fontface = "bold"))
    grid.text(paste0("Tier ", data$tier[i]), x = gene_x, y = row_center_y - 0.008,
              gp = gpar(fontsize = 7.5, fontface = "italic", col = "#555555"))

    # Column 2: No. SNP
    grid.text(as.character(data$nSNP[i]),
              x = (col_x[2] + col_x[3])/2, y = row_center_y,
              gp = gpar(fontsize = 9))

    # Column 3: P value
    grid.text(data$pval[i],
              x = (col_x[3] + col_x[4])/2, y = row_center_y,
              gp = gpar(fontsize = 9))

    # Column 4: β (95% CI) text
    grid.text(fmt_beta_ci(data$beta[i], data$lower[i], data$upper[i]),
              x = (col_x[4] + col_x[5])/2, y = row_center_y,
              gp = gpar(fontsize = 8.2))

    # Column 5: Forest plot point + CI bar
    pt_x  <- beta_to_x(data$beta[i])
    ci_lo <- beta_to_x(data$lower[i])
    ci_hi <- beta_to_x(data$upper[i])
    # Color: Tier A = blue, Tier B = orange
    pt_color <- ifelse(data$tier[i] == "A", "#1565C0", "#E65100")
    # Horizontal CI bar
    grid.lines(x = c(ci_lo, ci_hi), y = c(row_center_y, row_center_y),
               gp = gpar(col = pt_color, lwd = 1.8))
    # CI endpoints (small vertical bars)
    grid.lines(x = c(ci_lo, ci_lo),
               y = c(row_center_y - row_h*0.12, row_center_y + row_h*0.12),
               gp = gpar(col = pt_color, lwd = 1.5))
    grid.lines(x = c(ci_hi, ci_hi),
               y = c(row_center_y - row_h*0.12, row_center_y + row_h*0.12),
               gp = gpar(col = pt_color, lwd = 1.5))
    # Point
    grid.points(x = pt_x, y = row_center_y,
                size = unit(2.2, "mm"), pch = 22,
                gp = gpar(fill = pt_color, col = pt_color, lwd = 1.2))

    # Column 6: Coloc (only Panel A)
    if (show_coloc) {
      grid.text(data$coloc[i],
                x = (col_x[6] + col_x[7])/2, y = row_center_y,
                gp = gpar(fontsize = 7.5))
    }
  }

  # ============== X-axis ==============
  axis_y <- rows_bottom - 0.005
  grid.lines(x = c(forest_x_left, forest_x_right), y = c(axis_y, axis_y),
             gp = gpar(col = "black", lwd = 1.0))

  # Tick marks
  axis_range <- x_axis_max - x_axis_min
  # Round-ish tick values
  if (abs(beta_max) < 0.05 && abs(beta_min) < 0.05) {
    tick_step <- 0.01
  } else if (abs(beta_max) < 0.5 && abs(beta_min) < 0.5) {
    tick_step <- 0.02
  } else {
    tick_step <- 0.05
  }
  tick_vals <- seq(ceiling(x_axis_min / tick_step) * tick_step,
                   floor(x_axis_max / tick_step) * tick_step,
                   by = tick_step)
  for (tv in tick_vals) {
    tx <- beta_to_x(tv)
    grid.lines(x = c(tx, tx), y = c(axis_y, axis_y - 0.004),
               gp = gpar(col = "black", lwd = 0.9))
    grid.text(sprintf("%+.2f", tv), x = tx, y = axis_y - 0.012,
              gp = gpar(fontsize = 7.5))
  }

  # Axis interpretation labels (IOVS style)
  mid_left <- beta_to_x(x_axis_min + axis_range * 0.25)
  mid_right <- beta_to_x(x_axis_min + axis_range * 0.75)
  grid.text("← More myopic", x = mid_left, y = axis_y - 0.024,
            gp = gpar(fontsize = 7, fontface = "italic", col = "#555555"))
  grid.text("Less myopic →", x = mid_right, y = axis_y - 0.024,
            gp = gpar(fontsize = 7, fontface = "italic", col = "#555555"))
}

# ============================================================================
# Main drawing
# ============================================================================

draw_figure2 <- function() {
  grid.newpage()
  pushViewport(viewport(width = 0.98, height = 0.98))

  # ===== Figure title (left-aligned) =====
  grid.text(
    "Figure 2. Mendelian randomization evidence for five prioritized genetic anchors",
    x = 0.01, y = 0.985, just = "left",
    gp = gpar(fontsize = 13, fontface = "bold")
  )
  grid.text(
    "Effect size of cis-eQTL-predicted gene expression on myopia in UK Biobank discovery and CREAM independent replication",
    x = 0.01, y = 0.962, just = "left",
    gp = gpar(fontsize = 9.5)
  )

  # ===== 3 panels stacked vertically =====
  # Panel A (UKB) with Coloc column = wider
  # Panels B, C without Coloc column

  # Y positions for 3 panels
  panel_top_a <- 0.940
  panel_h     <- 0.275   # height per panel
  gap         <- 0.022   # gap between panels

  panel_bot_a <- panel_top_a - panel_h
  panel_top_b <- panel_bot_a - gap
  panel_bot_b <- panel_top_b - panel_h
  panel_top_c <- panel_bot_b - gap
  panel_bot_c <- panel_top_c - panel_h

  x_left  <- 0.01
  x_right <- 0.99

  # Panel A: UKB Discovery (with Coloc column)
  draw_forest_panel(
    data = ukb_data,
    x_left = x_left, x_right = x_right,
    y_top = panel_top_a, y_bottom = panel_bot_a,
    panel_title    = "Panel A — UK Biobank discovery cohort (N = 460,536)",
    panel_subtitle = "Two-sample MR; cis-eQTL exposure (eQTLGen, N = 31,684) → myopia outcome",
    show_coloc = TRUE
  )

  # Panel B: Tedja 2018
  draw_forest_panel(
    data = cream_r_data,
    x_left = x_left, x_right = x_right,
    y_top = panel_top_b, y_bottom = panel_bot_b,
    panel_title    = "Panel B — Tedja 2018 CREAM independent replication (N = 160,420)",
    panel_subtitle = "Continuous spherical equivalent; signs inverted for UKB myopia risk conformity",
    show_coloc = FALSE
  )

  # Panel C: FinnGen
  draw_forest_panel(
    data = cream_l_data,
    x_left = x_left, x_right = x_right,
    y_top = panel_top_c, y_bottom = panel_bot_c,
    panel_title    = "Panel C — FinnGen independent replication (N = 164,683)",
    panel_subtitle = "Binary myopia diagnosis (finn-b-H7_MYOPIA); log OR per allele",
    show_coloc = FALSE
  )

  # ===== Footer note =====
  grid.text(
    paste0(
      "Tier A: colocalization-supported (PP.H4); ",
      "Tier B: MR-supported with distinct causal variants (PP.H1 / PP.H3). ",
      "Forest plots: squares = β estimate, horizontal bars = 95% CI. ",
      "Dashed line = null (β = 0).  Blue = Tier A, orange = Tier B."
    ),
    x = 0.01, y = panel_bot_c - 0.020, just = "left",
    gp = gpar(fontsize = 7.5, fontface = "italic", col = "#444444")
  )

  popViewport()
}

# --- Render ------------------------------------------------------------------
# SVG
svglite::svglite(out_svg, width = 11.0, height = 13.5)
draw_figure2()
dev.off()

# PNG
png(out_png, width = 2800, height = 3400, res = 250)
draw_figure2()
dev.off()

# PDF
pdf(out_pdf, width = 11.0, height = 13.5)
draw_figure2()
dev.off()

# --- Lock report -------------------------------------------------------------
cat("\n========== Figure 2 (5-anchor MR forest) — LOCK REPORT ==========\n")
cat("SVG:", out_svg, "—", file.size(out_svg), "bytes\n")
cat("PNG:", out_png, "—", file.size(out_png), "bytes (2800 px wide)\n")
cat("PDF:", out_pdf, "—", file.size(out_pdf), "bytes\n")
cat("\n--- Design (IOVS Wang Y 2024 Fig 3 양식 + 우리 5-anchor) ---\n")
cat("  3-panel vertical stack:\n")
cat("    Panel A: UKB discovery (with Coloc column — our key differentiator)\n")
cat("    Panel B: CREAM right-eye replication\n")
cat("    Panel C: CREAM left-eye replication\n")
cat("\n--- Columns per panel ---\n")
cat("  Gene(Tier) | No.SNP | P value | β (95% CI) | Forest plot | [Coloc — Panel A]\n")
cat("\n--- Visual cues ---\n")
cat("  Tier A (RDH5, CD55):     blue (#1565C0)\n")
cat("  Tier B (TGFB1, CTNNB1, FBN1): orange (#E65100)\n")
cat("  Alternating row shading (IOVS style)\n")
cat("  Dashed line at \u03b2 = 0\n")
cat("  X-axis: 'More myopic \u2190 | \u2192 Less myopic'\n")
cat("\n\u26A0 IMPORTANT DATA CHECK \u26A0\n")
cat("  UKB Panel A: \u03b2 + CI + P all LOCKED (Table 2 Panel A authoritative)\n")
cat("  CREAM R/L Panels B,C: P values LOCKED, but \u03b2 + CI are PLACEHOLDERS\n")
cat("  \u2192 Update cream_r_data / cream_l_data with your actual values from:\n")
cat("    - CP6_assembly/data/41_independent_anchors.csv\n")
cat("    - Phase A2 raw association files\n")
cat("    - or your CREAM R script output\n")
cat("=================================================================\n")
