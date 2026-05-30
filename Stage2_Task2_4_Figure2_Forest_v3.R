# ============================================================================
# M-LIGHT Figure 2 v3 — 5-Anchor Forest Plot (3 panels)
# Created: May 14, 2026
#
# CRITICAL: All numbers read DIRECTLY from disk csv. Zero hardcode.
#
# DATA SOURCES (all confirmed present on disk):
#   Panel A: pathy/Stage2_Assets/Table2_v2_PanelA_5anchor_MR_Coloc.csv
#            (Beta_95CI string -> regex parse beta/ci_low/ci_up)
#   Panel B: pathy/Stage2_Assets/Tedja_5anchor_MR_PathA_aligned.csv
#            (columns: beta_aligned, se, ci_lo, ci_hi, pval)
#   Panel C: pathy/Stage2_Assets/PathD_FinnGen_5anchor_MR.csv
#            (columns: log_OR, se, log_OR_ci_lo, log_OR_ci_hi, pval)
#
# DESIGN:
#   - Tier A (RDH5, CD55): bold vivid red, filled square
#   - Tier B (TGFB1, CTNNB1, FBN1): muted dark blue, filled circle
#   - Panel B TGFB1: gray open circle (proxy rs34503210 r2=0.83 honest disclosure)
#   - Panel C all: light gray (underpowered sensitivity, transparent)
#   - Discordant direction in Panel C (RDH5): orange dashed CI line
#
# OUTPUT:
#   pathy/Stage2_Assets/Figure2_forest_v3.{svg,png,pdf}
#   pathy/Stage2_Assets/Figure2_forest_v3_audit.csv  (15 rows for verification)
# ============================================================================

# --- Packages ----------------------------------------------------------------
for (p in c("data.table", "svglite")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(data.table)
library(grid)

# --- Paths -------------------------------------------------------------------
ROOT     <- "C:/Projectbulid/Myopia"
ASSETS   <- file.path(ROOT, "pathy/Stage2_Assets")
OUT_BASE <- file.path(ASSETS, "Figure2_forest_v3")

PANEL_A_PATH <- file.path(ASSETS, "Table2_v2_PanelA_5anchor_MR_Coloc.csv")
PANEL_B_PATH <- file.path(ASSETS, "Tedja_5anchor_MR_PathA_aligned.csv")
PANEL_C_PATH <- file.path(ASSETS, "PathD_FinnGen_5anchor_MR.csv")

stopifnot(
  "Panel A csv missing" = file.exists(PANEL_A_PATH),
  "Panel B csv missing" = file.exists(PANEL_B_PATH),
  "Panel C csv missing" = file.exists(PANEL_C_PATH)
)

# --- Anchor order + Tier mapping ---------------------------------------------
ANCHORS    <- c("RDH5", "CD55", "TGFB1", "CTNNB1", "FBN1")
TIER       <- c(RDH5 = "A", CD55 = "A", TGFB1 = "B", CTNNB1 = "B", FBN1 = "B")
gene_order <- ANCHORS  # Tier A first, then Tier B

# --- Colors ------------------------------------------------------------------
COLOR_TIER_A     <- "#C0392B"   # vivid red
COLOR_TIER_B     <- "#34495E"   # muted dark blue
COLOR_PROXY      <- "#7F8C8D"   # mid gray — Panel B TGFB1 proxy
COLOR_FINN       <- "#BDC3C7"   # light gray — all FinnGen
COLOR_DISCORDANT <- "#E67E22"   # orange — discordant direction
COLOR_AXIS       <- "#000000"
COLOR_NULL_LINE  <- "#999999"

# ============================================================================
# Step 1 — Panel A from Table2_v2_PanelA csv
# ============================================================================
cat("\n===== Step 1: Panel A — UKB Discovery =====\n")
A_raw <- fread(PANEL_A_PATH)
cat("Columns:", paste(colnames(A_raw), collapse = ", "), "\n")
print(A_raw)

# Parse Beta_95CI: "0.0089 (0.0053, 0.0125)" -> beta=0.0089, ci_low=0.0053, ci_up=0.0125
parse_beta_ci <- function(s) {
  # Remove quotes if any
  s <- gsub('"', '', s)
  m <- regmatches(s, regexec("(-?\\d*\\.?\\d+)\\s*\\(\\s*(-?\\d*\\.?\\d+)\\s*,\\s*(-?\\d*\\.?\\d+)\\s*\\)", s))[[1]]
  if (length(m) != 4) {
    return(c(NA_real_, NA_real_, NA_real_))
  }
  as.numeric(m[2:4])
}

panel_A <- A_raw[Gene %in% ANCHORS, .(Gene, Beta_95CI, UKB_P)]
parsed <- t(sapply(panel_A$Beta_95CI, parse_beta_ci))
panel_A[, beta   := as.numeric(parsed[, 1])]
panel_A[, ci_low := as.numeric(parsed[, 2])]
panel_A[, ci_up  := as.numeric(parsed[, 3])]
panel_A[, se     := (ci_up - ci_low) / (2 * 1.96)]
panel_A[, pval   := as.numeric(UKB_P)]
panel_A[, gene   := Gene]
panel_A <- panel_A[, .(gene, beta, se, ci_low, ci_up, pval)]
panel_A[, cohort := "UKB Discovery"]
panel_A[, is_proxy := FALSE]
panel_A[, is_discordant := FALSE]
cat("\nPanel A parsed:\n")
print(panel_A)
stopifnot("Panel A missing anchors" = all(ANCHORS %in% panel_A$gene))
stopifnot("Panel A has NA beta" = all(!is.na(panel_A$beta)))

# ============================================================================
# Step 2 — Panel B from Tedja_5anchor_MR_PathA_aligned csv
# ============================================================================
cat("\n===== Step 2: Panel B — Tedja 2018 Path A =====\n")
B_raw <- fread(PANEL_B_PATH)
cat("Columns:", paste(colnames(B_raw), collapse = ", "), "\n")
print(B_raw)

panel_B <- B_raw[gene %in% ANCHORS, .(
  gene,
  beta   = as.numeric(beta_aligned),
  se     = as.numeric(se),
  ci_low = as.numeric(ci_lo),
  ci_up  = as.numeric(ci_hi),
  pval   = as.numeric(pval)
)]
panel_B[, cohort := "Tedja 2018 (CREAM+23andMe)"]
panel_B[, is_proxy := gene == "TGFB1"]   # TGFB1 used LD proxy rs34503210 (r2=0.83)
panel_B[, is_discordant := FALSE]
cat("\nPanel B assembled:\n")
print(panel_B)
stopifnot("Panel B missing anchors" = all(ANCHORS %in% panel_B$gene))

# ============================================================================
# Step 3 — Panel C from PathD_FinnGen_5anchor_MR csv
# ============================================================================
cat("\n===== Step 3: Panel C — FinnGen sensitivity =====\n")
C_raw <- fread(PANEL_C_PATH)
cat("Columns:", paste(colnames(C_raw), collapse = ", "), "\n")
print(C_raw)

panel_C <- C_raw[gene %in% ANCHORS, .(
  gene,
  beta   = as.numeric(log_OR),
  se     = as.numeric(se),
  ci_low = as.numeric(log_OR_ci_lo),
  ci_up  = as.numeric(log_OR_ci_hi),
  pval   = as.numeric(pval)
)]
panel_C[, cohort := "FinnGen H7_MYOPIA (underpowered)"]
panel_C[, is_proxy := FALSE]

# Check direction discordance vs Panel A (per gene)
# Discordant if UKB beta sign != FinnGen beta sign AND FinnGen P < 0.05
ukb_sign <- setNames(sign(panel_A$beta), panel_A$gene)
panel_C[, is_discordant := {
  ukb_s  <- ukb_sign[gene]
  finn_s <- sign(beta)
  !is.na(ukb_s) & !is.na(finn_s) & (ukb_s != finn_s) & (pval < 0.05)
}]
cat("\nPanel C assembled:\n")
print(panel_C)
stopifnot("Panel C missing anchors" = all(ANCHORS %in% panel_C$gene))

# ============================================================================
# Step 4 — Combine and save audit
# ============================================================================
all_panels <- rbindlist(list(
  cbind(panel_A, panel = "A"),
  cbind(panel_B, panel = "B"),
  cbind(panel_C, panel = "C")
), fill = TRUE)
all_panels[, tier := TIER[gene]]
setcolorder(all_panels, c("panel", "gene", "tier", "beta", "se", "ci_low", "ci_up",
                          "pval", "cohort", "is_proxy", "is_discordant"))

audit_path <- paste0(OUT_BASE, "_audit.csv")
fwrite(all_panels, audit_path)
cat("\n===== Audit dataframe saved:", audit_path, "=====\n")
cat("\nFull assembled data (15 rows):\n")
print(all_panels)

# ============================================================================
# Step 5 — Forest plot rendering
# ============================================================================

# Helper: format P value compactly
fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 1e-100) return("<1e-100")
  if (p < 1e-4)  return(sprintf("%.1e", p))
  if (p < 0.01)  return(sprintf("%.3f", p))
  sprintf("%.3f", p)
}

# Helper: choose color
choose_color <- function(gene, tier, is_proxy, is_discordant, panel_id) {
  if (panel_id == "C") return(COLOR_FINN)  # all FinnGen gray
  if (is_proxy)        return(COLOR_PROXY)
  if (is_discordant)   return(COLOR_DISCORDANT)
  if (tier == "A")     return(COLOR_TIER_A)
  return(COLOR_TIER_B)
}

# Draw a single panel given its data and y-range in figure coordinates
draw_panel <- function(panel_dt, panel_id, panel_title, panel_subtitle, x_label,
                       y_top_frac, y_bot_frac) {
  # Data x-axis bounds (panel-specific, must include 0)
  x_axis_min <- min(0, panel_dt$ci_low, na.rm = TRUE)
  x_axis_max <- max(0, panel_dt$ci_up,  na.rm = TRUE)
  # Add small margin
  x_margin <- (x_axis_max - x_axis_min) * 0.05
  x_axis_min <- x_axis_min - x_margin
  x_axis_max <- x_axis_max + x_margin
  data_w <- x_axis_max - x_axis_min
  if (data_w <= 0) data_w <- 1e-6

  # Figure coordinates for this panel
  panel_y_top    <- y_top_frac
  panel_y_bot    <- y_bot_frac
  panel_height   <- panel_y_top - panel_y_bot

  # Panel inner layout (positions within figure 0-1 normalized)
  # Left: gene label column.  Middle: forest plot.  Right: numbers column.
  label_col_x    <- 0.16   # right edge of gene label column
  forest_left    <- 0.20
  forest_right   <- 0.66
  numbers_col_x  <- 0.68   # left edge of numbers column

  # Inside-panel y zones
  inset_top      <- 0.85    # of panel_height
  inset_bot      <- 0.18
  title_y_frac   <- 0.94
  subtitle_y_f   <- 0.89
  axis_y_frac    <- 0.10
  xlabel_y_frac  <- 0.04

  abs_y <- function(frac) panel_y_bot + frac * panel_height

  # Panel label (A/B/C) - large bold top-left
  grid.text(panel_id, x = 0.02, y = abs_y(0.96),
            gp = gpar(fontsize = 17, fontface = "bold"), just = "left")

  # Title
  grid.text(panel_title,
            x = (forest_left + forest_right) / 2, y = abs_y(title_y_frac),
            gp = gpar(fontsize = 10.5, fontface = "bold"))
  if (nchar(panel_subtitle) > 0) {
    grid.text(panel_subtitle,
              x = (forest_left + forest_right) / 2, y = abs_y(subtitle_y_f),
              gp = gpar(fontsize = 8.2, fontface = "italic", col = "#555555"))
  }

  # x-axis line
  ax_y <- abs_y(axis_y_frac)
  grid.lines(x = c(forest_left, forest_right), y = c(ax_y, ax_y),
             gp = gpar(col = COLOR_AXIS, lwd = 1.4))

  # x -> figure coord
  x_to_fig <- function(xd) {
    forest_left + (xd - x_axis_min) / data_w * (forest_right - forest_left)
  }

  # x-axis ticks: 0, min, max
  tick_vals <- unique(c(x_axis_min + x_margin,
                        0,
                        x_axis_max - x_margin))
  tick_vals <- tick_vals[tick_vals >= x_axis_min & tick_vals <= x_axis_max]
  for (tv in tick_vals) {
    xf <- x_to_fig(tv)
    grid.lines(x = c(xf, xf), y = c(ax_y - 0.005, ax_y),
               gp = gpar(col = COLOR_AXIS, lwd = 1.0))
    grid.text(sprintf("%.3f", tv), x = xf, y = ax_y - 0.014,
              gp = gpar(fontsize = 7.5))
  }

  # Null line at 0
  x0_fig <- x_to_fig(0)
  grid.lines(x = c(x0_fig, x0_fig),
             y = c(ax_y, abs_y(inset_top + 0.02)),
             gp = gpar(col = COLOR_NULL_LINE, lwd = 0.9, lty = "dashed"))

  # x-axis label
  grid.text(x_label,
            x = (forest_left + forest_right) / 2, y = abs_y(xlabel_y_frac),
            gp = gpar(fontsize = 9))

  # Column headers (subtle)
  hdr_y <- abs_y(0.825)
  grid.text("Gene [Tier]",
            x = label_col_x, y = hdr_y,
            gp = gpar(fontsize = 8, fontface = "bold"), just = "right")
  grid.text("β (95% CI)     P",
            x = numbers_col_x, y = hdr_y,
            gp = gpar(fontsize = 8, fontface = "bold"), just = "left")

  # Data rows
  n <- length(gene_order)
  y_data_top <- abs_y(inset_top - 0.05)
  y_data_bot <- abs_y(inset_bot)
  y_step <- if (n > 1) (y_data_top - y_data_bot) / (n - 1) else 0
  y_positions <- y_data_top - (seq_len(n) - 1) * y_step

  for (i in seq_along(gene_order)) {
    g  <- gene_order[i]
    yp <- y_positions[i]
    row <- panel_dt[gene == g]
    if (nrow(row) == 0) next

    t_g          <- TIER[g]
    is_proxy_g   <- isTRUE(row$is_proxy)
    is_disc_g    <- isTRUE(row$is_discordant)
    color_g      <- choose_color(g, t_g, is_proxy_g, is_disc_g, panel_id)

    # Gene label (left)
    label_text <- sprintf("%s [%s]", g, t_g)
    grid.text(label_text,
              x = label_col_x, y = yp,
              gp = gpar(fontsize = 9.5,
                        fontface = if (t_g == "A") "bold" else "plain",
                        col = color_g),
              just = "right")

    # CI line - clip to forest area
    xL <- max(x_to_fig(row$ci_low), forest_left)
    xU <- min(x_to_fig(row$ci_up),  forest_right)
    xB <- x_to_fig(row$beta)

    # If CI extends beyond panel, draw arrow at clipped end
    ci_lty <- if (is_disc_g) "dashed" else "solid"
    grid.lines(x = c(xL, xU), y = c(yp, yp),
               gp = gpar(col = color_g, lwd = 2.0, lty = ci_lty))

    # CI caps (only if not clipped)
    if (row$ci_low >= x_axis_min) {
      grid.lines(x = c(xL, xL), y = c(yp - 0.0085, yp + 0.0085),
                 gp = gpar(col = color_g, lwd = 1.6))
    }
    if (row$ci_up <= x_axis_max) {
      grid.lines(x = c(xU, xU), y = c(yp - 0.0085, yp + 0.0085),
                 gp = gpar(col = color_g, lwd = 1.6))
    }

    # Point marker
    if (xB >= forest_left && xB <= forest_right) {
      if (is_proxy_g) {
        # open circle for proxy
        grid.circle(x = xB, y = yp, r = 0.0075,
                    gp = gpar(fill = "white", col = color_g, lwd = 1.8))
      } else if (panel_id == "C") {
        # open circle for FinnGen (underpowered)
        grid.circle(x = xB, y = yp, r = 0.0075,
                    gp = gpar(fill = "white", col = color_g, lwd = 1.5))
      } else if (t_g == "A") {
        # filled square for Tier A
        grid.rect(x = xB, y = yp, width = 0.012, height = 0.018,
                  gp = gpar(fill = color_g, col = color_g))
      } else {
        # filled circle for Tier B
        grid.circle(x = xB, y = yp, r = 0.008,
                    gp = gpar(fill = color_g, col = color_g))
      }
    }

    # Numbers column (right)
    p_str <- fmt_p(row$pval)
    txt_right <- sprintf("%+.3f (%+.3f, %+.3f)   P=%s",
                         row$beta, row$ci_low, row$ci_up, p_str)
    # Flag annotations
    if (is_proxy_g)  txt_right <- paste0(txt_right, "  [proxy]")
    if (is_disc_g)   txt_right <- paste0(txt_right, "  [discordant]")

    grid.text(txt_right,
              x = numbers_col_x, y = yp,
              gp = gpar(fontsize = 7.6, col = color_g),
              just = "left")
  }
}

render_figure2 <- function() {
  grid.newpage()
  pushViewport(viewport(width = 0.97, height = 0.98))

  # Main title
  grid.text("Figure 2. Five-anchor Mendelian randomization across UKB Discovery, Tedja 2018 external replication, and FinnGen sensitivity",
            x = 0.01, y = 0.985, just = "left",
            gp = gpar(fontsize = 12, fontface = "bold"))
  grid.text("Tier A (colocalization-supported) = RDH5, CD55  |  Tier B (MR-supported, distinct variants) = TGFB1, CTNNB1, FBN1",
            x = 0.01, y = 0.963, just = "left",
            gp = gpar(fontsize = 9))

  # Three panels stacked vertically
  draw_panel(panel_A, "A",
             "UKB Discovery — ukb-b-6353 binary self-report myopia (N = 460,536)",
             "Two-sample MR; eQTLGen blood cis-eQTL exposures; positive β = increased myopia risk on log-odds scale",
             "β (log-odds units)",
             y_top_frac = 0.95, y_bot_frac = 0.65)

  draw_panel(panel_B, "B",
             "Tedja 2018 external replication — CREAM-EUR + CREAM-ASN + 23andMe (N = 160,420)",
             "Tedja β × −1 (Path A) to align with UKB binary scale; TGFB1 uses LD proxy rs34503210 (r² = 0.83)",
             "β (UKB-aligned log-odds units)",
             y_top_frac = 0.64, y_bot_frac = 0.34)

  draw_panel(panel_C, "C",
             "FinnGen sensitivity — H7_MYOPIA binary clinical diagnosis (ncase = 1,640)",
             "Underpowered transparency layer; all points rendered in gray; orange dashed CI = direction discordant with UKB",
             "β (log-odds units)",
             y_top_frac = 0.33, y_bot_frac = 0.03)

  popViewport()
}

# --- Render to SVG / PNG / PDF -----------------------------------------------
PLOT_W_INCH <- 11
PLOT_H_INCH <- 11

out_svg <- paste0(OUT_BASE, ".svg")
out_png <- paste0(OUT_BASE, ".png")
out_pdf <- paste0(OUT_BASE, ".pdf")

svglite::svglite(out_svg, width = PLOT_W_INCH, height = PLOT_H_INCH)
render_figure2()
dev.off()

png(out_png, width = PLOT_W_INCH * 250, height = PLOT_H_INCH * 250, res = 250)
render_figure2()
dev.off()

pdf(out_pdf, width = PLOT_W_INCH, height = PLOT_H_INCH)
render_figure2()
dev.off()

# --- Lock report -------------------------------------------------------------
cat("\n========== Figure 2 v3 — LOCK REPORT ==========\n")
cat("SVG:", out_svg, "(", file.size(out_svg), "bytes)\n")
cat("PNG:", out_png, "(", file.size(out_png), "bytes)\n")
cat("PDF:", out_pdf, "(", file.size(out_pdf), "bytes)\n")
cat("Audit CSV:", audit_path, "\n")
cat("\nAll numbers from disk csv (zero hardcode):\n")
cat("  Panel A:", PANEL_A_PATH, "\n")
cat("  Panel B:", PANEL_B_PATH, "\n")
cat("  Panel C:", PANEL_C_PATH, "\n")
cat("===============================================\n")
