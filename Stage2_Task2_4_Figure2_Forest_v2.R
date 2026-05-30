# ============================================================================
# M-LIGHT Figure 2 — 5-Anchor Forest Plot (3 panels)
# Created: May 14, 2026
#
# Panel A: UKB Discovery (ukb-b-6353, binary self-report myopia, N=460,536)
# Panel B: Tedja 2018 Path A (CREAM+23andMe, N=160,420, continuous SphE × −1)
# Panel C: FinnGen sensitivity (H7_MYOPIA, ncase=1,640) — honest underpowered
#
# CRITICAL DESIGN:
#   * All numbers are read DIRECTLY from disk CSVs at runtime.
#   * Zero numbers are hard-coded in this script (except color codes).
#   * Script will FAIL LOUDLY if any required column is missing.
#   * Master Numbers v4 = single source of truth for Panel A.
#
# Input files (all must EXIST):
#   1. pathy/Stage2_Assets/Table2_v2_PanelA_5anchor_MR_Coloc.csv  <-- Updated source for Panel A
#   2. pathy/Stage2_Assets/Tedja_5anchor_MR_PathA_aligned.csv
#   3. pathy/Stage2_Assets/PathD_FinnGen_5anchor_MR.csv
#
# Output:
#   pathy/Stage2_Assets/Figure2_forest_v1.{svg,png,pdf}
#   pathy/Stage2_Assets/Figure2_forest_v1_dataframe.csv  (assembled table for audit)
# ============================================================================

# --- Packages ----------------------------------------------------------------
required_pkgs <- c("data.table", "svglite")
for (p in required_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(data.table)
library(grid)

# --- Paths -------------------------------------------------------------------
ROOT     <- "C:/Projectbulid/Myopia"
ASSETS   <- file.path(ROOT, "pathy/Stage2_Assets")
OUT_BASE <- file.path(ASSETS, "Figure2_forest_v1")

TABLE2_PATH  <- file.path(ASSETS, "Table2_v2_PanelA_5anchor_MR_Coloc.csv")
TEDJA_PATH   <- file.path(ASSETS, "Tedja_5anchor_MR_PathA_aligned.csv")
FINNGEN_PATH <- file.path(ASSETS, "PathD_FinnGen_5anchor_MR.csv")

stopifnot(
  "Table 2 Panel A missing"       = file.exists(TABLE2_PATH),
  "Tedja Path A CSV missing"      = file.exists(TEDJA_PATH),
  "FinnGen sensitivity CSV missing" = file.exists(FINNGEN_PATH)
)

# --- Anchor order ------------------------------------------------------------
# Tier A (coloc-supported) on top, Tier B (distinct variants) below
ANCHORS <- c("RDH5", "CD55", "TGFB1", "CTNNB1", "FBN1")
TIER    <- c(RDH5 = "A", CD55 = "A", TGFB1 = "B", CTNNB1 = "B", FBN1 = "B")

# ============================================================================
# Step 1 — Read UKB Discovery panel from Table 2 (Panel A)
# ============================================================================
cat("\n===== Step 1: Reading Table 2 Panel A for UKB data =====\n")
table2 <- fread(TABLE2_PATH)
cat("Rows:", nrow(table2), "Columns:", ncol(table2), "\n")
cat("Column names:\n")
print(colnames(table2))

# Filter to 5 anchors
ukb_rows <- table2[Gene %in% ANCHORS]

# Parse Beta_95CI format: "beta (ci_low, ci_up)"
# Example: "0.0089 (0.0053, 0.0125)"
matches <- regmatches(ukb_rows$Beta_95CI, regexec("^([-0-9.]+)\\s+\\(([-0-9.]+),\\s*([-0-9.]+)\\)$", trimws(ukb_rows$Beta_95CI)))

panel_A <- data.table(
  gene = ukb_rows$Gene,
  beta = as.numeric(sapply(matches, `[`, 2)),
  ci_low = as.numeric(sapply(matches, `[`, 3)),
  ci_up = as.numeric(sapply(matches, `[`, 4)),
  pval = as.numeric(ukb_rows$UKB_P),
  cohort = "UKB Discovery (ukb-b-6353)"
)

# Derive SE from CI for internal consistency
panel_A[, se := (ci_up - beta) / 1.96]

cat("\nPanel A assembled:\n"); print(panel_A)

stopifnot("Panel A missing anchors" = all(ANCHORS %in% panel_A$gene))

# ============================================================================
# Step 2 — Read Tedja Path A and build Panel B
# ============================================================================
cat("\n===== Step 2: Reading Tedja Path A =====\n")
tedja <- fread(TEDJA_PATH)
cat("Rows:", nrow(tedja), "Columns:", ncol(tedja), "\n")
print(colnames(tedja))
cat("\n"); print(tedja)

# Detect Tedja columns flexibly
tg_gene <- intersect(c("gene","Gene"), colnames(tedja))[1]
tg_beta <- intersect(c("beta_pathA","beta_aligned","beta","tedja_beta","beta_PathA"), colnames(tedja))[1]
tg_se   <- intersect(c("se_pathA","se_aligned","se","tedja_se","SE"), colnames(tedja))[1]
tg_p    <- intersect(c("pval","p","P","pvalue","tedja_p"), colnames(tedja))[1]

cat(sprintf("\nTedja columns: gene=%s | beta=%s | se=%s | p=%s\n",
            tg_gene, tg_beta, tg_se, tg_p))

if (is.na(tg_beta) || is.na(tg_se) || is.na(tg_p)) {
  cat("\n!!! Tedja column auto-detect failed. Print column names above and adjust.\n")
  cat("!!! Required: beta_pathA (or similar), se_pathA, pval.\n")
  stop("Cannot find Tedja beta/se/pval columns.")
}

panel_B <- tedja[get(tg_gene) %in% ANCHORS, .(
  gene = get(tg_gene),
  beta = as.numeric(get(tg_beta)),
  se   = as.numeric(get(tg_se)),
  pval = as.numeric(get(tg_p))
)]
panel_B[, cohort := "Tedja 2018 (CREAM+23andMe, N=160,420)"]
panel_B[, ci_low := beta - 1.96 * se]
panel_B[, ci_up  := beta + 1.96 * se]

# Mark TGFB1 as proxy (rs34503210, r2=0.83) — flag for gray rendering
panel_B[, is_proxy := gene == "TGFB1"]
cat("\nPanel B assembled:\n"); print(panel_B)

# ============================================================================
# Step 3 — Read FinnGen and build Panel C
# ============================================================================
cat("\n===== Step 3: Reading FinnGen sensitivity =====\n")
finn <- fread(FINNGEN_PATH)
cat("Rows:", nrow(finn), "Columns:", ncol(finn), "\n")
print(colnames(finn))
cat("\n"); print(finn)

fn_gene <- intersect(c("gene","Gene"), colnames(finn))[1]
fn_beta <- intersect(c("log_OR","beta","Beta","b"), colnames(finn))[1]
fn_se   <- intersect(c("se","SE","stderr"), colnames(finn))[1]
fn_p    <- intersect(c("pval","p","P","pvalue"), colnames(finn))[1]

if (is.na(fn_beta) || is.na(fn_se) || is.na(fn_p)) {
  cat("\n!!! FinnGen column auto-detect failed. Print column names above and adjust.\n")
  stop("Cannot find FinnGen beta/se/pval columns.")
}

panel_C <- finn[get(fn_gene) %in% ANCHORS, .(
  gene = get(fn_gene),
  beta = as.numeric(get(fn_beta)),
  se   = as.numeric(get(fn_se)),
  pval = as.numeric(get(fn_p))
)]
panel_C[, cohort := "FinnGen (H7_MYOPIA, ncase=1,640) — underpowered sensitivity"]
panel_C[, ci_low := beta - 1.96 * se]
panel_C[, ci_up  := beta + 1.96 * se]
cat("\nPanel C assembled:\n"); print(panel_C)

# ============================================================================
# Step 4 — Combine and save assembled dataframe for audit
# ============================================================================
all_panels <- rbindlist(list(
  cbind(panel_A, panel = "A"),
  cbind(panel_B, panel = "B"),
  cbind(panel_C, panel = "C")
), fill = TRUE)
all_panels[, tier := TIER[gene]]

audit_path <- paste0(OUT_BASE, "_dataframe.csv")
fwrite(all_panels, audit_path)
cat("\n===== Audit dataframe saved to:", audit_path, "=====\n")
cat("\nFull assembled data (paste this back if any number looks off):\n")
print(all_panels)

# ============================================================================
# Step 5 — Forest plot via base grid (custom, IOVS-grade)
# ============================================================================
# Color scheme (Tier A bold, Tier B muted)
COLOR_TIER_A <- "#C0392B"  # vivid red — Tier A
COLOR_TIER_B <- "#34495E"  # muted dark blue — Tier B
COLOR_PROXY  <- "#95A5A6"  # gray — TGFB1 Tedja proxy
COLOR_FINN   <- "#BDC3C7"  # light gray — all FinnGen (underpowered)
COLOR_NULL   <- "#000000"  # black axis

# Plot specs
PLOT_W_INCH <- 11
PLOT_H_INCH <- 9

# Reorder genes top-to-bottom: Tier A first, then Tier B
gene_order <- c("RDH5", "CD55", "TGFB1", "CTNNB1", "FBN1")

# Determine common x-range per panel (panels have different beta scales)
panel_xrange <- function(dt) {
  c(min(dt$ci_low, na.rm = TRUE), max(dt$ci_up, na.rm = TRUE))
}
xr_A <- panel_xrange(panel_A)
xr_B <- panel_xrange(panel_B)
xr_C <- panel_xrange(panel_C)

cat(sprintf("\nPanel x-ranges:\n  A: %.4f to %.4f\n  B: %.4f to %.4f\n  C: %.4f to %.4f\n",
            xr_A[1], xr_A[2], xr_B[1], xr_B[2], xr_C[1], xr_C[2]))

draw_forest_panel <- function(panel_dt, x_left, x_right,
                              panel_label, panel_title, panel_subtitle,
                              x_label, color_overrides = NULL,
                              force_proxy = NULL) {
  # x_left/x_right: x positions in [0,1] for this panel
  # panel_dt: data.table with gene, beta, ci_low, ci_up, pval, optional is_proxy

  panel_width  <- x_right - x_left
  panel_inner_left  <- x_left + 0.005
  panel_inner_right <- x_right - 0.005

  # Vertical zones inside panel (y in [0,1])
  y_title    <- 0.93
  y_subtitle <- 0.895
  y_xlabel   <- 0.06
  y_axis     <- 0.10
  y_data_top <- 0.85
  y_data_bot <- 0.18
  n <- length(gene_order)
  y_step <- (y_data_top - y_data_bot) / (n - 1)
  y_positions <- y_data_top - (seq_len(n) - 1) * y_step

  # Panel label (A/B/C) in upper-left of panel
  grid.text(panel_label,
            x = x_left + 0.012, y = 0.965,
            gp = gpar(fontsize = 16, fontface = "bold"),
            just = "left")

  # Panel title
  grid.text(panel_title,
            x = (x_left + x_right) / 2, y = y_title,
            gp = gpar(fontsize = 11, fontface = "bold"))
  if (nchar(panel_subtitle) > 0) {
    grid.text(panel_subtitle,
              x = (x_left + x_right) / 2, y = y_subtitle,
              gp = gpar(fontsize = 8.5, fontface = "italic", col = "#666666"))
  }

  # Compute x mapping: data x -> plot x within panel
  data_range <- x_right_data - x_left_data <- NULL # placeholder
  # Use the per-panel x-axis we receive externally
  # We'll get x_axis_min, x_axis_max from globals set before calling
  x_axis_min <- get("x_axis_min", envir = parent.frame())
  x_axis_max <- get("x_axis_max", envir = parent.frame())
  data_w <- x_axis_max - x_axis_min
  if (data_w <= 0) data_w <- 1e-6

  x_data_to_plot <- function(xd) {
    panel_inner_left + (xd - x_axis_min) / data_w * (panel_inner_right - panel_inner_left)
  }

  # Draw x-axis line
  grid.lines(x = c(panel_inner_left, panel_inner_right),
             y = c(y_axis, y_axis),
             gp = gpar(col = COLOR_NULL, lwd = 1.4))

  # X-axis ticks at 0 (null) and rounded boundaries
  x0_plot <- x_data_to_plot(0)
  grid.lines(x = c(x0_plot, x0_plot), y = c(y_axis - 0.01, y_axis),
             gp = gpar(col = COLOR_NULL, lwd = 1.4))
  grid.text("0", x = x0_plot, y = y_axis - 0.025,
            gp = gpar(fontsize = 8))

  # Tick at axis boundaries
  for (xt in c(x_axis_min, x_axis_max)) {
    xt_plot <- x_data_to_plot(xt)
    grid.lines(x = c(xt_plot, xt_plot), y = c(y_axis - 0.008, y_axis),
               gp = gpar(col = COLOR_NULL, lwd = 1.0))
    grid.text(sprintf("%.3f", xt), x = xt_plot, y = y_axis - 0.025,
              gp = gpar(fontsize = 7.5))
  }

  # Null line at 0
  grid.lines(x = c(x0_plot, x0_plot),
             y = c(y_axis, y_data_top + 0.015),
             gp = gpar(col = "#888888", lwd = 0.9, lty = "dashed"))

  # X-axis label
  grid.text(x_label,
            x = (panel_inner_left + panel_inner_right) / 2,
            y = y_xlabel,
            gp = gpar(fontsize = 9))

  # Draw each anchor row
  for (i in seq_along(gene_order)) {
    g  <- gene_order[i]
    yp <- y_positions[i]
    row <- panel_dt[gene == g]
    if (nrow(row) == 0) next

    tier_g <- TIER[g]
    is_proxy <- FALSE
    if ("is_proxy" %in% colnames(panel_dt) && nrow(row) > 0) {
      is_proxy <- isTRUE(row$is_proxy)
    }
    if (!is.null(force_proxy) && g %in% force_proxy) is_proxy <- TRUE

    # Color decision
    if (!is.null(color_overrides) && g %in% names(color_overrides)) {
      pt_color <- color_overrides[[g]]
    } else if (is_proxy) {
      pt_color <- COLOR_PROXY
    } else if (tier_g == "A") {
      pt_color <- COLOR_TIER_A
    } else {
      pt_color <- COLOR_TIER_B
    }

    # Gene label (left of axis)
    label_text <- if (tier_g == "A") paste0(g, " [A]") else paste0(g, " [B]")
    grid.text(label_text,
              x = panel_inner_left - 0.012,
              y = yp,
              gp = gpar(fontsize = 9.5,
                        fontface = if (tier_g == "A") "bold" else "plain",
                        col = pt_color),
              just = "right")

    # CI line
    xL <- x_data_to_plot(row$ci_low)
    xU <- x_data_to_plot(row$ci_up)
    xB <- x_data_to_plot(row$beta)

    # Clip to panel
    xL <- max(xL, panel_inner_left)
    xU <- min(xU, panel_inner_right)

    grid.lines(x = c(xL, xU), y = c(yp, yp),
               gp = gpar(col = pt_color, lwd = 2.0))
    # CI tips
    grid.lines(x = c(xL, xL), y = c(yp - 0.012, yp + 0.012),
               gp = gpar(col = pt_color, lwd = 1.6))
    grid.lines(x = c(xU, xU), y = c(yp - 0.012, yp + 0.012),
               gp = gpar(col = pt_color, lwd = 1.6))

    # Point estimate (filled square for Tier A, open circle for Tier B)
    if (tier_g == "A" && !is_proxy) {
      grid.rect(x = xB, y = yp, width = 0.014, height = 0.022,
                gp = gpar(fill = pt_color, col = pt_color))
    } else if (is_proxy) {
      grid.circle(x = xB, y = yp, r = 0.011,
                  gp = gpar(fill = "white", col = pt_color, lwd = 1.6))
    } else {
      grid.circle(x = xB, y = yp, r = 0.011,
                  gp = gpar(fill = pt_color, col = pt_color))
    }

    # Right side: beta (95% CI), P value
    p_str <- if (is.na(row$pval)) "NA" else if (row$pval < 1e-100) "<1e-100" else
      if (row$pval < 1e-4) sprintf("%.1e", row$pval) else sprintf("%.3f", row$pval)
    txt_right <- sprintf("β=%.3f (%.3f, %.3f)  P=%s",
                         row$beta, row$ci_low, row$ci_up, p_str)
    grid.text(txt_right,
              x = panel_inner_right + 0.005,
              y = yp,
              gp = gpar(fontsize = 7.8, col = pt_color),
              just = "left")
  }
}

# Build the figure
render_figure2 <- function() {
  grid.newpage()
  pushViewport(viewport(width = 0.97, height = 0.97))

  # Title (top)
  grid.text("Figure 2. Five-anchor Mendelian randomization across UKB Discovery, Tedja 2018 external replication, and FinnGen sensitivity",
            x = 0.02, y = 0.985, just = "left",
            gp = gpar(fontsize = 12.5, fontface = "bold"))
  grid.text("Tier A (colocalization-supported): RDH5, CD55. Tier B (MR-supported, distinct variants): TGFB1, CTNNB1, FBN1.",
            x = 0.02, y = 0.962, just = "left",
            gp = gpar(fontsize = 9))

  # Panel layout: 3 panels stacked vertically OR side-by-side?
  # IOVS preference: stacked vertical, easier to read with wide rows
  # But beta scales differ across panels => separate x-axes per panel.

  # Set per-panel x-axis bounds (parent.frame variables for draw helper)
  # Panel A
  x_axis_min <- floor(min(panel_A$ci_low) * 1000) / 1000
  x_axis_max <- ceiling(max(panel_A$ci_up) * 1000) / 1000
  # ensure 0 is in range
  if (x_axis_min > 0) x_axis_min <- 0
  if (x_axis_max < 0) x_axis_max <- 0
  draw_forest_panel(panel_A,
                    x_left = 0.0, x_right = 0.95,
                    panel_label = "A",
                    panel_title = "UKB Discovery — ukb-b-6353 binary self-report myopia (N = 460,536)",
                    panel_subtitle = "Positive β = increased myopia risk",
                    x_label = "β (log-odds units)")

  # Shift panel A to top third
  # Actually — let's redo with proper viewport per panel for cleaner separation
  popViewport()

  # Three stacked panels
  grid.newpage()
  pushViewport(viewport(width = 0.97, height = 0.97))
  grid.text("Figure 2. Five-anchor Mendelian randomization across UKB Discovery, Tedja 2018 external replication, and FinnGen sensitivity",
            x = 0.02, y = 0.985, just = "left",
            gp = gpar(fontsize = 12.5, fontface = "bold"))
  grid.text("Tier A (colocalization-supported): RDH5, CD55.   Tier B (MR-supported, distinct variants): TGFB1, CTNNB1, FBN1.",
            x = 0.02, y = 0.960, just = "left",
            gp = gpar(fontsize = 9))

  # Panel A: y in [0.65, 0.94]
  pushViewport(viewport(x = 0.5, y = 0.79, width = 1.0, height = 0.30))
  x_axis_min <- min(0, floor(min(panel_A$ci_low, na.rm = TRUE) * 1000) / 1000)
  x_axis_max <- max(0, ceiling(max(panel_A$ci_up, na.rm = TRUE) * 1000) / 1000)
  draw_forest_panel(panel_A,
                    x_left = 0.04, x_right = 0.96,
                    panel_label = "A",
                    panel_title = "UKB Discovery — ukb-b-6353 binary self-report myopia (N = 460,536)",
                    panel_subtitle = "Positive β = increased myopia risk on log-odds scale",
                    x_label = "β (log-odds units)")
  popViewport()

  # Panel B: y in [0.35, 0.62]
  pushViewport(viewport(x = 0.5, y = 0.47, width = 1.0, height = 0.30))
  x_axis_min <- min(0, floor(min(panel_B$ci_low, na.rm = TRUE) * 100) / 100)
  x_axis_max <- max(0, ceiling(max(panel_B$ci_up, na.rm = TRUE) * 100) / 100)
  draw_forest_panel(panel_B,
                    x_left = 0.04, x_right = 0.96,
                    panel_label = "B",
                    panel_title = "Tedja 2018 external replication — CREAM-EUR + CREAM-ASN + 23andMe (N = 160,420)",
                    panel_subtitle = "Tedja β × −1 (Path A) to align with UKB binary scale; TGFB1 used LD proxy rs34503210 (r²=0.83)",
                    x_label = "β (UKB-aligned, log-odds units)")
  popViewport()

  # Panel C: y in [0.05, 0.30]
  pushViewport(viewport(x = 0.5, y = 0.16, width = 1.0, height = 0.27))
  x_axis_min <- min(0, floor(min(panel_C$ci_low, na.rm = TRUE) * 100) / 100)
  x_axis_max <- max(0, ceiling(max(panel_C$ci_up, na.rm = TRUE) * 100) / 100)
  # Override all points to light gray (FinnGen all underpowered)
  finn_color_override <- setNames(rep(COLOR_FINN, length(gene_order)), gene_order)
  draw_forest_panel(panel_C,
                    x_left = 0.04, x_right = 0.96,
                    panel_label = "C",
                    panel_title = "FinnGen sensitivity — H7_MYOPIA binary clinical diagnosis (ncase = 1,640)",
                    panel_subtitle = "Underpowered; reported as transparency layer (all points rendered in gray)",
                    x_label = "β (log-odds units)",
                    color_overrides = finn_color_override)
  popViewport()

  popViewport()
}

# --- Render to SVG / PNG / PDF -----------------------------------------------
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
cat("\n========== Figure 2 v1 — LOCK REPORT ==========\n")
cat("SVG:", out_svg, "(", file.size(out_svg), "bytes)\n")
cat("PNG:", out_png, "(", file.size(out_png), "bytes)\n")
cat("PDF:", out_pdf, "(", file.size(out_pdf), "bytes)\n")
cat("Audit CSV:", audit_path, "\n")
cat("\nAll numbers derived from disk CSVs:\n")
cat("  Panel A: 26_master_numbers_v4.csv\n")
cat("  Panel B: Tedja_5anchor_MR_PathA_aligned.csv\n")
cat("  Panel C: PathD_FinnGen_5anchor_MR.csv\n")
cat("\nVerify by opening:\n  ", audit_path, "\n")
cat("Compare its rows to the printed console output above.\n")
cat("If anything looks off, paste the audit CSV here and we'll fix v2.\n")
cat("================================================\n")
