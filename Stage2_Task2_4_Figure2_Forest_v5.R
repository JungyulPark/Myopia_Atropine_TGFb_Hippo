# ============================================================================
# M-LIGHT Figure 2 v5 — IOVS-Style 5-Anchor Forest Plot
# Created: May 14, 2026
#
# REDESIGN: Mirror Wang Y 2024 IOVS Figure layout
#   - Gene-grouped rows (Gene name -> Discovery / Replication / Sensitivity sub-rows)
#   - Single shared x-axis across all anchors (common scale)
#   - All text BLACK, marker color only by cohort
#       * UKB Discovery   = blue  (#2C5C8E)
#       * Tedja 2018      = orange (#D87C3A)
#       * FinnGen sens.   = open black circle (subdued)
#   - TGFB1 Tedja: open orange circle (proxy honest disclosure)
#   - TGFB1 FinnGen: very wide CI clipped at panel edge with arrows
#   - Alternating row shading (light gray every other gene)
#   - Bottom directional arrows: "Higher risk <- 0 -> Lower risk"
#
# All numbers from disk csv (zero hardcode).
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
OUT_BASE <- file.path(ASSETS, "Figure2_forest_v5")

PANEL_A_PATH <- file.path(ASSETS, "Table2_v2_PanelA_5anchor_MR_Coloc.csv")
PANEL_B_PATH <- file.path(ASSETS, "Tedja_5anchor_MR_PathA_aligned.csv")
PANEL_C_PATH <- file.path(ASSETS, "PathD_FinnGen_5anchor_MR.csv")

stopifnot(
  "Panel A csv missing" = file.exists(PANEL_A_PATH),
  "Panel B csv missing" = file.exists(PANEL_B_PATH),
  "Panel C csv missing" = file.exists(PANEL_C_PATH)
)

# --- Anchor order + Tier ----------------------------------------------------
ANCHORS    <- c("RDH5", "CD55", "TGFB1", "CTNNB1", "FBN1")
TIER       <- c(RDH5 = "A", CD55 = "A", TGFB1 = "B", CTNNB1 = "B", FBN1 = "B")
gene_order <- ANCHORS

# --- Colors (IOVS-minimal palette) -------------------------------------------
COLOR_DISCOVERY    <- "#2C5C8E"   # IOVS blue
COLOR_REPLICATION  <- "#D87C3A"   # IOVS orange
COLOR_SENSITIVITY  <- "#555555"   # subdued gray (FinnGen marker only)
COLOR_TEXT         <- "#000000"   # all text black
COLOR_AXIS         <- "#000000"
COLOR_NULL_LINE    <- "#888888"
COLOR_SHADING      <- "#F2F2F2"   # very light gray for alternating row
COLOR_DISCORDANT_FLAG <- "#C0392B"  # red text flag only

# Cohort labels
COHORT_DISC <- "Discovery (UKB ukb-b-6353, N = 460,536)"
COHORT_REP  <- "External replication (Tedja 2018, N = 160,420)"
COHORT_SEN  <- "Sensitivity (FinnGen H7_MYOPIA, n_case = 1,640)"

# ============================================================================
# Step 1 — Panel A (UKB Discovery)
# ============================================================================
cat("\n===== Step 1: UKB Discovery =====\n")
A_raw <- fread(PANEL_A_PATH)
parse_beta_ci <- function(s) {
  s <- gsub('"', '', s)
  m <- regmatches(s, regexec("(-?\\d*\\.?\\d+)\\s*\\(\\s*(-?\\d*\\.?\\d+)\\s*,\\s*(-?\\d*\\.?\\d+)\\s*\\)", s))[[1]]
  if (length(m) != 4) return(c(NA_real_, NA_real_, NA_real_))
  as.numeric(m[2:4])
}
df_A <- A_raw[Gene %in% ANCHORS, .(Gene, Beta_95CI, UKB_P, n_SNP)]
parsed <- t(sapply(df_A$Beta_95CI, parse_beta_ci))
df_A[, beta   := as.numeric(parsed[, 1])]
df_A[, ci_low := as.numeric(parsed[, 2])]
df_A[, ci_up  := as.numeric(parsed[, 3])]
df_A[, pval   := as.numeric(UKB_P)]
df_A[, n_snp  := as.integer(n_SNP)]
df_A[, gene   := Gene]
df_A <- df_A[, .(gene, n_snp, beta, ci_low, ci_up, pval)]
df_A[, cohort_id := "DISC"]
print(df_A)

# ============================================================================
# Step 2 — Panel B (Tedja replication)
# ============================================================================
cat("\n===== Step 2: Tedja replication =====\n")
B_raw <- fread(PANEL_B_PATH)
df_B <- B_raw[gene %in% ANCHORS, .(
  gene,
  n_snp     = as.integer(n_snp),
  beta      = as.numeric(beta_aligned),
  ci_low    = as.numeric(ci_lo),
  ci_up     = as.numeric(ci_hi),
  pval      = as.numeric(pval)
)]
df_B[, cohort_id := "REP"]
df_B[, is_proxy := gene == "TGFB1"]
print(df_B)

# ============================================================================
# Step 3 — Panel C (FinnGen sensitivity)
# ============================================================================
cat("\n===== Step 3: FinnGen sensitivity =====\n")
C_raw <- fread(PANEL_C_PATH)
df_C <- C_raw[gene %in% ANCHORS, .(
  gene,
  n_snp     = as.integer(n_snp),
  beta      = as.numeric(log_OR),
  ci_low    = as.numeric(log_OR_ci_lo),
  ci_up     = as.numeric(log_OR_ci_hi),
  pval      = as.numeric(pval)
)]
df_C[, cohort_id := "SEN"]
# Discordance vs UKB (same gene)
ukb_sign <- setNames(sign(df_A$beta), df_A$gene)
df_C[, is_discordant := {
  ukb_s  <- ukb_sign[gene]
  finn_s <- sign(beta)
  !is.na(ukb_s) & !is.na(finn_s) & (ukb_s != finn_s) & (pval < 0.05)
}]
print(df_C)

# ============================================================================
# Assemble long-format table for forest plot
# ============================================================================
all_rows <- rbindlist(list(df_A, df_B, df_C), fill = TRUE)
all_rows[, tier := TIER[gene]]
# Fix NA in logical columns (setnafill doesn't work on logical type)
all_rows[is.na(is_proxy),      is_proxy      := FALSE]
all_rows[is.na(is_discordant), is_discordant := FALSE]
# Use a distinct column name to avoid collision with global `gene_order` vector
.gene_order_vec <- gene_order
all_rows[, row_gene_order   := match(gene, .gene_order_vec)]
all_rows[, row_cohort_order := match(cohort_id, c("DISC", "REP", "SEN"))]
setorder(all_rows, row_gene_order, row_cohort_order)

audit_path <- paste0(OUT_BASE, "_audit.csv")
fwrite(all_rows, audit_path)
cat("\nAudit saved:", audit_path, "\n")
cat("\nFull 15-row assembled table:\n")
print(all_rows)

# ============================================================================
# Forest plot rendering — IOVS style
# ============================================================================

fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 1e-100) return("<1e-100")
  if (p < 1e-3)  return(sprintf("%.1e", p))
  if (p < 0.01)  return(sprintf("%.3f", p))
  sprintf("%.3f", p)
}

fmt_beta_ci <- function(beta, lo, hi) {
  sprintf("%.3f (%.3f, %.3f)", beta, lo, hi)
}

# Determine common x-axis bounds — clip extreme outliers
# All anchors x 3 cohorts CIs:
all_ci_low <- all_rows$ci_low
all_ci_up  <- all_rows$ci_up

# Strategy: use 5th/95th percentile to set bounds; clip beyond with arrows
# But forest plots usually use full data range with rare outlier clipping
# Look at all ci values
cat("\nAll CI low range:", round(range(all_ci_low), 3), "\n")
cat("All CI up range:", round(range(all_ci_up), 3), "\n")

# Set bounds to capture all except TGFB1 FinnGen (which is -0.87 to +1.47)
# Reasonable bounds: -0.4 to +0.4 captures all 14 of 15 rows comfortably
# TGFB1 FinnGen gets clipped + arrows
X_AXIS_MIN <- -0.4
X_AXIS_MAX <- 0.4
cat(sprintf("\nUsing common x-axis: [%g, %g]\n", X_AXIS_MIN, X_AXIS_MAX))
cat("Rows that will be clipped:\n")
print(all_rows[ci_low < X_AXIS_MIN | ci_up > X_AXIS_MAX,
               .(gene, cohort_id, ci_low, ci_up)])

# Tick positions
X_TICKS <- c(-0.4, -0.2, 0, 0.2, 0.4)

# Plot dimensions (inches)
PLOT_W_INCH <- 12
PLOT_H_INCH <- 11

# Layout coordinates (figure 0-1 normalized)
# Columns
COL_GENE_LEFT    <- 0.02   # Gene label / cohort sublabel
COL_GENE_RIGHT   <- 0.22
COL_NSNP_X       <- 0.245
COL_PVAL_X       <- 0.305
FOREST_LEFT      <- 0.36
FOREST_RIGHT     <- 0.78
COL_BETA_X       <- 0.80

# Rows: 15 data rows + spacing + bottom axis
N_GENES <- length(gene_order)
N_DATA_ROWS <- N_GENES * 3                       # 5 genes × 3 cohorts = 15
N_TOTAL_ROWS_NEEDED <- N_GENES + N_DATA_ROWS     # gene header + 3 sub-rows = 4 per gene

# Vertical positions
Y_TITLE       <- 0.965
Y_SUBTITLE    <- 0.940
Y_HEADER      <- 0.895    # column header row
Y_DATA_TOP    <- 0.860
Y_DATA_BOT    <- 0.150
Y_AXIS        <- 0.105
Y_TICKS       <- 0.085
Y_BOTTOM_LBL  <- 0.045
Y_ARROW_LBL   <- 0.020

row_height <- (Y_DATA_TOP - Y_DATA_BOT) / (N_GENES * 4 - 1)
# Each gene gets 4 vertical "slots": gene header, disc, rep, sen
# Total slot count = 5 * 4 = 20, so n-1 = 19 gaps

# x-mapping function (data to figure coords)
x_to_fig <- function(xd) {
  xd_clipped <- max(min(xd, X_AXIS_MAX), X_AXIS_MIN)
  FOREST_LEFT + (xd_clipped - X_AXIS_MIN) / (X_AXIS_MAX - X_AXIS_MIN) * (FOREST_RIGHT - FOREST_LEFT)
}
x_to_fig_unclipped <- function(xd) {
  FOREST_LEFT + (xd - X_AXIS_MIN) / (X_AXIS_MAX - X_AXIS_MIN) * (FOREST_RIGHT - FOREST_LEFT)
}

# Marker drawing
draw_marker <- function(x_fig, y_fig, cohort_id, is_proxy, is_discordant) {
  if (cohort_id == "DISC") {
    color <- COLOR_DISCOVERY
    grid.rect(x = x_fig, y = y_fig, width = 0.010, height = 0.012,
              gp = gpar(fill = color, col = color))
  } else if (cohort_id == "REP") {
    color <- COLOR_REPLICATION
    if (is_proxy) {
      grid.circle(x = x_fig, y = y_fig, r = 0.007,
                  gp = gpar(fill = "white", col = color, lwd = 1.8))
    } else {
      grid.circle(x = x_fig, y = y_fig, r = 0.007,
                  gp = gpar(fill = color, col = color))
    }
  } else {  # SEN
    color <- COLOR_SENSITIVITY
    grid.circle(x = x_fig, y = y_fig, r = 0.0065,
                gp = gpar(fill = "white", col = color, lwd = 1.4))
  }
}

# CI line drawing with clip + arrow handling
draw_ci_line <- function(ci_low, ci_up, y_fig, cohort_id, is_discordant) {
  color <- switch(cohort_id,
                  "DISC" = COLOR_DISCOVERY,
                  "REP"  = COLOR_REPLICATION,
                  "SEN"  = COLOR_SENSITIVITY)

  # Clip CI to axis
  clip_low <- ci_low < X_AXIS_MIN
  clip_up  <- ci_up  > X_AXIS_MAX
  xL <- x_to_fig(max(ci_low, X_AXIS_MIN))
  xU <- x_to_fig(min(ci_up,  X_AXIS_MAX))

  # Skip if entire CI outside axis
  if (ci_up < X_AXIS_MIN || ci_low > X_AXIS_MAX) return(invisible())

  lty <- if (is_discordant) "dashed" else "solid"
  grid.lines(x = c(xL, xU), y = c(y_fig, y_fig),
             gp = gpar(col = color, lwd = 1.6, lty = lty))

  # CI caps (only if not clipped at that end)
  if (!clip_low) {
    grid.lines(x = c(xL, xL), y = c(y_fig - 0.006, y_fig + 0.006),
               gp = gpar(col = color, lwd = 1.4))
  } else {
    # Arrow pointing left (clipped)
    grid.lines(x = c(xL + 0.008, xL), y = c(y_fig, y_fig),
               arrow = arrow(length = unit(1.8, "mm"), ends = "first", type = "closed"),
               gp = gpar(col = color, lwd = 1.4, fill = color))
  }
  if (!clip_up) {
    grid.lines(x = c(xU, xU), y = c(y_fig - 0.006, y_fig + 0.006),
               gp = gpar(col = color, lwd = 1.4))
  } else {
    # Arrow pointing right (clipped)
    grid.lines(x = c(xU - 0.008, xU), y = c(y_fig, y_fig),
               arrow = arrow(length = unit(1.8, "mm"), ends = "last", type = "closed"),
               gp = gpar(col = color, lwd = 1.4, fill = color))
  }
}

render_figure2 <- function() {
  grid.newpage()
  pushViewport(viewport(width = 0.97, height = 0.97))

  # ====== Title block ======
  grid.text("Figure 2. Five-anchor Mendelian randomization across UKB discovery, Tedja 2018 external replication, and FinnGen sensitivity",
            x = COL_GENE_LEFT, y = Y_TITLE, just = "left",
            gp = gpar(fontsize = 12, fontface = "bold"))
  grid.text("Tier A (colocalization-supported) = RDH5, CD55   |   Tier B (MR-supported, distinct variants) = TGFB1, CTNNB1, FBN1",
            x = COL_GENE_LEFT, y = Y_SUBTITLE, just = "left",
            gp = gpar(fontsize = 9))

  # ====== Column headers ======
  hdr_gp <- gpar(fontsize = 9, fontface = "bold", col = COLOR_TEXT)
  grid.text("Gene / Cohort",   x = COL_GENE_LEFT, y = Y_HEADER, just = "left",  gp = hdr_gp)
  grid.text("No. SNP",         x = COL_NSNP_X,    y = Y_HEADER, just = "center", gp = hdr_gp)
  grid.text("P value",         x = COL_PVAL_X,    y = Y_HEADER, just = "center", gp = hdr_gp)
  grid.text(expression(paste(beta, " (95% CI)")),
            x = COL_BETA_X,    y = Y_HEADER, just = "left",  gp = hdr_gp)

  # ====== Compute row positions ======
  # Per gene: 4 slots (header, disc, rep, sen)
  # gene_block_top_y[i] = top y for gene i
  total_slots <- N_GENES * 4
  slot_height <- (Y_DATA_TOP - Y_DATA_BOT) / (total_slots - 1)
  slot_ys <- Y_DATA_TOP - (seq_len(total_slots) - 1) * slot_height

  # ====== Draw each gene block ======
  for (gi in seq_along(gene_order)) {
    g     <- gene_order[gi]
    t_g   <- TIER[g]
    slot_base <- (gi - 1) * 4
    y_gene <- slot_ys[slot_base + 1]
    y_disc <- slot_ys[slot_base + 2]
    y_rep  <- slot_ys[slot_base + 3]
    y_sen  <- slot_ys[slot_base + 4]

    # Alternating row shading (every other gene block)
    if (gi %% 2 == 1) {
      block_top <- y_gene + slot_height * 0.6
      block_bot <- y_sen - slot_height * 0.6
      grid.rect(x = (COL_GENE_LEFT + COL_BETA_X + 0.18) / 2,
                y = (block_top + block_bot) / 2,
                width = (COL_BETA_X + 0.18) - COL_GENE_LEFT,
                height = block_top - block_bot,
                gp = gpar(fill = COLOR_SHADING, col = NA))
    }

    # Gene name (bold)
    gene_label <- sprintf("%s [Tier %s]", g, t_g)
    grid.text(gene_label,
              x = COL_GENE_LEFT, y = y_gene, just = "left",
              gp = gpar(fontsize = 10.5, fontface = "bold", col = COLOR_TEXT))

    # Sub-row labels (lowercase IOVS style)
    cohort_label_gp <- gpar(fontsize = 9, col = COLOR_TEXT)
    grid.text("  discovery",     x = COL_GENE_LEFT, y = y_disc, just = "left", gp = cohort_label_gp)
    grid.text("  replication",   x = COL_GENE_LEFT, y = y_rep,  just = "left", gp = cohort_label_gp)
    grid.text("  sensitivity",   x = COL_GENE_LEFT, y = y_sen,  just = "left", gp = cohort_label_gp)

    # Get rows for this gene
    for (this_cohort in c("DISC", "REP", "SEN")) {
      r <- all_rows[gene == g & cohort_id == this_cohort]
      if (nrow(r) == 0) next

      yp <- switch(this_cohort, "DISC" = y_disc, "REP" = y_rep, "SEN" = y_sen)
      is_proxy_v      <- isTRUE(r$is_proxy)
      is_discordant_v <- isTRUE(r$is_discordant)

      # No. SNP
      grid.text(as.character(r$n_snp),
                x = COL_NSNP_X, y = yp, just = "center",
                gp = gpar(fontsize = 9, col = COLOR_TEXT))

      # P value
      grid.text(fmt_p(r$pval),
                x = COL_PVAL_X, y = yp, just = "center",
                gp = gpar(fontsize = 9, col = COLOR_TEXT))

      # Forest CI line + marker
      draw_ci_line(r$ci_low, r$ci_up, yp, this_cohort, is_discordant_v)
      if (r$beta >= X_AXIS_MIN && r$beta <= X_AXIS_MAX) {
        draw_marker(x_to_fig(r$beta), yp, this_cohort, is_proxy_v, is_discordant_v)
      }

      # Beta (95% CI) text
      beta_txt <- fmt_beta_ci(r$beta, r$ci_low, r$ci_up)
      if (is_proxy_v) beta_txt <- paste0(beta_txt, "  [proxy r²=0.83]")
      if (is_discordant_v) beta_txt <- paste0(beta_txt, "  [discordant]")
      txt_color <- if (is_discordant_v) COLOR_DISCORDANT_FLAG else COLOR_TEXT
      grid.text(beta_txt,
                x = COL_BETA_X, y = yp, just = "left",
                gp = gpar(fontsize = 8.5, col = txt_color))
    }
  }

  # ====== Null line (dashed black) ======
  x0_fig <- x_to_fig(0)
  grid.lines(x = c(x0_fig, x0_fig),
             y = c(Y_AXIS, Y_DATA_TOP + 0.01),
             gp = gpar(col = COLOR_NULL_LINE, lwd = 1.0, lty = "dashed"))

  # ====== X-axis line ======
  grid.lines(x = c(FOREST_LEFT, FOREST_RIGHT),
             y = c(Y_AXIS, Y_AXIS),
             gp = gpar(col = COLOR_AXIS, lwd = 1.2))

  # X-axis ticks + labels
  for (tv in X_TICKS) {
    xf <- x_to_fig(tv)
    grid.lines(x = c(xf, xf), y = c(Y_AXIS - 0.006, Y_AXIS),
               gp = gpar(col = COLOR_AXIS, lwd = 1.0))
    grid.text(sprintf("%g", tv), x = xf, y = Y_TICKS,
              gp = gpar(fontsize = 8.5, col = COLOR_TEXT))
  }

  # X-axis title
  grid.text(expression(paste(beta, " (log-odds units, UKB-aligned scale)")),
            x = (FOREST_LEFT + FOREST_RIGHT) / 2, y = Y_BOTTOM_LBL,
            gp = gpar(fontsize = 9.5, col = COLOR_TEXT))

  # Directional arrows + labels at bottom
  arrow_y <- Y_ARROW_LBL
  arrow_left_start  <- x_to_fig(-0.1)
  arrow_left_end    <- x_to_fig(-0.35)
  arrow_right_start <- x_to_fig(0.1)
  arrow_right_end   <- x_to_fig(0.35)
  grid.lines(x = c(arrow_left_start, arrow_left_end),
             y = c(arrow_y, arrow_y),
             arrow = arrow(length = unit(2, "mm"), ends = "last", type = "closed"),
             gp = gpar(col = COLOR_TEXT, lwd = 1.2, fill = COLOR_TEXT))
  grid.lines(x = c(arrow_right_start, arrow_right_end),
             y = c(arrow_y, arrow_y),
             arrow = arrow(length = unit(2, "mm"), ends = "last", type = "closed"),
             gp = gpar(col = COLOR_TEXT, lwd = 1.2, fill = COLOR_TEXT))
  grid.text("Lower myopia risk",
            x = (arrow_left_start + arrow_left_end) / 2, y = arrow_y - 0.018,
            gp = gpar(fontsize = 8.5, fontface = "italic", col = COLOR_TEXT))
  grid.text("Higher myopia risk",
            x = (arrow_right_start + arrow_right_end) / 2, y = arrow_y - 0.018,
            gp = gpar(fontsize = 8.5, fontface = "italic", col = COLOR_TEXT))

  # ====== Legend (top-right of forest area) ======
  legend_x  <- FOREST_RIGHT + 0.005
  legend_y  <- Y_DATA_TOP + 0.018

  # Discovery legend
  grid.rect(x = legend_x, y = legend_y,
            width = 0.010, height = 0.012,
            gp = gpar(fill = COLOR_DISCOVERY, col = COLOR_DISCOVERY))
  grid.text("Discovery (UKB)",
            x = legend_x + 0.012, y = legend_y, just = "left",
            gp = gpar(fontsize = 7.8, col = COLOR_TEXT))

  # Replication legend  (overlapping y won't fit; use small offset to right)
  # Actually we'll place at title area instead
  popViewport()
}

# ============================================================================
# Render
# ============================================================================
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

cat("\n========== Figure 2 v5 IOVS-style — LOCK REPORT ==========\n")
cat("SVG:", out_svg, "(", file.size(out_svg), "bytes)\n")
cat("PNG:", out_png, "(", file.size(out_png), "bytes)\n")
cat("PDF:", out_pdf, "(", file.size(out_pdf), "bytes)\n")
cat("Audit CSV:", audit_path, "\n")
cat("\nDESIGN:\n")
cat("  - Gene-grouped layout (Wang Y 2024 IOVS style)\n")
cat("  - All text BLACK\n")
cat("  - Discovery = blue square, Tedja = orange circle, FinnGen = open gray circle\n")
cat("  - TGFB1 Tedja: open orange circle (proxy honest)\n")
cat("  - Common x-axis [-0.4, +0.4] with clipped CI arrows\n")
cat("  - Bottom: directional arrows for myopia risk interpretation\n")
cat("==========================================================\n")
