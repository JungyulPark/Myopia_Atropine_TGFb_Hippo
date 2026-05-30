# ============================================================================
# M-LIGHT Figure 1 v16 — IOVS submission style (robust adaptive spacing)
#
# Style: Monochrome (IOVS Wang Y 2024 Fig 1 양식)
#   - White background, black borders, no fill colors
#   - Rectangular boxes with sub-box partitions
#   - Bold headers + plain body, sparse text
#   - Simple black arrows
#
# Structure: Critique 80% accepted + locked data preserved
#   Main vertical path (4 blocks + conclusion):
#     Block 1: Data Sources (Exposure | Outcome)
#     Block 2: Expanded MR Screen (Design | Significance)
#     Block 3: Validation & Specificity (Replication | Robustness | Specificity)
#     Block 4: Prioritized Genetic Anchors (Tier A | Tier B)
#     Conclusion: Atropine direct molecular target remains unresolved
#   Side box (right of Block 2):
#     Exploratory mechanistic context (network pharmacology + docking)
#     — dashed border, marked as exploratory
#
# Locked numbers preserved (Memory v1 authoritative + Master numbers v4):
#   - Atropine 128, Myopia 195, eQTLGen 31,684, UKB 460,536, CREAM 542,934
#   - 117 candidates → 112 with valid instruments
#   - Bonferroni P < 4.27e-4
#   - 4 Tier 1 hits (RDH5, CD55, CTNNB1, FBN1) + TGFB1 = 5 anchors
#   - Tier A: RDH5 (PP.H4=0.991), CD55 (PP.H4=0.801, prior-dependent)
#   - Tier B: TGFB1 (PP.H1=0.944), CTNNB1 (PP.H3=0.767), FBN1 (PP.H1=0.702)
#   - Network/docking caveats: "exploratory; did not resolve atropine direct target"
#
# Engine: R base grid graphics (no DiagrammeR dependency)
# Output: pathy/Stage2_Assets/Figure1_workflow_v16.{svg,png,pdf}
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
out_svg <- file.path(out_dir, "Figure1_workflow_v16.svg")
out_png <- file.path(out_dir, "Figure1_workflow_v16.png")
out_pdf <- file.path(out_dir, "Figure1_workflow_v16.pdf")

# --- Drawing helpers ---------------------------------------------------------
# IOVS style: black border, white fill, no rounded corners, thin lines
box_border <- "black"
box_fill   <- "white"
text_col   <- "black"
line_w     <- 1.6

# Draw a rectangle (IOVS sharp-edged, with slight roundness for aesthetics)
draw_box <- function(x, y, w, h, fill = box_fill, border = box_border,
                     lwd = line_w, lty = "solid") {
  grid.roundrect(x = x, y = y, width = w, height = h,
                 r = unit(0.5, "mm"),
                 gp = gpar(fill = fill, col = border, lwd = lwd, lty = lty))
}

# Header row inside a box (light gray bar with bold text)
draw_header <- function(x, y_top, w, h, text, font_size = 10.5) {
  grid.roundrect(x = x, y = y_top - h/2, width = w, height = h,
                 r = unit(0.5, "mm"),
                 gp = gpar(fill = "#E8E8E8", col = box_border, lwd = line_w))
  grid.text(text, x = x, y = y_top - h/2,
            gp = gpar(fontsize = font_size, fontface = "bold", col = text_col))
}

# Draw arrow between two y points (vertical, centered at x)
draw_arrow <- function(x, y_top, y_bottom, lwd = 2.2) {  # v16: 1.8→2.2
  grid.lines(x = c(x, x), y = c(y_top, y_bottom + 0.005),
             arrow = arrow(length = unit(3.5, "mm"), type = "closed"),  # v16: 2.8→3.5mm
             gp = gpar(col = "black", lwd = lwd, fill = "black"))
}

# Draw a sub-box with header + body lines
draw_subbox <- function(x_center, y_top, y_bottom, w,
                        header, body_lines,
                        header_h = 0.022, body_fontsize = 9,
                        max_line_gap = 0.014) {  # v16: 0.020→0.014
  # v16 FIX A: max_line_gap 추가 - line 간격이 너무 넓어지는 문제 해결
  # 적은 line 수일 때 균등 분할하면 line 사이가 비정상적으로 넓어지는 것 방지
  h_total <- y_top - y_bottom
  # Outer box
  draw_box(x = x_center, y = (y_top + y_bottom)/2, w = w, h = h_total)
  # Header bar
  grid.rect(x = x_center, y = y_top - header_h/2,
            width = w - 0.002, height = header_h,
            gp = gpar(fill = "#E8E8E8", col = NA))
  # Header text
  grid.text(header, x = x_center, y = y_top - header_h/2,
            gp = gpar(fontsize = 9.5, fontface = "bold"))

  # v16 알고리즘: clamp gap + 박스 중앙 정렬
  # - line gap을 [MIN_GAP, MAX_GAP] 범위로 clamp
  # - 박스 중앙에 line들 배치 (어떤 line 수에도 자연스러움)
  # 이 알고리즘은 line 수에 관계없이 일관된 시각적 결과를 보장
  MIN_GAP <- 0.014   # 너무 가깝게 붙는 것 방지
  MAX_GAP <- 0.024   # 너무 멀리 떨어지는 것 방지
  body_top_padding    <- 0.012
  body_bottom_padding <- 0.012

  body_top    <- y_top - header_h - body_top_padding
  body_bottom <- y_bottom + body_bottom_padding
  body_zone_h <- body_top - body_bottom
  body_center <- (body_top + body_bottom) / 2

  n_lines <- length(body_lines)

  if (n_lines == 1) {
    line_ys <- body_center
  } else {
    # 자연스러운 gap 계산
    natural_gap <- body_zone_h / (n_lines - 1)
    # [MIN_GAP, MAX_GAP] 범위로 clamp
    actual_gap <- max(MIN_GAP, min(MAX_GAP, natural_gap))
    total_h    <- actual_gap * (n_lines - 1)
    # 박스 중앙에 균등 배치
    line_ys <- seq(body_center + total_h/2,
                   body_center - total_h/2,
                   length.out = n_lines)
  }

  for (j in seq_along(body_lines)) {
    grid.text(body_lines[j], x = x_center, y = line_ys[j],
              gp = gpar(fontsize = body_fontsize), just = "center")
  }
}

# --- Main drawing function ---------------------------------------------------
draw_workflow_v16 <- function() {
  grid.newpage()
  pushViewport(viewport(width = 0.97, height = 0.97))

  # ========== Title ==========
  # v16: Title/subtitle 좌측 정렬 (just="left", x = main box 좌측 edge)
  # main box 좌측 edge = main_x_center(0.32) - main_w(0.60)/2 = 0.02
  title_left_x <- 0.02
  grid.text(
    "Figure 1. Study design and evidence hierarchy",
    x = title_left_x, y = 0.985, just = "left",
    gp = gpar(fontsize = 13, fontface = "bold")
  )
  grid.text(
    "Atropine-motivated framework for prioritizing genetic anchors of human myopia",
    x = title_left_x, y = 0.962, just = "left",
    gp = gpar(fontsize = 9.5)
  )

  # ========== Layout (v16: title보다 먼저 정의) ==========
  # Main column (left): block 1-4 + conclusion
  # Side column (right): exploratory context
  main_x_center <- 0.32
  main_w        <- 0.60

  side_x_center <- 0.78
  side_w        <- 0.28

  arrow_gap     <- 0.024  # v16: 0.014→0.024 for visible arrows

  # Block heights (allocated proportionally)
  # Plot area: top 0.945 ~ bottom 0.020
  plot_top    <- 0.945
  plot_bottom <- 0.020

  # Allocate heights (sum = available)
  # v16: block heights content에 맞게 조정
  block_h <- list(
    b1 = 0.120,  # Data sources (4-line content)
    b2 = 0.165,  # Expanded MR (6-line + 2-line summary)
    b3 = 0.130,  # v16: 0.160→0.130 (4-line content, was too tall)
    b4 = 0.145,  # Anchors (5-line content)
    cn = 0.065   # Conclusion (2-line)
  )

  # Calculate y positions
  y1_top <- plot_top
  y1_bot <- y1_top - block_h$b1

  y2_top <- y1_bot - arrow_gap
  y2_bot <- y2_top - block_h$b2

  y3_top <- y2_bot - arrow_gap
  y3_bot <- y3_top - block_h$b3

  y4_top <- y3_bot - arrow_gap
  y4_bot <- y4_top - block_h$b4

  yc_top <- y4_bot - arrow_gap
  yc_bot <- yc_top - block_h$cn

  # ========== Block 1: Data Sources ==========
  # Outer block header
  block_header_h <- 0.026
  grid.rect(x = main_x_center, y = y1_top - block_header_h/2,
            width = main_w, height = block_header_h,
            gp = gpar(fill = "#D0D0D0", col = "black", lwd = line_w))
  grid.text("DATA SOURCES",
            x = main_x_center, y = y1_top - block_header_h/2,
            gp = gpar(fontsize = 11, fontface = "bold"))

  # Two sub-boxes inside
  sub_top <- y1_top - block_header_h - 0.005
  sub_bot <- y1_bot + 0.005
  sub_w   <- main_w/2 - 0.005

  draw_subbox(
    x_center = main_x_center - sub_w/2 - 0.002,
    y_top = sub_top, y_bottom = sub_bot, w = sub_w,
    header = "Exposure: atropine + myopia gene set",
    body_lines = c(
      "Atropine targets (n = 128, CTD)",
      "Myopia genes (n = 195, CTD)",
      "eQTLGen blood cis-eQTL",
      "(n = 31,684)"
    ),
    body_fontsize = 8.5
  )
  draw_subbox(
    x_center = main_x_center + sub_w/2 + 0.002,
    y_top = sub_top, y_bottom = sub_bot, w = sub_w,
    header = "Outcome: myopia risk",
    body_lines = c(
      "Discovery cohort:",
      "UK Biobank GWAS (N = 460,536)",
      "Independent replication:",
      "CREAM consortium (N = 542,934)"
    ),
    body_fontsize = 8.5
  )

  # Outer border of Block 1
  draw_box(x = main_x_center, y = (y1_top + y1_bot)/2,
           w = main_w, h = y1_top - y1_bot, fill = NA)

  # Arrow B1 -> B2
  draw_arrow(main_x_center, y1_bot, y2_top)

  # ========== Block 2: Expanded MR Screen ==========
  grid.rect(x = main_x_center, y = y2_top - block_header_h/2,
            width = main_w, height = block_header_h,
            gp = gpar(fill = "#D0D0D0", col = "black", lwd = line_w))
  grid.text("EXPANDED MENDELIAN RANDOMIZATION SCREEN",
            x = main_x_center, y = y2_top - block_header_h/2,
            gp = gpar(fontsize = 11, fontface = "bold"))

  # Two sub-boxes
  sub_top <- y2_top - block_header_h - 0.005
  # Bottom area reserved for summary line
  summary_h <- 0.034   # v16: 0.022\u21920.034 for 2-line summary
  sub_bot <- y2_bot + summary_h + 0.005

  draw_subbox(
    x_center = main_x_center - sub_w/2 - 0.002,
    y_top = sub_top, y_bottom = sub_bot, w = sub_w,
    header = "Design and instruments",
    body_lines = c(
      "Two-sample MR design",
      "F > 10 instrument filter",
      "",
      "117 candidates assembled",
      "\u2192 112 with valid instruments",
      "\u2192 4 Bonferroni-significant hits"
    ),
    body_fontsize = 8.5
  )
  draw_subbox(
    x_center = main_x_center + sub_w/2 + 0.002,
    y_top = sub_top, y_bottom = sub_bot, w = sub_w,
    header = "Significance and directionality",
    body_lines = c(
      "Bonferroni threshold:",
      "0.05 / 117 = 4.27 \u00D7 10\u207B\u2074",
      "Steiger directionality test",
      "Reverse MR (null)",
      "Wald ratio / IVW",
      "according to instrument count"
    ),
    body_fontsize = 8.5
  )

  # Summary line at bottom of block 2
  # v16: 5 anchor summary를 2줄로 분리 (박스 overflow 방지)
  # font size 8.8 → 8.3 (1pt 줄임)
  grid.text(
    "4 Tier 1 hits: RDH5, CD55, CTNNB1, FBN1",
    x = main_x_center, y = y2_bot + summary_h * 0.72,
    gp = gpar(fontsize = 8.3, fontface = "bold")
  )
  grid.text(
    "+ TGFB1 from Phase A  =  5 prioritized anchors",
    x = main_x_center, y = y2_bot + summary_h * 0.28,
    gp = gpar(fontsize = 8.3, fontface = "bold")
  )

  draw_box(x = main_x_center, y = (y2_top + y2_bot)/2,
           w = main_w, h = y2_top - y2_bot, fill = NA)

  draw_arrow(main_x_center, y2_bot, y3_top)

  # ========== Side box: Exploratory mechanistic context ==========
  # Positioned alongside Block 2 (right side)
  side_top <- y2_top - 0.005
  side_bot <- y2_bot + 0.005

  # Dashed border to signal "exploratory, not main evidence"
  grid.roundrect(
    x = side_x_center, y = (side_top + side_bot)/2,
    width = side_w, height = side_top - side_bot,
    r = unit(0.5, "mm"),
    gp = gpar(fill = "#F8F8F8", col = "#666666", lwd = 1.3, lty = "dashed")
  )
  # Header
  grid.rect(x = side_x_center, y = side_top - 0.018,
            width = side_w - 0.002, height = 0.026,
            gp = gpar(fill = "#E0E0E0", col = NA))
  grid.text("Exploratory mechanistic context",
            x = side_x_center, y = side_top - 0.018,
            gp = gpar(fontsize = 9, fontface = "bold"))

  # Body
  exp_body <- c(
    "Network pharmacology",
    "(47-gene intersection, STRING \u2265 0.7;",
    "interpreted as exploratory)",
    "",
    "Molecular docking",
    "(4 \u00D7 4 affinity matrix at Hippo PPI;",
    "tropane scaffold dependency)",
    "",
    "Did not resolve atropine's",
    "direct molecular target"
  )
  body_top    <- side_top - 0.040
  body_bottom <- side_bot + 0.010
  line_ys <- seq(body_top, body_bottom, length.out = length(exp_body))
  for (j in seq_along(exp_body)) {
    txt <- exp_body[j]
    if (nchar(txt) > 0) {
      face <- if (txt == "Did not resolve atropine's" || txt == "direct molecular target")
              "italic" else "plain"
      col_use <- if (face == "italic") "#444444" else "#333333"
      grid.text(txt, x = side_x_center, y = line_ys[j],
                gp = gpar(fontsize = 8, fontface = face, col = col_use))
    }
  }

  # Dashed connector from main block 2 to side box
  grid.lines(
    x = c(main_x_center + main_w/2, side_x_center - side_w/2),
    y = c((y2_top + y2_bot)/2, (y2_top + y2_bot)/2),
    gp = gpar(col = "#666666", lwd = 1.2, lty = "dashed")
  )

  # ========== Block 3: Validation and Specificity ==========
  grid.rect(x = main_x_center, y = y3_top - block_header_h/2,
            width = main_w, height = block_header_h,
            gp = gpar(fill = "#D0D0D0", col = "black", lwd = line_w))
  grid.text("VALIDATION AND SPECIFICITY CHECKS",
            x = main_x_center, y = y3_top - block_header_h/2,
            gp = gpar(fontsize = 11, fontface = "bold"))

  # Three sub-boxes (Replication / Robustness / Specificity)
  sub_top <- y3_top - block_header_h - 0.005
  sub_bot <- y3_bot + 0.005
  sub3_w  <- main_w/3 - 0.006

  draw_subbox(
    x_center = main_x_center - sub3_w - 0.006,
    y_top = sub_top, y_bottom = sub_bot, w = sub3_w,
    header = "Replication",
    body_lines = c(
      "CREAM consortium",
      "(N = 542,934)",
      "Right eye + left eye",
      "Independent of UKB"
    ),
    body_fontsize = 8
  )
  draw_subbox(
    x_center = main_x_center,
    y_top = sub_top, y_bottom = sub_bot, w = sub3_w,
    header = "Causal robustness",
    body_lines = c(
      "Bayesian colocalization",
      "(coloc.abf)",
      "Prior sensitivity:",
      "default / conservative / liberal"
    ),
    body_fontsize = 8
  )
  draw_subbox(
    x_center = main_x_center + sub3_w + 0.006,
    y_top = sub_top, y_bottom = sub_bot, w = sub3_w,
    header = "Specificity",
    body_lines = c(
      "GWAS Catalog PheWAS",
      "(1.1M associations)",
      "Phase A2 multi-tissue",
      "TGFB1 MVMR with height"
    ),
    body_fontsize = 8
  )

  draw_box(x = main_x_center, y = (y3_top + y3_bot)/2,
           w = main_w, h = y3_top - y3_bot, fill = NA)

  draw_arrow(main_x_center, y3_bot, y4_top)

  # ========== Block 4: Prioritized Genetic Anchors ==========
  grid.rect(x = main_x_center, y = y4_top - block_header_h/2,
            width = main_w, height = block_header_h,
            gp = gpar(fill = "#D0D0D0", col = "black", lwd = line_w))
  grid.text("PRIORITIZED GENETIC ANCHORS FOR HUMAN MYOPIA",
            x = main_x_center, y = y4_top - block_header_h/2,
            gp = gpar(fontsize = 11, fontface = "bold"))

  sub_top <- y4_top - block_header_h - 0.005
  sub_bot <- y4_bot + 0.005

  draw_subbox(
    x_center = main_x_center - sub_w/2 - 0.002,
    y_top = sub_top, y_bottom = sub_bot, w = sub_w,
    header = "Tier A (colocalization-supported)",
    body_lines = c(
      "RDH5 \u2014 visual-cycle anchor",
      "(PP.H4 = 0.991, robust)",
      "",
      "CD55 \u2014 complement-regulatory anchor",
      "(PP.H4 = 0.801, prior-dependent)"
    ),
    body_fontsize = 8.5
  )
  draw_subbox(
    x_center = main_x_center + sub_w/2 + 0.002,
    y_top = sub_top, y_bottom = sub_bot, w = sub_w,
    header = "Tier B \u2014 MR-supported secondary anchors",
    body_lines = c(
      "TGFB1 \u2014 TGF\u03B2 remodeling anchor",
      "(PP.H1 = 0.944)",
      "CTNNB1 \u2014 Wnt / \u03B2-catenin anchor",
      "(PP.H3 = 0.767)",
      "FBN1 \u2014 fibrillin / ECM anchor (PP.H1 = 0.702)"
    ),
    body_fontsize = 8.5
  )

  draw_box(x = main_x_center, y = (y4_top + y4_bot)/2,
           w = main_w, h = y4_top - y4_bot, fill = NA)

  draw_arrow(main_x_center, y4_bot, yc_top)

  # ========== Conclusion ==========
  draw_box(x = main_x_center, y = (yc_top + yc_bot)/2,
           w = main_w, h = yc_top - yc_bot, fill = "#F0F0F0",
           lwd = 2.0)
  # v16: 두 줄을 박스 중앙에 정확히 배치 (균등 spacing)
  conclusion_center_y <- (yc_top + yc_bot) / 2
  grid.text(
    "Atropine's direct molecular target remains unresolved",
    x = main_x_center, y = conclusion_center_y + 0.009,
    gp = gpar(fontsize = 10.5, fontface = "bold"), just = "center"
  )
  grid.text(
    "by transcriptomic Mendelian randomization",
    x = main_x_center, y = conclusion_center_y - 0.009,
    gp = gpar(fontsize = 9.5), just = "center"
  )
  # v16: Future line 제거 (사용자 요청)

  popViewport()
}

# --- Render ------------------------------------------------------------------
# SVG (vector)
svglite::svglite(out_svg, width = 10.5, height = 13.5)
draw_workflow_v16()
dev.off()

# PNG (high-res)
png(out_png, width = 2650, height = 3400, res = 250)
draw_workflow_v16()
dev.off()

# PDF
pdf(out_pdf, width = 10.5, height = 13.5)
draw_workflow_v16()
dev.off()

# --- Lock report -------------------------------------------------------------
cat("\n========== Figure 1 v16 (IOVS style, 7 polish) — LOCK REPORT ==========\n")
cat("SVG:", out_svg, "—", file.size(out_svg), "bytes\n")
cat("PNG:", out_png, "—", file.size(out_png), "bytes (2650 px wide)\n")
cat("PDF:", out_pdf, "—", file.size(out_pdf), "bytes\n")
cat("\n--- v16 design: IOVS Wang Y 2024 Figure 1 style ---\n")
cat("  STYLE: Monochrome (white background, black borders, gray headers)\n")
cat("         Rectangular boxes with sub-box partitions\n")
cat("         Bold headers + plain body, no decoration\n")
cat("\n--- Critique 80% accepted ---\n")
cat("  ACCEPTED:\n")
cat("    [+] 4-block hierarchy: Data \u2192 MR \u2192 Validation \u2192 Anchors \u2192 Conclusion\n")
cat("    [+] Network + Docking moved to dashed side box (exploratory)\n")
cat("    [+] Title: 'Study design and evidence hierarchy' (publication-style)\n")
cat("    [+] Validation 6-fold \u2192 3 groups (Replication / Robustness / Specificity)\n")
cat("    [+] Single-color, IOVS aesthetic\n")
cat("    [+] Side box marked 'Did not resolve atropine's direct target' (honest)\n")
cat("    [+] Tier A/B anchor names with biological identifiers\n")
cat("\n  PRESERVED (our verified data):\n")
cat("    [=] 117 candidates \u2192 112 with valid instruments (locked, accurate)\n")
cat("    [=] Bonferroni 4.27e-4 (0.05/117)\n")
cat("    [=] RDH5 0.991, CD55 0.801, TGFB1 0.944, CTNNB1 0.767, FBN1 0.702\n")
cat("    [=] CREAM N=542,934, UKB N=460,536, eQTLGen 31,684\n")
cat("    [=] Atropine 128, Myopia 195\n")
cat("\n  CONSERVATIVE NOT-REMOVED (v1 paper identity):\n")
cat("    [~] Docking kept in side box (not main path) \u2014 v1 'Genetic AND structural' identity\n")
cat("    [~] Network kept in side box \u2014 47 intersection number preserved\n")
cat("    [~] Both clearly marked as exploratory, did not resolve direct target\n")
cat("=============================================================\n")
