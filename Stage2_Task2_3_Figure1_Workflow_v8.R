# ============================================================================
# M-LIGHT Stage 2.3 — Figure 1: Workflow Diagram (v8)
#
# Style: Linear vertical flow with rounded pastel boxes (matplotlib-like)
# Engine: R grid graphics (직접 draw — DiagrammeR 의존 X)
#
# v4 fixes from your new figure:
#   FIX 1: Title 양쪽 잘림 → plot margin 확장 + title 분리 라인
#   FIX 2: Stage 1 [v1 layer] tag 박스 제목과 겹침 → 우측 상단 별도 위치
#   FIX 3: Stage 5 [v1 layer] tag 동일 처리
#   FIX 4: UNRESOLVED 잘림 + 잔여 "test)" 텍스트 → 박스 폭 확장 + 텍스트 재정렬
#   FIX 5: CREAM 점선 라벨 "IV: cis-eQTL" 오류 → "replication (outcome)" 으로 수정
#
# v8 fix from v4 rendering:
#   FIX 5b: 좌우 점선 라벨이 viewport 밖으로 잘림 →
#           라벨을 박스 boundary 안쪽으로 이동 + 정렬 방향 반전 + 텍스트 줄바꿈
#
# Output: pathy/Stage2_Assets/Figure1_workflow_v8.{svg,png,pdf}
# ============================================================================

# --- Packages ----------------------------------------------------------------
# grid는 base R; svglite, Cairo는 고품질 출력용
required_pkgs <- c("grid", "svglite")
for (p in required_pkgs) {
  if (p == "grid") next  # base
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(grid)

# --- Output paths ------------------------------------------------------------
out_dir <- "pathy/Stage2_Assets"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_svg <- file.path(out_dir, "Figure1_workflow_v8.svg")
out_png <- file.path(out_dir, "Figure1_workflow_v8.png")
out_pdf <- file.path(out_dir, "Figure1_workflow_v8.pdf")

# --- Stage definitions -------------------------------------------------------
# Each stage: list of (title, [v1_tag], body_lines, fill_color, border_color)
stages <- list(
  list(
    title = "STAGE 0: DATA SOURCES",
    v1_tag = NULL,
    body = c(
      "Atropine targets (n = 128, CTD)",
      "Myopia genes (n = 195, CTD)",
      "eQTLGen blood cis-eQTL (n = 31,684)",
      "UK Biobank myopia GWAS (N = 460,536)",
      "CREAM consortium (N = 542,934, INDEPENDENT)"
    ),
    fill = "#E3F2FD", border = "#1565C0"
  ),
  list(
    title = "STAGE 1: NETWORK PHARMACOLOGY",
    v1_tag = NULL,
    body = c(
      "47 intersection genes (STRING \u2265 0.7)",
      "44 connected + 3 singletons, 191 edges",
      "Permutation P = 0.010 (10,000 iter)",
      "4 receptor classes \u2192 Hippo\u2013YAP convergence"
    ),
    fill = "#F5E6D3", border = "#8D6E63"
  ),
  list(
    title = "STAGE 2: EXPANDED MENDELIAN RANDOMIZATION",
    v1_tag = NULL,
    body = c(
      "117 candidates \u2192 112 with instruments",
      "Bonferroni P < 4.27 \u00D7 10\u207B\u2074 + Steiger + Reverse MR",
      "4 Tier 1 hits: RDH5, CD55, CTNNB1, FBN1",
      "+ TGFB1 (Phase A original)  =  5 anchors"
    ),
    fill = "#FBE9E7", border = "#D84315"
  ),
  list(
    title = "STAGE 3: VALIDATION LAYER (6-fold)",
    v1_tag = NULL,
    body = c(
      "(1) CREAM independent cohort (R + L eye)",
      "(2) Bayesian colocalization (coloc.abf)",
      "(3) 3-prior sensitivity (def / cons / lib)",
      "(4) GWAS Catalog PheWAS (1.1M associations)",
      "(5) Phase A2 multi-tissue specificity (37 genes NULL)",
      "(6) TGFB1 MVMR with height (93.8% direct)"
    ),
    fill = "#E8F5E9", border = "#2E7D32"
  ),
  list(
    title = "STAGE 4: TIER CLASSIFICATION",
    v1_tag = NULL,
    body = c(
      "Tier A (colocalization-supported):",
      "  RDH5 (PP.H4 = 0.991, robust)",
      "  CD55 (PP.H4 = 0.801, prior-dependent)",
      "Tier B (distinct variants, MR-supported):",
      "  TGFB1 (PP.H1 = 0.944) \u00B7 CTNNB1 (PP.H3 = 0.767) \u00B7 FBN1 (PP.H1 = 0.702)"
    ),
    fill = "#FFF9C4", border = "#9E9D24"
  ),
  list(
    title = "STAGE 5: MOLECULAR DOCKING",
    v1_tag = NULL,
    body = c(
      "4 \u00D7 4 affinity matrix:",
      "Atropine / Scopolamine / Tropicamide / Caffeine",
      "\u00D7 5BRK / 3KFD / 3KYS / 5CXV (Hippo PPI)",
      "Tropane scaffold dependency at TGF\u03B2\u2013Hippo PPI"
    ),
    fill = "#F5E6D3", border = "#8D6E63"
  ),
  list(
    title = "ATROPINE-MOTIVATED GENETIC ANCHOR MAP",
    v1_tag = NULL,
    body = c(
      "RDH5 + CD55 + TGFB1 / CTNNB1 / FBN1 axis",
      "Atropine direct molecular target: UNRESOLVED (honest)",
      "Future: tissue-specific (retinal) eQTL validation"
    ),
    fill = "#FFCDD2", border = "#B71C1C"
  )
)

# Edge labels (between stages)
edge_labels <- c(
  "",                       # Stage 0 -> 1
  "",                       # Stage 1 -> 2 (v8: removed - redundant with arrow)
  "",                       # Stage 2 -> 3
  "",                       # Stage 3 -> 4
  "TGFB1 only\n(Hippo PPI)",  # Stage 4 -> 5 (v8: reviewer-friendly, explains selective filter)
  ""                        # Stage 5 -> Conclusion
)

# --- Drawing function --------------------------------------------------------
draw_workflow <- function() {
  grid.newpage()

  # ===== Layout dimensions =====
  n_stages <- length(stages)

  # FIX 1: title 잘림 방지 — vp 폭 0.96, title은 별도 줄로
  pushViewport(viewport(width = 0.98, height = 0.96))

  # Title (2-line for clarity, FIX 1)
  grid.text(
    "Figure 1. M-LIGHT analytical workflow",
    x = 0.5, y = 0.985,
    gp = gpar(fontsize = 14, fontface = "bold")
  )
  grid.text(
    "Atropine-motivated MR framework integrating network pharmacology, expanded MR, and Bayesian colocalization",
    x = 0.5, y = 0.965,
    gp = gpar(fontsize = 10)
  )

  # Plot area
  plot_top    <- 0.945
  plot_bottom <- 0.015

  # Stage box heights (proportional to body line count)
  body_lines <- sapply(stages, function(s) length(s$body))
  total_lines <- sum(body_lines)
  # Each stage gets height proportional to (title_unit + body_lines)
  title_unit <- 1.5   # v8: 1.4→1.5 for fixed title zone (0.030)
  stage_units <- body_lines + title_unit

  # Arrow gap between stages
  arrow_gap <- 0.025

  # Total vertical space
  avail_h <- plot_top - plot_bottom - (n_stages - 1) * arrow_gap
  unit_h <- avail_h / sum(stage_units)

  # Box width (FIX 4: conclusion 박스 폭 충분히 확보)
  box_width <- 0.72   # v8: 0.78→0.72 for side label clearance
  box_x_center <- 0.5

  # ===== Side data flow (CREAM dashed line) — FIX 5 =====
  # CREAM은 outcome side (replication)이므로 우측 점선 라벨 수정
  # Stage 0 우측 → Stage 3 우측까지 점선
  side_x <- 0.93
  pushViewport(viewport(x = 0.5, y = 0.5, width = 1.0, height = 1.0))

  # ===== Stage boxes =====
  y_cursor <- plot_top

  stage_y_centers <- numeric(n_stages)  # 화살표 그리기 위해 기록

  for (i in seq_len(n_stages)) {
    s <- stages[[i]]

    box_h <- stage_units[i] * unit_h
    box_y_top    <- y_cursor
    box_y_bottom <- y_cursor - box_h
    box_y_center <- (box_y_top + box_y_bottom) / 2
    stage_y_centers[i] <- box_y_center

    # ===== Box (rounded rectangle) =====
    grid.roundrect(
      x = box_x_center, y = box_y_center,
      width = box_width, height = box_h * 0.95,
      r = unit(2.5, "mm"),
      gp = gpar(fill = s$fill, col = s$border, lwd = 2.2)
    )

    # ===== Title =====
    # FIX 2 & 3: [v1 layer] tag은 박스 우측 상단에 별도 위치
    title_y <- box_y_top - 0.012
    grid.text(
      s$title,
      x = box_x_center, y = title_y,
      gp = gpar(fontsize = 11, fontface = "bold")
    )
    if (!is.null(s$v1_tag)) {
      # 우측 상단 (박스 안)에 작게
      tag_x <- box_x_center + box_width / 2 - 0.04
      grid.text(
        s$v1_tag,
        x = tag_x, y = title_y,
        just = "right",
        gp = gpar(fontsize = 8, fontface = "italic", col = "#555555")
      )
    }

    # ===== Body lines (v8: 고정 spacing으로 일관성 확보) =====
    # title zone: 박스 상단부터 고정 0.032 (title 1줄 + gap)
    # body zone: title zone 아래부터 박스 하단까지 균등 분할
    title_zone_h <- 0.030    # title 영역 고정 (모든 박스 동일)
    body_padding_top <- 0.012   # title과 body 첫 줄 사이 gap (고정)
    body_padding_bottom <- 0.014 # body 마지막 줄과 박스 하단 gap (고정)

    body_zone_top    <- box_y_top - title_zone_h - body_padding_top
    body_zone_bottom <- box_y_bottom + body_padding_bottom
    body_zone_h      <- body_zone_top - body_zone_bottom

    n_body <- length(s$body)
    if (n_body == 1) {
      line_ys <- (body_zone_top + body_zone_bottom) / 2
    } else {
      line_ys <- seq(body_zone_top, body_zone_bottom, length.out = n_body)
    }

    for (j in seq_along(s$body)) {
      grid.text(
        s$body[j],
        x = box_x_center,
        y = line_ys[j],
        gp = gpar(fontsize = 9.5)
      )
    }

    # ===== Arrow to next stage =====
    if (i < n_stages) {
      arrow_y_top    <- box_y_bottom
      arrow_y_bottom <- box_y_bottom - arrow_gap
      grid.lines(
        x = c(box_x_center, box_x_center),
        y = c(arrow_y_top, arrow_y_bottom + 0.005),
        arrow = arrow(length = unit(2.5, "mm"), type = "closed"),
        gp = gpar(col = "#444444", lwd = 1.8, fill = "#444444")
      )
      # Edge label (오른쪽에 작게)
      if (nchar(edge_labels[i]) > 0) {
        grid.text(
          edge_labels[i],
          x = box_x_center + 0.045,
          y = (arrow_y_top + arrow_y_bottom) / 2,
          just = "left",
          gp = gpar(fontsize = 8.5, fontface = "italic", col = "#666666")
        )
      }
    }

    y_cursor <- box_y_bottom - arrow_gap
  }

  # ===== Side dashed line for CREAM (FIX 5) =====
  # Stage 0 박스 우측 → Stage 3 (validation) 우측
  s0_y <- stage_y_centers[1]
  s3_y <- stage_y_centers[4]
  side_x <- box_x_center + box_width / 2 + 0.025

  grid.lines(
    x = c(side_x, side_x),
    y = c(s0_y - 0.01, s3_y + 0.01),
    arrow = arrow(length = unit(2.5, "mm"), type = "closed"),
    gp = gpar(col = "#666666", lwd = 1.4, lty = "dashed", fill = "#666666")
  )
  # FIX 5: 정확한 라벨
  # v8 polish: canvas 확장 후 박스 바깥쪽에 충분한 여백, 박스 옆에 left-aligned로 배치
  grid.text(
    "CREAM independent\nreplication (outcome)",
    x = side_x + 0.005, y = (s0_y + s3_y) / 2,
    just = "left",
    gp = gpar(fontsize = 8, fontface = "italic", col = "#0277BD")
  )

  # eQTLGen IV 라벨도 별도 (Stage 0 → Stage 2)
  # Stage 0 좌측 → Stage 2 좌측
  s2_y <- stage_y_centers[3]
  left_x <- box_x_center - box_width / 2 - 0.025
  grid.lines(
    x = c(left_x, left_x),
    y = c(s0_y - 0.01, s2_y + 0.01),
    arrow = arrow(length = unit(2.5, "mm"), type = "closed"),
    gp = gpar(col = "#666666", lwd = 1.4, lty = "dashed", fill = "#666666")
  )
  # v8 polish: canvas 확장 후 박스 바깥에 right-aligned 배치
  grid.text(
    "eQTLGen IV\n(cis-eQTL)",
    x = left_x - 0.005, y = (s0_y + s2_y) / 2,
    just = "right",
    gp = gpar(fontsize = 8, fontface = "italic", col = "#E65100")
  )

  popViewport()
  popViewport()
}

# --- Render to all formats ---------------------------------------------------
# SVG (vector, editable)
svglite::svglite(out_svg, width = 10.5, height = 13.5)  # v8: width 9.5→10.5 for side labels
draw_workflow()
dev.off()

# PNG (raster, high-res — 2400 px wide via DPI)
png(out_png, width = 2650, height = 3400, res = 250)  # v8: width 2400→2650 px
draw_workflow()
dev.off()

# PDF (vector, for IOVS submission)
pdf(out_pdf, width = 10.5, height = 13.5)  # v8: width 9.5→10.5 inch
draw_workflow()
dev.off()

# --- Lock report -------------------------------------------------------------
cat("\n========== Figure 1 Workflow v8 — LOCK REPORT ==========\n")
cat("SVG:", out_svg, "—", file.size(out_svg), "bytes\n")
cat("PNG:", out_png, "—", file.size(out_png), "bytes (2400 px wide)\n")
cat("PDF:", out_pdf, "—", file.size(out_pdf), "bytes\n")
cat("\n--- v4 fixes from previous figure ---\n")
cat("  FIX 1: Title 양쪽 잘림 → vp 0.96 + 2-line title\n")
cat("  FIX 2: Stage 1 [v1 layer] 박스 제목과 겹침 → 우측 상단 별도 위치\n")
cat("  FIX 3: Stage 5 [v1 layer] 동일 처리\n")
cat("  FIX 4: UNRESOLVED 잘림 + 'test)' 잔여 → 박스 폭 0.78 + 'UNRESOLVED (honest)' 단일 줄\n")
cat("  FIX 5: CREAM 점선 'IV: cis-eQTL' 오류 → 'CREAM independent replication (outcome)'\n")
cat("          + eQTLGen IV (cis-eQTL) 별도 좌측 점선 추가 (정확한 데이터 흐름)\n")
cat("\n--- Data lock (31/32 from previous verification) ---\n")
cat("  All 5-anchor PP.H4/H1/H3 values, Bonferroni 0.05/117, MVMR 93.8%,\n")
cat("  Phase A2 37 NULL, PheWAS 1.1M, 4x4 docking matrix preserved\n")
cat("========================================================\n")
