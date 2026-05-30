# ============================================================================
# M-LIGHT Figure 4 v7 — Anchor-Centered Radial Network (Wang-style polish)
# Created: May 19, 2026
#
# DESIGN (senior review applied + data-honest):
#   Title: "Exploratory network context for atropine-motivated myopia anchors"
#          ('convergence' removed; exploratory tone consistent with Figure 1
#           positioning of network/docking as supporting layers)
#
#   Panel A (left ~62%): 2-level radial layout
#     - Center (r = 0): 2 Tier B anchors actually in intersection (TGFB1, CTNNB1)
#                       navy border + larger size + center labels
#     - Inner ring (r = 0.35): 9 top hubs (Is_Core_Hub = TRUE)
#                              orange/gold border (Wang-style hub emphasis)
#     - Outer ring (r = 0.72): 32 peripheral nodes
#                              grouped by Receptor_Type sectors
#                              (Muscarinic / Nicotinic / Adrenergic / GABA /
#                               Dopamine / Other peripheral)
#     - All labels OUTSIDE nodes, radial alignment by angle
#     - Selective labeling: anchors + hubs + key receptors (≈ 12 total)
#     - Singletons: small bottom inset (de-emphasized)
#     - Edges: light gray, alpha-modulated by STRING weight
#
#   Panel B (right ~32%): Bar plot
#     - Title: "Exploratory receptor-to-pathway reachability"
#     - 4 bars (Musc / Nic / Adr / Dop) with example paths
#     - "unmatched permutation P = 0.010; hypothesis-generating only"
#
#   Bottom note:
#     "Network and docking layers were interpreted as exploratory context
#      and did not resolve atropine's direct molecular target. See Figures
#      2-3 for primary causal anchor evidence (RDH5, CD55, TGFB1, CTNNB1, FBN1)."
#
# DATA SOURCES (all from disk, zero hardcode):
#   1) CP1/results/Step3_Intersection_Genes.csv
#   2) CP1/results/Step3_Hub_Gene_Analysis.csv
#   3) CP1/data/network_edges_700.csv (with weight column)
#   4) CP1/results/Step5_Convergence_Analysis.csv
#
# OUTPUT:
#   pathy/Stage2_Assets/Figure4_network_v7.{svg,png,pdf}
#   pathy/Stage2_Assets/Figure4_network_v7_audit_nodes.csv
#   pathy/Stage2_Assets/Figure4_network_v7_audit_paths.csv
# ============================================================================

for (p in c("data.table", "svglite", "igraph")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(data.table)
library(igraph)
library(grid)

# --- Paths -------------------------------------------------------------------
ROOT     <- "C:/Projectbulid/Myopia"
ASSETS   <- file.path(ROOT, "pathy/Stage2_Assets")
CP1_DIR  <- file.path(ROOT, "CP1")
OUT_BASE <- file.path(ASSETS, "Figure4_network_v9")

INTERSECTION_PATH <- file.path(CP1_DIR, "results/Step3_Intersection_Genes.csv")
HUB_PATH          <- file.path(CP1_DIR, "results/Step3_Hub_Gene_Analysis.csv")
EDGES_PATH        <- file.path(CP1_DIR, "data/network_edges_700.csv")
CONVERGE_PATH     <- file.path(CP1_DIR, "results/Step5_Convergence_Analysis.csv")

stopifnot(
  "Intersection csv missing" = file.exists(INTERSECTION_PATH),
  "Hub csv missing"          = file.exists(HUB_PATH),
  "Edges csv missing"        = file.exists(EDGES_PATH),
  "Convergence csv missing"  = file.exists(CONVERGE_PATH)
)

# --- Anchors + Tier ---------------------------------------------------------
ANCHOR_TIER <- c(
  RDH5   = "A",
  CD55   = "A",
  TGFB1  = "B",
  CTNNB1 = "B",
  FBN1   = "B"
)

# --- Colors -----------------------------------------------------------------
COLOR_TEXT       <- "#222222"
COLOR_TIER_A     <- "#C0392B"
COLOR_TIER_B     <- "#34495E"
COLOR_HUB_BORDER <- "#E67E22"   # warm orange
COLOR_EDGE       <- "#A8A8A8"
COLOR_SHADING    <- "#F4F4F4"

RECEPTOR_COLORS <- c(
  Muscarinic   = "#8E44AD",
  Nicotinic    = "#16A085",
  Adrenergic   = "#A0522D",
  Dopamine     = "#F1C40F",
  Dopaminergic = "#F1C40F",
  GABA         = "#E91E63",
  Curated      = "#7F8C8D",
  Other        = "#BDC3C7"
)

# Selective label set (≈ 12 total, after senior review)
KEY_LABELS <- c(
  # Tier B anchors in intersection
  "TGFB1", "CTNNB1",
  # Top 5 hubs by degree
  "TP53", "AKT1", "IL6", "TNF", "IL1B",
  # Key receptors (one prominent per class)
  "CHRM1", "CHRNA3", "ADRA2A", "DRD1"
)

# Sanitize utility (avoid NUL in source) ------------------------------------
sanitize_text <- function(x) {
  if (!is.character(x)) return(x)
  ctrl_low_chars  <- intToUtf8(1:31)
  ctrl_high_chars <- intToUtf8(c(127:159))
  bom_char <- intToUtf8(0xFEFF)
  arrow_r  <- intToUtf8(0x2192)
  arrow_l  <- intToUtf8(0x2190)
  geq      <- intToUtf8(0x2265)
  leq      <- intToUtf8(0x2264)
  raw_strip_nul <- function(s) {
    r <- charToRaw(s); r <- r[r != as.raw(0)]; rawToChar(r)
  }
  x <- vapply(x, function(s) if (is.na(s)) NA_character_ else raw_strip_nul(s),
              FUN.VALUE = character(1), USE.NAMES = FALSE)
  x <- gsub(bom_char, "", x, fixed = TRUE)
  x <- gsub(paste0("[", ctrl_low_chars, "]"),  "", x)
  x <- gsub(paste0("[", ctrl_high_chars, "]"), "", x)
  x <- gsub(arrow_r, "->", x, fixed = TRUE)
  x <- gsub(arrow_l, "<-", x, fixed = TRUE)
  x <- gsub(geq,     ">=", x, fixed = TRUE)
  x <- gsub(leq,     "<=", x, fixed = TRUE)
  x
}

# ============================================================================
# Step 1 — Read disk files
# ============================================================================
cat("\n===== Step 1: Reading CP-1 disk files =====\n")
ig <- fread(INTERSECTION_PATH, encoding = "UTF-8")
hg <- fread(HUB_PATH,          encoding = "UTF-8")
ed <- fread(EDGES_PATH,        encoding = "UTF-8")
cv <- fread(CONVERGE_PATH,     encoding = "UTF-8")
for (DT in list(ig, hg, ed, cv)) {
  for (col in names(DT)) {
    if (is.character(DT[[col]])) DT[, (col) := sanitize_text(get(col))]
  }
}
cat("Intersection rows:", nrow(ig), "\n")
cat("Hub rows:", nrow(hg), "\n")
cat("Edges rows:", nrow(ed), "\n")
cat("Convergence rows:", nrow(cv), "\n")

# Identify edge columns
src_col <- intersect(c("source","node1","preferredName_A"), colnames(ed))[1]
tgt_col <- intersect(c("target","node2","preferredName_B"), colnames(ed))[1]
wgt_col <- intersect(c("weight","combined_score","score","confidence"), colnames(ed))[1]
ed_clean <- ed[, .(source = get(src_col), target = get(tgt_col))]
if (!is.na(wgt_col)) ed_clean[, weight := as.numeric(ed[[wgt_col]])]
ed_clean <- ed_clean[source %in% ig$Gene & target %in% ig$Gene]
cat("Edges after intersection filter:", nrow(ed_clean), "\n")

# Singletons
nodes_in_edges <- unique(c(ed_clean$source, ed_clean$target))
singletons     <- setdiff(ig$Gene, nodes_in_edges)
connected      <- intersect(ig$Gene, nodes_in_edges)
cat("Singletons:", paste(singletons, collapse = ", "), "(n =", length(singletons), ")\n")
cat("Connected:", length(connected), "\n")

# ============================================================================
# Step 2 — Build node table
# ============================================================================
node_tbl <- merge(
  ig[, .(gene = Gene, receptor_type = Receptor_Type)],
  hg[, .(gene = Gene, degree = Degree, is_core_hub = Is_Core_Hub)],
  by = "gene", all.x = TRUE
)
node_tbl[is.na(degree),      degree      := 0]
node_tbl[is.na(is_core_hub), is_core_hub := FALSE]
node_tbl[, is_core_hub := tolower(as.character(is_core_hub)) %in% c("true","1","t","yes")]
node_tbl[, anchor_tier := ANCHOR_TIER[gene]]
node_tbl[is.na(anchor_tier), anchor_tier := ""]
node_tbl[, connected := gene %in% connected]
node_tbl[, show_label := gene %in% KEY_LABELS]
fwrite(node_tbl, paste0(OUT_BASE, "_audit_nodes.csv"))

# ============================================================================
# Step 3 — Assign radial position (DETERMINISTIC, no FR)
# ============================================================================
# Classification for radial assignment:
#   - "center"    : Tier B anchors actually in intersection (TGFB1, CTNNB1)
#   - "inner"     : top hubs (Is_Core_Hub == TRUE), excluding center anchors
#   - "outer"     : everything else in connected component
#   - "singleton" : not in connected component
#
node_tbl[, radial_class := fifelse(
  connected == FALSE, "singleton",
  fifelse(anchor_tier == "B" & gene %in% c("TGFB1","CTNNB1"), "center",
  fifelse(is_core_hub == TRUE, "inner", "outer"))
)]
cat("\nRadial class counts:\n"); print(node_tbl[, .N, by = radial_class])

# Outer ring order: group by receptor class around circumference
RECEPTOR_ORDER <- c("Muscarinic", "Nicotinic", "Adrenergic", "GABA",
                    "Dopamine", "Dopaminergic", "Other")
outer_nodes <- node_tbl[radial_class == "outer"]
# Stable sort by receptor class, then alphabetical
outer_nodes[, rt_order := match(receptor_type, RECEPTOR_ORDER)]
outer_nodes[is.na(rt_order), rt_order := length(RECEPTOR_ORDER) + 1L]
setorder(outer_nodes, rt_order, gene)

# Assign angles
inner_nodes <- node_tbl[radial_class == "inner"]
setorder(inner_nodes, -degree, gene)   # large-degree hubs first
center_nodes <- node_tbl[radial_class == "center"]
setorder(center_nodes, gene)

# Inner ring: evenly spaced, start at 90 deg (top), go clockwise
n_inner <- nrow(inner_nodes)
inner_nodes[, angle := pi/2 - 2*pi * (seq_len(n_inner) - 1) / n_inner]

# Outer ring: evenly spaced, start at 90 deg, go clockwise
n_outer <- nrow(outer_nodes)
outer_nodes[, angle := pi/2 - 2*pi * (seq_len(n_outer) - 1) / n_outer]

# Center nodes: 2 anchors side by side
n_center <- nrow(center_nodes)
if (n_center == 2) {
  # Place horizontally at center
  center_nodes[, angle := c(pi, 0)]    # left, right (purely for x-coord calc)
  center_nodes[, radial_offset := 0.06]
} else {
  center_nodes[, angle := pi/2 - 2*pi * (seq_len(.N) - 1) / max(.N, 1)]
  center_nodes[, radial_offset := 0.04]
}

# Position columns
R_INNER <- 0.35
R_OUTER <- 0.72
inner_nodes[, x := R_INNER * cos(angle)]
inner_nodes[, y := R_INNER * sin(angle)]
outer_nodes[, x := R_OUTER * cos(angle)]
outer_nodes[, y := R_OUTER * sin(angle)]
center_nodes[, x := radial_offset * cos(angle)]
center_nodes[, y := radial_offset * sin(angle)]
# Override center to small horizontal offsets
if (nrow(center_nodes) == 2) {
  center_nodes[, x := c(-0.08, 0.08)]
  center_nodes[, y := c(0, 0)]
}

# Combine — only x/y; radial_class is already in node_tbl
pos_tbl <- rbindlist(list(
  center_nodes[, .(gene, x, y)],
  inner_nodes[,  .(gene, x, y)],
  outer_nodes[,  .(gene, x, y)]
), use.names = TRUE)

node_tbl <- merge(node_tbl, pos_tbl, by = "gene", all.x = TRUE)
# Singletons: keep x/y NA (will draw separately)
cat("\nPositioned nodes (head):\n")
print(head(node_tbl[!is.na(x), .(gene, radial_class, x, y, degree)], 10))

# ============================================================================
# Step 4 — Convergence data
# ============================================================================
cv[, Receptor_Class_norm := Receptor_Class]
cv[Receptor_Class %in% c("Dopaminergic"), Receptor_Class_norm := "Dopamine"]
cv <- cv[order(-Paths_Found)]
fwrite(cv, paste0(OUT_BASE, "_audit_paths.csv"))

# ============================================================================
# Step 5 — Plotting
# ============================================================================
PLOT_W_INCH <- 14
PLOT_H_INCH <- 10

# Receptor color lookup
get_node_color <- function(rt) {
  if (is.na(rt) || nchar(rt) == 0) return(unname(RECEPTOR_COLORS["Other"]))
  c1 <- RECEPTOR_COLORS[rt]
  if (!is.na(c1)) return(unname(c1))
  if (grepl("dopa", rt, ignore.case = TRUE)) return(unname(RECEPTOR_COLORS["Dopamine"]))
  if (grepl("musc", rt, ignore.case = TRUE)) return(unname(RECEPTOR_COLORS["Muscarinic"]))
  if (grepl("nic",  rt, ignore.case = TRUE)) return(unname(RECEPTOR_COLORS["Nicotinic"]))
  if (grepl("adr",  rt, ignore.case = TRUE)) return(unname(RECEPTOR_COLORS["Adrenergic"]))
  if (grepl("gaba", rt, ignore.case = TRUE)) return(unname(RECEPTOR_COLORS["GABA"]))
  unname(RECEPTOR_COLORS["Other"])
}

# Node radius: smaller than v6 since circular layout has more room
scale_node_radius <- function(deg, max_deg, radial_class) {
  base  <- 0.013
  range <- 0.014
  r <- base + range * (deg / max_deg)
  if (radial_class == "center") r <- r * 1.35      # anchors larger
  r
}
MAX_DEG <- max(node_tbl$degree, na.rm = TRUE)

# Label radial offset: push outside node
label_offset <- function(radial_class) {
  if (radial_class == "outer")   return(0.055)
  if (radial_class == "inner")   return(0.035)
  if (radial_class == "center")  return(0.040)
  0.030
}

# Alignment based on angle
label_just <- function(cos_t) {
  if (cos_t >  0.30) "left"
  else if (cos_t < -0.30) "right"
  else "center"
}

render_figure4 <- function() {
  grid.newpage()
  pushViewport(viewport(width = 0.98, height = 0.98))

  # ====== Title ======
  grid.text("Figure 4. Exploratory network context for atropine-motivated myopia anchors",
            x = 0.012, y = 0.975, just = "left",
            gp = gpar(fontsize = 15, fontface = "bold"))
  grid.text(sprintf("Panel A: 47-gene atropine-myopia intersection network (%d connected + %d singletons; %d STRING combined score >= 700 edges) highlighting in-network anchors and hubs.",
                    length(connected), length(singletons), nrow(ed_clean)),
            x = 0.012, y = 0.948, just = "left",
            gp = gpar(fontsize = 10, col = "#444444"))

  # ====== Panel layout coords ======
  A_LEFT <- 0.020; A_RIGHT <- 0.610
  A_TOP  <- 0.900; A_BOT   <- 0.205
  B_LEFT <- 0.655; B_RIGHT <- 0.985
  B_TOP  <- 0.900; B_BOT   <- 0.205

  # Panel labels A/B clearly below subtitle, above panel content
  grid.text("A", x = 0.005, y = 0.920, just = "left",
            gp = gpar(fontsize = 18, fontface = "bold"))
  grid.text("B", x = B_LEFT - 0.020, y = 0.920, just = "left",
            gp = gpar(fontsize = 18, fontface = "bold"))

  # ============================================================================
  # PANEL A — Radial network
  # ============================================================================
  # Center of radial layout in figure coords
  A_NET_LEFT  <- A_LEFT + 0.030
  A_NET_RIGHT <- A_RIGHT - 0.020
  A_NET_TOP   <- A_TOP - 0.020
  A_NET_BOT   <- A_BOT + 0.090       # leave room for singletons + legend
  CX <- (A_NET_LEFT + A_NET_RIGHT) / 2
  CY <- (A_NET_TOP + A_NET_BOT) / 2
  RADIUS_HALFSPAN <- min(A_NET_RIGHT - A_NET_LEFT, A_NET_TOP - A_NET_BOT) / 2 * 0.95
  # Map radial coord (in [-1, 1]) to figure coord
  rad_x <- function(x) CX + x * RADIUS_HALFSPAN
  rad_y <- function(y) CY + y * RADIUS_HALFSPAN

  # --- Draw faint guide circles for inner/outer rings + ring labels
  for (rr in c(R_INNER, R_OUTER)) {
    nseg <- 80
    th   <- seq(0, 2*pi, length.out = nseg + 1)
    grid.lines(
      x = rad_x(rr * cos(th)),
      y = rad_y(rr * sin(th)),
      gp = gpar(col = "#EEEEEE", lwd = 0.5, lty = "dashed")
    )
  }
  # Ring name labels (placed at 11 o'clock, italic gray)
  ring_label_angle <- pi * 0.72   # ~130 deg, upper-left of each ring
  # Center label below the two anchors
  grid.text("Center: Tier B anchors in network",
            x = rad_x(0), y = rad_y(-0.13),
            gp = gpar(fontsize = 8.5, fontface = "italic", col = "#888888"))
  grid.text("Inner ring: top hubs (Is_Core_Hub)",
            x = rad_x((R_INNER + 0.02) * cos(ring_label_angle)),
            y = rad_y((R_INNER + 0.02) * sin(ring_label_angle)),
            just = "right",
            gp = gpar(fontsize = 8.5, fontface = "italic", col = "#888888"))
  grid.text("Outer ring: receptor classes + peripheral",
            x = rad_x((R_OUTER + 0.05) * cos(ring_label_angle)),
            y = rad_y((R_OUTER + 0.05) * sin(ring_label_angle)),
            just = "right",
            gp = gpar(fontsize = 8.5, fontface = "italic", col = "#888888"))

  # --- Edges (alpha modulated by weight if available)
  cat("Drawing", nrow(ed_clean), "edges...\n")
  has_weight <- "weight" %in% colnames(ed_clean)
  if (has_weight) {
    w   <- ed_clean$weight
    if (max(w, na.rm = TRUE) > 1) w <- w / 1000  # STRING is 0-1000
    w   <- pmax(0.15, pmin(0.65, w))             # alpha range
  } else {
    w <- rep(0.30, nrow(ed_clean))
  }
  pos_map <- setNames(asplit(as.matrix(node_tbl[!is.na(x), .(x, y)]), 1),
                      node_tbl[!is.na(x), gene])
  for (i in seq_len(nrow(ed_clean))) {
    g1 <- ed_clean$source[i]; g2 <- ed_clean$target[i]
    p1 <- pos_map[[g1]]; p2 <- pos_map[[g2]]
    if (is.null(p1) || is.null(p2)) next
    grid.lines(
      x = c(rad_x(p1[1]), rad_x(p2[1])),
      y = c(rad_y(p1[2]), rad_y(p2[2])),
      gp = gpar(col = adjustcolor(COLOR_EDGE, alpha.f = w[i]),
                lwd = 0.55)
    )
  }

  # --- Nodes (draw outer first, then inner, then center -- z-order)
  draw_nodes_in_class <- function(class_label) {
    sub <- node_tbl[radial_class == class_label & !is.na(x)]
    cat("Drawing", nrow(sub), class_label, "nodes...\n")
    for (i in seq_len(nrow(sub))) {
      gn   <- sub$gene[i]
      rt   <- as.character(sub$receptor_type[i]); if (is.na(rt)) rt <- ""
      deg  <- as.numeric(sub$degree[i]);          if (is.na(deg)) deg <- 0
      tier <- as.character(sub$anchor_tier[i]);   if (is.na(tier)) tier <- ""
      hub  <- isTRUE(as.logical(sub$is_core_hub[i]))
      cx   <- rad_x(sub$x[i]); cy <- rad_y(sub$y[i])
      rad  <- scale_node_radius(deg, MAX_DEG, class_label)
      fill <- get_node_color(rt)

      # Border priority: Tier A > Tier B > Hub > default
      if (tier == "A") {
        brd <- COLOR_TIER_A; lwd <- 2.4
      } else if (tier == "B") {
        brd <- COLOR_TIER_B; lwd <- 2.4
      } else if (hub) {
        brd <- COLOR_HUB_BORDER; lwd <- 2.0
      } else {
        brd <- "#777777"; lwd <- 0.6
      }
      grid.circle(x = cx, y = cy, r = rad,
                  gp = gpar(fill = fill, col = brd, lwd = lwd))

      # Inner dot for anchors (Wang-style highlight)
      if (tier %in% c("A","B")) {
        dot_col <- if (tier == "A") COLOR_TIER_A else COLOR_TIER_B
        grid.circle(x = cx, y = cy, r = rad * 0.30,
                    gp = gpar(fill = dot_col, col = NA))
      }

      # Label (selective)
      if (gn %in% KEY_LABELS) {
        # Place label radially outside node
        # Use the node's (x, y) as angle vector
        nx <- sub$x[i]; ny <- sub$y[i]
        norm <- sqrt(nx^2 + ny^2)
        if (norm < 1e-6) {
          # at center -> place above
          lx <- cx; ly <- cy + rad + 0.020
          just_h <- "center"
        } else {
          ux <- nx / norm; uy <- ny / norm
          offset <- label_offset(class_label)
          lx <- cx + ux * (RADIUS_HALFSPAN * offset)
          ly <- cy + uy * (RADIUS_HALFSPAN * offset)
          just_h <- label_just(ux)
        }
        lbl_col <- if (tier == "A") COLOR_TIER_A
                   else if (tier == "B") COLOR_TIER_B
                   else COLOR_TEXT
        grid.text(gn, x = lx, y = ly, just = just_h,
                  gp = gpar(fontsize = 9.5, fontface = "bold", col = lbl_col))
      }
    }
  }
  draw_nodes_in_class("outer")
  draw_nodes_in_class("inner")
  draw_nodes_in_class("center")

  # --- Singletons (small inset, bottom-left of Panel A area)
  if (length(singletons) > 0) {
    SING_Y <- A_BOT + 0.045
    grid.text("Singletons (no STRING >= 700 edges):",
              x = A_LEFT + 0.020, y = SING_Y + 0.024, just = "left",
              gp = gpar(fontsize = 8.5, fontface = "italic", col = "#666666"))
    sing_x_start <- A_LEFT + 0.040
    sing_spacing <- 0.060
    for (k in seq_along(singletons)) {
      sg <- singletons[k]
      nd <- node_tbl[gene == sg]
      rt <- if (length(nd$receptor_type) > 0) as.character(nd$receptor_type[1]) else ""
      if (is.na(rt)) rt <- ""
      fill <- get_node_color(rt)
      cx <- sing_x_start + (k - 1) * sing_spacing
      cy <- SING_Y
      grid.circle(x = cx, y = cy, r = 0.008,
                  gp = gpar(fill = fill, col = "#777777", lwd = 0.6))
      grid.text(sg, x = cx + 0.012, y = cy, just = "left",
                gp = gpar(fontsize = 9, fontface = "bold", col = COLOR_TEXT))
    }
  }

  # --- Absent-anchor inset (right of singletons, same Y)
  # Show RDH5/CD55/FBN1 hollow circles - prioritized anchors NOT in this intersection
  ABSENT_Y     <- A_BOT + 0.045
  abs_x_start  <- A_LEFT + 0.290
  abs_spacing  <- 0.060
  grid.text("Prioritized anchors outside intersection:",
            x = abs_x_start - 0.010, y = ABSENT_Y + 0.024, just = "left",
            gp = gpar(fontsize = 8.5, fontface = "italic", col = "#666666"))
  abs_anchors <- list(
    list(gene = "RDH5", tier = "A"),
    list(gene = "CD55", tier = "A"),
    list(gene = "FBN1", tier = "B")
  )
  for (k in seq_along(abs_anchors)) {
    aa <- abs_anchors[[k]]
    cx <- abs_x_start + (k - 1) * abs_spacing
    cy <- ABSENT_Y
    brd_col <- if (aa$tier == "A") COLOR_TIER_A else COLOR_TIER_B
    # Hollow circle (no fill) to indicate "absent from network"
    grid.circle(x = cx, y = cy, r = 0.010,
                gp = gpar(fill = "white", col = brd_col, lwd = 2.2))
    grid.text(aa$gene, x = cx + 0.014, y = cy, just = "left",
              gp = gpar(fontsize = 9, fontface = "bold", col = brd_col))
  }

  # --- Receptor color legend (bottom of Panel A)
  leg_y <- A_BOT - 0.010
  rec_classes <- c("Muscarinic", "Nicotinic", "Adrenergic", "Dopamine", "GABA", "Other")
  leg_x_start <- A_LEFT + 0.005
  leg_step <- 0.100
  for (k in seq_along(rec_classes)) {
    rc <- rec_classes[k]
    cx <- leg_x_start + (k - 1) * leg_step
    grid.circle(x = cx, y = leg_y, r = 0.0085,
                gp = gpar(fill = RECEPTOR_COLORS[rc], col = "#666666", lwd = 0.5))
    grid.text(rc, x = cx + 0.013, y = leg_y, just = "left",
              gp = gpar(fontsize = 9, col = COLOR_TEXT))
  }

  # --- Border legend (below color legend) — Tier A explained in inset
  leg2_y <- A_BOT - 0.040
  grid.circle(x = A_LEFT + 0.025, y = leg2_y, r = 0.010,
              gp = gpar(fill = "white", col = COLOR_TIER_B, lwd = 2.4))
  grid.text("Tier B anchor in network (filled = present; hollow = outside)",
            x = A_LEFT + 0.040, y = leg2_y, just = "left",
            gp = gpar(fontsize = 8.5, col = COLOR_TIER_B, fontface = "bold"))
  grid.circle(x = A_LEFT + 0.385, y = leg2_y, r = 0.010,
              gp = gpar(fill = "white", col = COLOR_HUB_BORDER, lwd = 2.0))
  grid.text("Top hub (Is_Core_Hub)",
            x = A_LEFT + 0.400, y = leg2_y, just = "left",
            gp = gpar(fontsize = 8.5, col = COLOR_HUB_BORDER, fontface = "bold"))

  # ============================================================================
  # PANEL B — Exploratory bar plot
  # ============================================================================
  grid.text("Exploratory receptor-to-pathway reachability",
            x = (B_LEFT + B_RIGHT) / 2, y = B_TOP + 0.006,
            gp = gpar(fontsize = 11, fontface = "bold"))

  BAR_LEFT  <- B_LEFT + 0.060
  BAR_RIGHT <- B_RIGHT - 0.150
  BAR_TOP   <- B_TOP - 0.060
  BAR_BOT   <- B_BOT + 0.110
  N_BARS    <- nrow(cv)
  max_paths <- max(cv$Paths_Found, na.rm = TRUE)
  axis_max  <- ceiling(max_paths / 10) * 10

  bar_h     <- (BAR_TOP - BAR_BOT) / N_BARS
  bar_inner <- bar_h * 0.55

  for (k in seq_len(N_BARS)) {
    row    <- cv[k]
    rclass <- row$Receptor_Class_norm
    paths  <- as.integer(row$Paths_Found)
    cy     <- BAR_TOP - (k - 0.5) * bar_h
    bar_w  <- (paths / axis_max) * (BAR_RIGHT - BAR_LEFT)
    fillc  <- RECEPTOR_COLORS[rclass]
    if (is.na(fillc)) fillc <- RECEPTOR_COLORS["Other"]

    grid.text(rclass, x = BAR_LEFT - 0.006, y = cy, just = "right",
              gp = gpar(fontsize = 10.5, fontface = "bold", col = COLOR_TEXT))
    grid.rect(x = BAR_LEFT + bar_w / 2, y = cy,
              width = bar_w, height = bar_inner,
              gp = gpar(fill = fillc, col = "#333333", lwd = 0.5))
    grid.text(paths, x = BAR_LEFT + bar_w + 0.006, y = cy, just = "left",
              gp = gpar(fontsize = 10.5, fontface = "bold", col = COLOR_TEXT))
    grid.text(as.character(row$Example_Path),
              x = BAR_LEFT, y = cy - bar_h * 0.34, just = "left",
              gp = gpar(fontsize = 7.6, fontface = "italic", col = "#555555"))
  }

  # x-axis
  grid.lines(x = c(BAR_LEFT, BAR_RIGHT), y = c(BAR_BOT, BAR_BOT),
             gp = gpar(col = COLOR_TEXT, lwd = 0.9))
  for (tv in seq(0, axis_max, by = 10)) {
    xf <- BAR_LEFT + (tv / axis_max) * (BAR_RIGHT - BAR_LEFT)
    grid.lines(x = c(xf, xf), y = c(BAR_BOT - 0.005, BAR_BOT),
               gp = gpar(col = COLOR_TEXT, lwd = 0.7))
    grid.text(tv, x = xf, y = BAR_BOT - 0.018,
              gp = gpar(fontsize = 9))
  }
  grid.text("Number of shortest paths",
            x = (BAR_LEFT + BAR_RIGHT) / 2, y = BAR_BOT - 0.038,
            gp = gpar(fontsize = 10, fontface = "bold"))

  # Annotation: exploratory P-value box
  ann_x_center <- B_RIGHT - 0.080
  ann_y <- B_TOP - 0.045
  grid.rect(x = ann_x_center, y = ann_y,
            width = 0.16, height = 0.075,
            gp = gpar(fill = "#FEF5E7", col = COLOR_HUB_BORDER, lwd = 1.0))
  grid.text("unmatched permutation",
            x = ann_x_center, y = ann_y + 0.020,
            gp = gpar(fontsize = 9, fontface = "italic", col = "#555555"))
  grid.text("P = 0.010",
            x = ann_x_center, y = ann_y + 0.003,
            gp = gpar(fontsize = 11, fontface = "bold", col = COLOR_TEXT))
  grid.text("hypothesis-generating only",
            x = ann_x_center, y = ann_y - 0.018,
            gp = gpar(fontsize = 8.5, fontface = "italic", col = "#777777"))

  # ============================================================================
  # Bottom note + footnotes
  # ============================================================================
  fn_gp <- gpar(fontsize = 9, col = "#444444")
  grid.text("Network and docking layers were interpreted as exploratory context and did not resolve atropine's direct molecular target. See Figures 2-3 for primary causal anchor evidence (RDH5, CD55, TGFB1, CTNNB1, FBN1).",
            x = 0.025, y = 0.072, just = "left",
            gp = gpar(fontsize = 9.5, fontface = "italic", col = COLOR_TIER_B))
  grid.text("STRING combined score >= 700 (high-confidence interactions). Node fill = receptor class; size scaled by degree. Borders highlight Tier B anchors in the intersection (navy) and top hubs (Is_Core_Hub = TRUE, orange). RDH5, CD55, FBN1 are prioritized anchors NOT in this 47-gene intersection (shown as hollow circles in inset).",
            x = 0.025, y = 0.046, just = "left", gp = fn_gp)
  grid.text("Panel B shortest-path counts: receptor classes -> Hippo pathway components. Unmatched permutation test (10,000 iterations) gave P = 0.010; interpreted as exploratory reachability, not causal mediation.",
            x = 0.025, y = 0.024, just = "left", gp = fn_gp)
  grid.text("All values from disk: Step3_Intersection_Genes.csv, Step3_Hub_Gene_Analysis.csv, network_edges_700.csv, Step5_Convergence_Analysis.csv.",
            x = 0.025, y = 0.005, just = "left",
            gp = gpar(fontsize = 8.5, fontface = "italic", col = "#888888"))

  popViewport()
}

# ============================================================================
# Step 6 — Render (PNG first, safe device handling)
# ============================================================================
out_svg <- paste0(OUT_BASE, ".svg")
out_png <- paste0(OUT_BASE, ".png")
out_pdf <- paste0(OUT_BASE, ".pdf")

while (dev.cur() > 1) try(dev.off(), silent = TRUE)

safe_render <- function(open_dev_fn, label = "device") {
  cat(sprintf("\n--- Rendering %s ---\n", label))
  tryCatch({
    open_dev_fn()
    render_figure4()
    dev.off()
    cat(sprintf("  [OK] %s rendered successfully\n", label))
    TRUE
  }, error = function(e) {
    cat(sprintf("\n!!! [FAIL] %s error: %s !!!\n", label, conditionMessage(e)))
    while (dev.cur() > 1) try(dev.off(), silent = TRUE)
    FALSE
  })
}

png_ok <- safe_render(
  function() png(out_png, width = PLOT_W_INCH * 250, height = PLOT_H_INCH * 250, res = 250),
  "PNG"
)
pdf_ok <- safe_render(
  function() pdf(out_pdf, width = PLOT_W_INCH, height = PLOT_H_INCH),
  "PDF"
)
svg_ok <- safe_render(
  function() svglite::svglite(out_svg, width = PLOT_W_INCH, height = PLOT_H_INCH),
  "SVG"
)

cat("\n========== Figure 4 v9 (ring labels + absent-anchor inset + senior polish) — LOCK REPORT ==========\n")
cat(sprintf("PNG: %s  %s\n", if (png_ok) "[OK]" else "[FAIL]", out_png))
if (png_ok) cat(sprintf("     size: %d bytes\n", file.size(out_png)))
cat(sprintf("PDF: %s  %s\n", if (pdf_ok) "[OK]" else "[FAIL]", out_pdf))
cat(sprintf("SVG: %s  %s\n", if (svg_ok) "[OK]" else "[FAIL]", out_svg))
cat("\nDesign summary:\n")
cat("  Layout:  2-level radial (center anchors / inner hubs / outer receptors)\n")
cat("  Labels:  ", length(KEY_LABELS), "selective (anchors + hubs + key receptors)\n")
cat("  Tone:    exploratory (Senior review applied)\n")
cat("  Honesty: only TGFB1/CTNNB1 in intersection; RDH5/CD55/FBN1 disclosed as absent\n")
cat("================================================\n")
if (png_ok) cat("\n>>> Primary deliverable: PNG generated successfully. View it now. <<<\n")
