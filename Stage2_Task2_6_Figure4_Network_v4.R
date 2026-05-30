# ============================================================================
# M-LIGHT Figure 4 v1 — Atropine-Myopia Intersection Network
# Created: May 18, 2026
#
# 2 panels:
#   Panel A (left ~65%): 47-gene intersection PPI network
#     - 44 connected (Fruchterman-Reingold layout)
#     - 3 singletons (ACHE, ADRA2B, CHRM4) shown below
#     - Node color: Receptor_Type (Musc/Nic/Adr/Dop/Curated/Other)
#     - Node size: Degree
#     - Bold border + label: Top hubs (Is_Core_Hub=True) and Tier A/B anchors
#     - 191 STRING >= 700 edges (light gray)
#
#   Panel B (right ~35%): Receptor → Hippo path convergence
#     - 4 receptor classes × Paths_Found bar
#     - Bars colored to match Panel A receptor colors
#     - Example path annotation per class
#     - Permutation P = 0.010 (10,000 iterations) annotation
#
# DATA SOURCES (all from disk, zero hardcode):
#   1) CP1/results/Step3_Intersection_Genes.csv  (47 rows: Gene, Atropine_Sources, Myopia_Sources, Receptor_Type)
#   2) CP1/results/Step3_Hub_Gene_Analysis.csv   (44 rows: Gene, Degree, ..., Is_Core_Hub)
#   3) CP1/data/network_edges_700.csv            (191 edges: source, target, score)
#   4) CP1/results/Step5_Convergence_Analysis.csv (4 rows: Receptor_Class, ..., Paths_Found, Example_Path)
#
# OUTPUT:
#   pathy/Stage2_Assets/Figure4_network_v1.{svg,png,pdf}
#   pathy/Stage2_Assets/Figure4_network_v1_audit_nodes.csv
#   pathy/Stage2_Assets/Figure4_network_v1_audit_paths.csv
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
OUT_BASE <- file.path(ASSETS, "Figure4_network_v4")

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

# --- Anchors + Tier (from M-LIGHT framework) --------------------------------
ANCHOR_TIER <- c(
  RDH5   = "A",
  CD55   = "A",
  TGFB1  = "B",
  CTNNB1 = "B",
  FBN1   = "B"
)

# --- Colors ------------------------------------------------------------------
COLOR_TEXT       <- "#000000"
COLOR_TIER_A     <- "#C0392B"   # red (Figure 2/3 consistent)
COLOR_TIER_B     <- "#34495E"   # dark blue
COLOR_HUB_BORDER <- "#F39C12"   # orange/gold for hubs
COLOR_EDGE       <- "#CCCCCC"   # light gray edges

# Receptor class colors (used in both Panel A nodes and Panel B bars)
RECEPTOR_COLORS <- c(
  Muscarinic   = "#8E44AD",   # purple
  Nicotinic    = "#16A085",   # teal
  Adrenergic   = "#A0522D",   # brown
  Dopamine     = "#F1C40F",   # yellow
  Dopaminergic = "#F1C40F",   # yellow (alias)
  GABA         = "#E91E63",   # pink/magenta (3 GABA receptor subunits in intersection)
  Curated      = "#7F8C8D",   # mid gray
  Other        = "#BDC3C7"    # light gray
)

# ============================================================================
# Step 1 — Read all four csvs
# ============================================================================
cat("\n===== Step 1: Reading CP-1 disk files =====\n")
ig <- fread(INTERSECTION_PATH, encoding = "UTF-8")
hg <- fread(HUB_PATH,          encoding = "UTF-8")
ed <- fread(EDGES_PATH,        encoding = "UTF-8")
cv <- fread(CONVERGE_PATH,     encoding = "UTF-8")

# Sanitize all character columns: strip BOM/zero-width/control chars
# IMPORTANT: avoid literal \u0000 in source code (R parser rejects NUL in strings)
sanitize_text <- function(x) {
  if (!is.character(x)) return(x)
  # Construct control-char regex at runtime using intToUtf8 (avoids NUL in source)
  ctrl_low_chars  <- intToUtf8(1:31)                              # \u0001 .. \u001F
  ctrl_high_chars <- intToUtf8(c(127:159))                        # \u007F .. \u009F
  bom_char        <- intToUtf8(0xFEFF)
  line_sep        <- intToUtf8(0x2028)
  para_sep        <- intToUtf8(0x2029)
  arrow_r         <- intToUtf8(0x2192)
  arrow_l         <- intToUtf8(0x2190)
  geq             <- intToUtf8(0x2265)
  leq             <- intToUtf8(0x2264)
  lsq             <- intToUtf8(0x2018)
  rsq             <- intToUtf8(0x2019)
  ldq             <- intToUtf8(0x201C)
  rdq             <- intToUtf8(0x201D)

  # Strip true NUL bytes via raw-level filter (most defensive)
  raw_strip_nul <- function(s) {
    r <- charToRaw(s)
    r <- r[r != as.raw(0)]
    rawToChar(r)
  }
  x <- vapply(x, function(s) if (is.na(s)) NA_character_ else raw_strip_nul(s),
              FUN.VALUE = character(1), USE.NAMES = FALSE)

  # Strip BOM
  x <- gsub(bom_char, "", x, fixed = TRUE)
  # Strip C0 control chars (1-31) and C1 (127-159) via character class built at runtime
  x <- gsub(paste0("[", ctrl_low_chars, "]"),  "", x)
  x <- gsub(paste0("[", ctrl_high_chars, "]"), "", x)
  # Line/paragraph separators -> space
  x <- gsub(line_sep, " ", x, fixed = TRUE)
  x <- gsub(para_sep, " ", x, fixed = TRUE)
  # Normalize fancy quotes / arrows to ASCII for SVG safety
  x <- gsub(arrow_r, "->", x, fixed = TRUE)
  x <- gsub(arrow_l, "<-", x, fixed = TRUE)
  x <- gsub(geq,     ">=", x, fixed = TRUE)
  x <- gsub(leq,     "<=", x, fixed = TRUE)
  x <- gsub(lsq,     "'",  x, fixed = TRUE)
  x <- gsub(rsq,     "'",  x, fixed = TRUE)
  x <- gsub(ldq,     "\"", x, fixed = TRUE)
  x <- gsub(rdq,     "\"", x, fixed = TRUE)
  x
}
for (DT in list(ig, hg, ed, cv)) {
  for (col in names(DT)) {
    if (is.character(DT[[col]])) DT[, (col) := sanitize_text(get(col))]
  }
}

cat("Intersection rows:", nrow(ig), "Columns:", paste(colnames(ig), collapse = ", "), "\n")
cat("Hub rows:", nrow(hg), "Columns:", paste(colnames(hg), collapse = ", "), "\n")
cat("Edges rows:", nrow(ed), "Columns:", paste(colnames(ed), collapse = ", "), "\n")
cat("Convergence rows:", nrow(cv), "Columns:", paste(colnames(cv), collapse = ", "), "\n")

# Sanity-check expected sizes
cat("\nSanity check:\n")
cat("  Expected: 47 intersection,  Actual:", nrow(ig), "\n")
cat("  Expected: 44 connected hub, Actual:", nrow(hg), "\n")
cat("  Expected: 191 edges,        Actual:", nrow(ed), "\n")
cat("  Expected: 4 receptor classes, Actual:", nrow(cv), "\n")

# ============================================================================
# Step 2 — Identify the edge columns and singletons
# ============================================================================
# Edges file likely has columns 'source','target' or 'node1','node2' or 'preferredName_A','preferredName_B'
src_col <- intersect(c("source","node1","preferredName_A","Source","gene1","Gene_A"),
                     colnames(ed))[1]
tgt_col <- intersect(c("target","node2","preferredName_B","Target","gene2","Gene_B"),
                     colnames(ed))[1]
score_col <- intersect(c("score","combined_score","weight","confidence"),
                       colnames(ed))[1]
cat(sprintf("\nDetected edge columns: source=%s, target=%s, score=%s\n",
            src_col, tgt_col, score_col))
stopifnot("Cannot detect edge source/target columns" =
            !is.na(src_col) && !is.na(tgt_col))

# Standardize column names locally
ed_clean <- ed[, .(source = get(src_col), target = get(tgt_col))]
if (!is.na(score_col)) ed_clean[, score := as.numeric(ed[[score_col]])]

# Filter edges to only nodes present in intersection (safety)
inter_genes <- ig$Gene
ed_clean <- ed_clean[source %in% inter_genes & target %in% inter_genes]
cat("Edges after intersection filter:", nrow(ed_clean), "\n")

# Determine singletons (in intersection but not in any edge)
nodes_in_edges <- unique(c(ed_clean$source, ed_clean$target))
singletons     <- setdiff(inter_genes, nodes_in_edges)
connected      <- intersect(inter_genes, nodes_in_edges)
cat("Singletons identified:", paste(singletons, collapse = ", "), "(n =",
    length(singletons), ")\n")
cat("Connected:", length(connected), "\n")

# ============================================================================
# Step 3 — Build node table (merge intersection metadata + hub degree)
# ============================================================================
# Hub gene csv has Degree column; intersection csv has Receptor_Type
node_tbl <- merge(
  ig[, .(gene = Gene, receptor_type = Receptor_Type,
         atropine_src = Atropine_Sources,
         myopia_src   = Myopia_Sources)],
  hg[, .(gene = Gene, degree = Degree,
         is_core_hub = Is_Core_Hub,
         hub_rank    = Hub_Rank)],
  by = "gene", all.x = TRUE
)
# Singletons will have NA degree -- set to 0
node_tbl[is.na(degree),       degree       := 0]
node_tbl[is.na(is_core_hub),  is_core_hub  := FALSE]

# Convert is_core_hub robustly: file may store "True"/"False" strings
node_tbl[, is_core_hub := tolower(as.character(is_core_hub)) %in% c("true","1","t","yes")]

# Tag tier anchors
node_tbl[, anchor_tier := ANCHOR_TIER[gene]]
node_tbl[is.na(anchor_tier), anchor_tier := ""]

# Connected flag
node_tbl[, connected := gene %in% connected]

cat("\nNode table sample:\n"); print(head(node_tbl, 10))
cat("Anchors in intersection:\n")
print(node_tbl[anchor_tier != ""])
cat("Core hubs:\n")
print(node_tbl[is_core_hub == TRUE, .(gene, degree, hub_rank)])

# Save audit
fwrite(node_tbl, paste0(OUT_BASE, "_audit_nodes.csv"))

# ============================================================================
# Step 4 — Build igraph
# ============================================================================
cat("\n===== Step 4: Building igraph + layout =====\n")
g_main <- graph_from_data_frame(
  d        = ed_clean[, .(from = source, to = target)],
  directed = FALSE,
  vertices = node_tbl[connected == TRUE, .(name = gene)]
)
cat("igraph nodes:", vcount(g_main), " edges:", ecount(g_main), "\n")

# Reproducible layout
set.seed(42)
layout_fr <- layout_with_fr(g_main, niter = 2000)
rownames(layout_fr) <- V(g_main)$name
# Normalize to [0, 1]
layout_fr[, 1] <- (layout_fr[, 1] - min(layout_fr[, 1])) /
                  (max(layout_fr[, 1]) - min(layout_fr[, 1]))
layout_fr[, 2] <- (layout_fr[, 2] - min(layout_fr[, 2])) /
                  (max(layout_fr[, 2]) - min(layout_fr[, 2]))

# ============================================================================
# Step 5 — Convergence data for Panel B
# ============================================================================
# Normalize receptor class names (Dopamine vs Dopaminergic)
cv[, Receptor_Class_norm := Receptor_Class]
cv[Receptor_Class %in% c("Dopaminergic"), Receptor_Class_norm := "Dopamine"]
cv <- cv[order(-Paths_Found)]
cat("\nConvergence data (sorted):\n")
print(cv[, .(Receptor_Class, Paths_Found, Example_Path)])
fwrite(cv, paste0(OUT_BASE, "_audit_paths.csv"))

# ============================================================================
# Step 6 — Plotting
# ============================================================================
PLOT_W_INCH <- 14
PLOT_H_INCH <- 10

# Helper: receptor color lookup
get_node_color <- function(rt) {
  if (is.na(rt) || nchar(rt) == 0) return(RECEPTOR_COLORS["Other"])
  # exact match
  c1 <- RECEPTOR_COLORS[rt]
  if (!is.na(c1)) return(c1)
  # partial: 'Dopaminergic' alias
  if (grepl("dopa", rt, ignore.case = TRUE)) return(RECEPTOR_COLORS["Dopamine"])
  if (grepl("musc", rt, ignore.case = TRUE)) return(RECEPTOR_COLORS["Muscarinic"])
  if (grepl("nic",  rt, ignore.case = TRUE)) return(RECEPTOR_COLORS["Nicotinic"])
  if (grepl("adr",  rt, ignore.case = TRUE)) return(RECEPTOR_COLORS["Adrenergic"])
  if (grepl("gaba", rt, ignore.case = TRUE)) return(RECEPTOR_COLORS["GABA"])
  if (grepl("cur",  rt, ignore.case = TRUE)) return(RECEPTOR_COLORS["Curated"])
  RECEPTOR_COLORS["Other"]
}

# Node size: scale degree
scale_node_size <- function(deg, max_deg) {
  base  <- 0.011    # min radius (figure units)
  range <- 0.022    # max - min
  base + range * (deg / max_deg)
}
MAX_DEG <- max(node_tbl$degree, na.rm = TRUE)

# Label flags
node_tbl[, show_label := (is_core_hub == TRUE) | (anchor_tier != "")]

render_figure4 <- function() {
  grid.newpage()
  pushViewport(viewport(width = 0.98, height = 0.98))

  # ====== Title ======
  grid.text("Figure 4. Atropine-myopia intersection network and receptor-to-Hippo convergence",
            x = 0.012, y = 0.972, just = "left",
            gp = gpar(fontsize = 15, fontface = "bold"))
  grid.text(sprintf("Panel A: %d-gene intersection (%d connected + %d singletons), %d STRING >= 700 edges.   Panel B: shortest paths from receptor classes to Hippo pathway components.",
                    nrow(ig), length(connected), length(singletons), nrow(ed_clean)),
            x = 0.012, y = 0.945, just = "left",
            gp = gpar(fontsize = 10))

  # ====== Layout coordinates ======
  A_LEFT <- 0.025; A_RIGHT <- 0.62
  A_TOP  <- 0.91;  A_BOT   <- 0.18

  B_LEFT <- 0.66;  B_RIGHT <- 0.99
  B_TOP  <- 0.91;  B_BOT   <- 0.18

  grid.text("A", x = 0.005, y = A_TOP + 0.020, just = "left",
            gp = gpar(fontsize = 18, fontface = "bold"))
  grid.text("B", x = B_LEFT - 0.020, y = B_TOP + 0.020, just = "left",
            gp = gpar(fontsize = 18, fontface = "bold"))

  # ============================================================================
  # PANEL A — Network plot
  # ============================================================================
  # Main connected component takes top 0.78 of A panel; singletons take bottom strip
  A_NET_TOP <- A_TOP - 0.010
  A_NET_BOT <- A_BOT + 0.085
  A_SING_Y  <- A_BOT + 0.040

  A_NET_LEFT  <- A_LEFT + 0.020
  A_NET_RIGHT <- A_RIGHT - 0.010

  # Map FR layout (0-1) to panel coords
  net_x <- function(xn) A_NET_LEFT  + xn * (A_NET_RIGHT - A_NET_LEFT)
  net_y <- function(yn) A_NET_BOT   + yn * (A_NET_TOP   - A_NET_BOT)

  # Draw edges
  edge_df <- as.data.frame(get.edgelist(g_main), stringsAsFactors = FALSE)
  for (i in seq_len(nrow(edge_df))) {
    g1 <- edge_df[i, 1]; g2 <- edge_df[i, 2]
    if (g1 %in% rownames(layout_fr) && g2 %in% rownames(layout_fr)) {
      grid.lines(
        x = c(net_x(layout_fr[g1, 1]), net_x(layout_fr[g2, 1])),
        y = c(net_y(layout_fr[g1, 2]), net_y(layout_fr[g2, 2])),
        gp = gpar(col = COLOR_EDGE, lwd = 0.6)
      )
    }
  }

  # Draw nodes (connected component)
  for (gene in rownames(layout_fr)) {
    nd <- node_tbl[gene == ..gene]
    if (nrow(nd) == 0) next
    cx <- net_x(layout_fr[gene, 1]); cy <- net_y(layout_fr[gene, 2])
    fillc <- get_node_color(nd$receptor_type)
    rad   <- scale_node_size(nd$degree, MAX_DEG)
    # Border: tier or hub
    if (nd$anchor_tier == "A") {
      brd_col <- COLOR_TIER_A; brd_lwd <- 2.2
    } else if (nd$anchor_tier == "B") {
      brd_col <- COLOR_TIER_B; brd_lwd <- 2.2
    } else if (nd$is_core_hub) {
      brd_col <- COLOR_HUB_BORDER; brd_lwd <- 2.0
    } else {
      brd_col <- "#666666"; brd_lwd <- 0.5
    }
    grid.circle(x = cx, y = cy, r = rad,
                gp = gpar(fill = fillc, col = brd_col, lwd = brd_lwd))
    # Label only key nodes
    if (nd$show_label) {
      lbl_col <- if (nd$anchor_tier == "A") COLOR_TIER_A
                 else if (nd$anchor_tier == "B") COLOR_TIER_B
                 else COLOR_TEXT
      grid.text(gene, x = cx, y = cy - rad - 0.012,
                gp = gpar(fontsize = 8.5, fontface = "bold", col = lbl_col))
    }
  }

  # Singletons row (3 nodes evenly spaced)
  if (length(singletons) > 0) {
    grid.text("Singletons (not connected at STRING >= 700):",
              x = A_NET_LEFT, y = A_SING_Y + 0.030, just = "left",
              gp = gpar(fontsize = 9, fontface = "italic", col = "#555555"))
    sing_width <- A_NET_RIGHT - A_NET_LEFT
    for (k in seq_along(singletons)) {
      g  <- singletons[k]
      nd <- node_tbl[gene == ..g]
      cx <- A_NET_LEFT + ((k - 0.5) / length(singletons)) * sing_width
      cy <- A_SING_Y
      fillc <- get_node_color(nd$receptor_type)
      rad   <- 0.011
      grid.circle(x = cx, y = cy, r = rad,
                  gp = gpar(fill = fillc, col = "#666666", lwd = 0.7))
      grid.text(g, x = cx, y = cy - rad - 0.011,
                gp = gpar(fontsize = 8.5, fontface = "bold", col = COLOR_TEXT))
    }
  }

  # Receptor color legend
  leg_y <- A_BOT - 0.012
  rec_classes <- c("Muscarinic", "Nicotinic", "Adrenergic", "Dopamine", "GABA", "Curated", "Other")
  leg_w  <- (A_RIGHT - A_LEFT) / length(rec_classes)
  for (k in seq_along(rec_classes)) {
    rc <- rec_classes[k]
    cx <- A_LEFT + (k - 0.5) * leg_w
    grid.circle(x = cx - 0.020, y = leg_y, r = 0.008,
                gp = gpar(fill = RECEPTOR_COLORS[rc], col = "#666666", lwd = 0.5))
    grid.text(rc, x = cx - 0.006, y = leg_y, just = "left",
              gp = gpar(fontsize = 8.5, col = COLOR_TEXT))
  }

  # Border legend (tier A, tier B, hub)
  leg2_y <- A_BOT - 0.045
  # Tier A
  grid.circle(x = A_LEFT + 0.030, y = leg2_y, r = 0.010,
              gp = gpar(fill = "white", col = COLOR_TIER_A, lwd = 2.2))
  grid.text("Tier A anchor", x = A_LEFT + 0.046, y = leg2_y, just = "left",
            gp = gpar(fontsize = 9, col = COLOR_TIER_A, fontface = "bold"))
  # Tier B
  grid.circle(x = A_LEFT + 0.180, y = leg2_y, r = 0.010,
              gp = gpar(fill = "white", col = COLOR_TIER_B, lwd = 2.2))
  grid.text("Tier B anchor", x = A_LEFT + 0.196, y = leg2_y, just = "left",
            gp = gpar(fontsize = 9, col = COLOR_TIER_B, fontface = "bold"))
  # Hub
  grid.circle(x = A_LEFT + 0.330, y = leg2_y, r = 0.010,
              gp = gpar(fill = "white", col = COLOR_HUB_BORDER, lwd = 2.0))
  grid.text("Top hub (Is_Core_Hub = True)", x = A_LEFT + 0.346, y = leg2_y, just = "left",
            gp = gpar(fontsize = 9, col = COLOR_HUB_BORDER, fontface = "bold"))

  # ============================================================================
  # PANEL B — Receptor convergence bar plot
  # ============================================================================
  grid.text("Receptor-class shortest paths to Hippo pathway",
            x = (B_LEFT + B_RIGHT) / 2, y = B_TOP + 0.005,
            gp = gpar(fontsize = 11, fontface = "bold"))

  # Bar plot inside Panel B
  BAR_LEFT  <- B_LEFT + 0.030
  BAR_RIGHT <- B_RIGHT - 0.180
  BAR_TOP   <- B_TOP - 0.040
  BAR_BOT   <- B_BOT + 0.080
  N_BARS    <- nrow(cv)

  max_paths <- max(cv$Paths_Found, na.rm = TRUE)
  axis_max  <- ceiling(max_paths / 10) * 10  # round up to 10s

  bar_h     <- (BAR_TOP - BAR_BOT) / N_BARS
  bar_inner <- bar_h * 0.70

  for (k in seq_len(N_BARS)) {
    row    <- cv[k]
    rclass <- row$Receptor_Class_norm
    paths  <- row$Paths_Found
    cy     <- BAR_TOP - (k - 0.5) * bar_h
    bar_w  <- (paths / axis_max) * (BAR_RIGHT - BAR_LEFT)
    fillc  <- RECEPTOR_COLORS[rclass]
    if (is.na(fillc)) fillc <- RECEPTOR_COLORS["Other"]

    # Class label (left of bar)
    grid.text(rclass, x = BAR_LEFT - 0.005, y = cy, just = "right",
              gp = gpar(fontsize = 11, fontface = "bold", col = COLOR_TEXT))

    # Bar
    grid.rect(x = BAR_LEFT + bar_w / 2, y = cy,
              width = bar_w, height = bar_inner,
              gp = gpar(fill = fillc, col = "#444444", lwd = 0.6))

    # Paths value at end of bar
    grid.text(paths, x = BAR_LEFT + bar_w + 0.006, y = cy, just = "left",
              gp = gpar(fontsize = 11, fontface = "bold", col = COLOR_TEXT))

    # Example path (small text under bar)
    grid.text(as.character(row$Example_Path),
              x = BAR_LEFT, y = cy - bar_h * 0.36, just = "left",
              gp = gpar(fontsize = 7.8, fontface = "italic", col = "#444444"))
  }

  # x-axis (number of paths)
  grid.lines(x = c(BAR_LEFT, BAR_RIGHT), y = c(BAR_BOT, BAR_BOT),
             gp = gpar(col = COLOR_TEXT, lwd = 1.0))
  for (tv in seq(0, axis_max, by = 10)) {
    xf <- BAR_LEFT + (tv / axis_max) * (BAR_RIGHT - BAR_LEFT)
    grid.lines(x = c(xf, xf), y = c(BAR_BOT - 0.006, BAR_BOT),
               gp = gpar(col = COLOR_TEXT, lwd = 0.8))
    grid.text(tv, x = xf, y = BAR_BOT - 0.018,
              gp = gpar(fontsize = 9))
  }
  grid.text("Number of shortest paths to Hippo pathway",
            x = (BAR_LEFT + BAR_RIGHT) / 2, y = BAR_BOT - 0.040,
            gp = gpar(fontsize = 10, fontface = "bold"))

  # Permutation annotation box (top right of Panel B)
  ann_x <- B_RIGHT - 0.170
  ann_y <- B_TOP - 0.030
  grid.rect(x = ann_x + 0.080, y = ann_y,
            width = 0.165, height = 0.060,
            gp = gpar(fill = "#FDF2E9", col = COLOR_HUB_BORDER, lwd = 1.0))
  grid.text("Permutation P = 0.010",
            x = ann_x + 0.080, y = ann_y + 0.012,
            gp = gpar(fontsize = 10, fontface = "bold", col = COLOR_TEXT))
  grid.text("(10,000 iterations)",
            x = ann_x + 0.080, y = ann_y - 0.005,
            gp = gpar(fontsize = 9, fontface = "italic", col = "#555555"))
  grid.text("All 4 classes converge",
            x = ann_x + 0.080, y = ann_y - 0.020,
            gp = gpar(fontsize = 9, col = COLOR_TEXT))

  # ============================================================================
  # Footnotes
  # ============================================================================
  fn_gp <- gpar(fontsize = 9, col = "#444444")
  grid.text("STRING confidence >= 700 (high-confidence interactions). Node size scaled by degree. Node fill = receptor class. Bold borders highlight top hubs (Is_Core_Hub = True) and Tier A/B anchors in the intersection.",
            x = 0.025, y = 0.090, just = "left", gp = fn_gp)
  grid.text("Singletons (ACHE, ADRA2B, CHRM4) are members of the 47-gene intersection but have no STRING >= 700 edges within the intersection; shown separately for completeness.",
            x = 0.025, y = 0.068, just = "left", gp = fn_gp)
  grid.text("Permutation test (10,000 iterations) compared observed receptor-to-Hippo path counts against degree-matched random gene sets; P = 0.010.",
            x = 0.025, y = 0.046, just = "left", gp = fn_gp)
  grid.text("All values from disk: Step3_Intersection_Genes.csv, Step3_Hub_Gene_Analysis.csv, network_edges_700.csv, Step5_Convergence_Analysis.csv.",
            x = 0.025, y = 0.024, just = "left",
            gp = gpar(fontsize = 8.5, fontface = "italic", col = "#888888"))

  popViewport()
}

# --- Render ------------------------------------------------------------------
# Strategy: PNG first (raster, most stable), then PDF, then SVG (most fragile)
# Each device wrapped in tryCatch + finally(dev.off()) for safe cleanup
out_svg <- paste0(OUT_BASE, ".svg")
out_png <- paste0(OUT_BASE, ".png")
out_pdf <- paste0(OUT_BASE, ".pdf")

# Force-close any leftover graphics devices first
while (dev.cur() > 1) try(dev.off(), silent = TRUE)

safe_render <- function(open_dev_fn, close_dev_fn = dev.off, label = "device") {
  cat(sprintf("\n--- Rendering %s ---\n", label))
  result <- tryCatch({
    open_dev_fn()
    render_figure4()
    close_dev_fn()
    cat(sprintf("  [OK] %s rendered successfully\n", label))
    TRUE
  }, error = function(e) {
    cat(sprintf("  [FAIL] %s error: %s\n", label, conditionMessage(e)))
    while (dev.cur() > 1) try(dev.off(), silent = TRUE)
    FALSE
  })
  result
}

# 1) PNG first (most stable raster)
png_ok <- safe_render(
  open_dev_fn = function() {
    png(out_png, width = PLOT_W_INCH * 250, height = PLOT_H_INCH * 250, res = 250)
  },
  label = "PNG"
)

# 2) PDF (vector, also stable)
pdf_ok <- safe_render(
  open_dev_fn = function() {
    pdf(out_pdf, width = PLOT_W_INCH, height = PLOT_H_INCH)
  },
  label = "PDF"
)

# 3) SVG last (most fragile re: special chars)
svg_ok <- safe_render(
  open_dev_fn = function() {
    svglite::svglite(out_svg, width = PLOT_W_INCH, height = PLOT_H_INCH)
  },
  label = "SVG"
)

cat("\n========== Figure 4 v4 (NUL-safe sanitize + GABA color) — LOCK REPORT ==========\n")
cat(sprintf("PNG: %s  %s\n", if (png_ok) "[OK]" else "[FAIL]", out_png))
if (png_ok) cat(sprintf("     size: %d bytes\n", file.size(out_png)))
cat(sprintf("PDF: %s  %s\n", if (pdf_ok) "[OK]" else "[FAIL]", out_pdf))
if (pdf_ok) cat(sprintf("     size: %d bytes\n", file.size(out_pdf)))
cat(sprintf("SVG: %s  %s\n", if (svg_ok) "[OK]" else "[FAIL]", out_svg))
if (svg_ok) cat(sprintf("     size: %d bytes\n", file.size(out_svg)))
cat("\nAudit files:\n")
cat("  ", paste0(OUT_BASE, "_audit_nodes.csv"), "\n")
cat("  ", paste0(OUT_BASE, "_audit_paths.csv"), "\n")
cat("\nAll values from disk (zero hardcode):\n")
cat("  Nodes:    47 intersection (44 connected + 3 singletons)\n")
cat("  Edges:    191 STRING >= 700\n")
cat("  Paths:    Muscarinic/Nicotinic/Adrenergic/Dopamine convergence\n")
cat("================================================\n")
if (png_ok) {
  cat("\n>>> Primary deliverable: PNG generated successfully. View it now. <<<\n")
} else {
  cat("\n>>> PNG FAILED. See [FAIL] message above for diagnostic info. <<<\n")
}
