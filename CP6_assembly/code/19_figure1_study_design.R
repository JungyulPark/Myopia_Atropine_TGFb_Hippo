# ============================================================================
# 19_figure1_study_design.R (v4 - tighter spacing, larger text, white fill)
# Purpose: Figure 1 - Study design and analytical workflow
# Adjustments from v3:
#   - Box fill: white
#   - Larger text (header 4.6, question 3.8, content 3.6)
#   - Tighter header-question-content spacing within box
#   - Smaller title margin
# ============================================================================

required_pkgs <- c("ggplot2", "dplyr", "readr")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
  }
}

library(ggplot2)
library(dplyr)
library(readr)

Sys.setlocale("LC_ALL", "C")

cat("\n=== STEP 36 v4: Figure 1 (Tighter, larger text, white) ===\n")

# ----------------------------------------------------------------------------
# Boxes (tighter heights for compact look)
# ----------------------------------------------------------------------------
boxes <- data.frame(
  stage    = c("INPUT", "Stage1", "Stage2", "Stage3", "Stage4", "INTEGRATION"),
  x_center = c(5, 5, 5, 5, 5, 5),
  y_center = c(20.0, 17.0, 14.2, 11.1, 8.0, 5.2),
  width    = c(8.5, 8.5, 8.5, 8.5, 8.5, 8.5),
  height   = c(1.8, 2.4, 2.0, 2.6, 2.2, 1.6),
  stringsAsFactors = FALSE
)
boxes$xmin <- boxes$x_center - boxes$width / 2
boxes$xmax <- boxes$x_center + boxes$width / 2
boxes$ymin <- boxes$y_center - boxes$height / 2
boxes$ymax <- boxes$y_center + boxes$height / 2

# Monotone, white fill
fill_box   <- "#FFFFFF"
border_box <- "#404040"
text_dark  <- "#1A1A1A"
text_body  <- "#2C2C2C"
text_q     <- "#555555"
arrow_col  <- "#404040"

# ----------------------------------------------------------------------------
# Headers (top of each box, ~0.5 below box top)
# ----------------------------------------------------------------------------
headers <- data.frame(
  x = rep(5, 6),
  y = c(20.45, 17.85, 14.85, 12.10, 8.85, 5.65),
  label = c(
    "INPUT  -  Find genes shared by atropine and myopia",
    "Stage 1.  Network Pharmacology",
    "Stage 2.  Literature evidence",
    "Stage 3.  Causal inference (Mendelian Randomization)",
    "Stage 4.  Structural binding (Molecular Docking)",
    "INTEGRATION  -  Mechanism"
  ),
  stringsAsFactors = FALSE
)

# ----------------------------------------------------------------------------
# Italic questions (below header, tight spacing)
# ----------------------------------------------------------------------------
questions <- data.frame(
  x = rep(5, 4),
  y = c(17.40, 14.40, 11.65, 8.40),
  label = c(
    "How do these 47 genes connect?",
    "Is the convergence supported by published data?",
    "Does TGFB1 actually cause myopia?",
    "Can atropine bind these interfaces?"
  ),
  stringsAsFactors = FALSE
)

# ----------------------------------------------------------------------------
# Content (below question, tight spacing)
# ----------------------------------------------------------------------------
content <- data.frame(
  x = rep(5, 6),
  y = c(19.75, 16.55, 13.80, 10.55, 7.55, 4.95),
  label = c(
    "Atropine targets: 128 genes  +  Myopia-related genes: 195 genes\nShared core for analysis: 47 genes",

    "47 genes form a tight protein interaction network (191 connections).\nFour receptor families (muscarinic, nicotinic, adrenergic, dopaminergic)\nall converge on the Hippo-YAP growth-control pathway (P = 0.010).",

    "Across 6 published myopia transcriptomic studies, TGFB1 was the most\nconsistently dysregulated convergent gene.",

    "Genetic variants used as natural randomizers (cis-eQTL instruments).\nHigher TGFB1 expression was protective against myopia (P = 0.003)\nand replicated in the 102,000-eye CREAM consortium (P < 0.001).\nThe causal effect was 94% independent of body height.",

    "Tested atropine + 3 reference compounds against 4 Hippo-YAP\nprotein interfaces. Atropine bound at drug-like affinity, while\nnon-tropane compounds did not (Welch's t P = 0.004).",

    "Atropine -> 4 receptor families -> Hippo-YAP pathway -> TGFB1 mediation\n-> Anti-myopia effect"
  ),
  stringsAsFactors = FALSE
)

# ----------------------------------------------------------------------------
# Arrows (between adjacent boxes)
# ----------------------------------------------------------------------------
arrows <- data.frame(
  x_start = c(5, 5, 5, 5, 5),
  x_end   = c(5, 5, 5, 5, 5),
  y_start = c(19.10, 18.20, 13.20, 12.40, 6.90),
  y_end   = c(18.20, 15.40, 12.40, 9.80, 6.00)
)
# Simpler arrow positions: just connect adjacent boxes precisely
arrows <- data.frame(
  x_start = c(5, 5, 5, 5, 5),
  x_end   = c(5, 5, 5, 5, 5),
  y_start = c(19.10, 15.80, 13.20, 9.80, 6.90),
  y_end   = c(18.20, 15.40, 12.40, 9.10, 6.00)
)

# ----------------------------------------------------------------------------
# Plot
# ----------------------------------------------------------------------------
fig1 <- ggplot() +
  geom_rect(data = boxes,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = fill_box, color = border_box, linewidth = 1.0) +

  geom_text(data = headers,
            aes(x = x, y = y, label = label),
            fontface = "bold", size = 4.6, color = text_dark) +

  geom_text(data = questions,
            aes(x = x, y = y, label = label),
            fontface = "italic", size = 3.8, color = text_q) +

  geom_text(data = content,
            aes(x = x, y = y, label = label),
            fontface = "plain", size = 3.6, color = text_body,
            lineheight = 1.0) +

  geom_segment(data = arrows,
               aes(x = x_start, y = y_start, xend = x_end, yend = y_end),
               arrow = arrow(type = "closed", length = unit(0.22, "cm")),
               linewidth = 0.8, color = arrow_col) +

  coord_fixed(xlim = c(0, 10), ylim = c(4, 21.4), expand = FALSE) +
  labs(
    title = "Figure 1. Integrative computational workflow for elucidating\natropine's anti-myopia mechanism"
  ) +
  theme_void() +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5,
                              color = text_dark, lineheight = 1.2,
                              margin = margin(b = 4)),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(8, 12, 8, 12)
  )

# ----------------------------------------------------------------------------
# Save
# ----------------------------------------------------------------------------
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/figures"
data_dir   <- "C:/Projectbulid/Myopia/CP6_assembly/data"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

ggsave(file.path(output_dir, "19_Figure1_study_design.png"),
       fig1, width = 9, height = 11.5, dpi = 300, bg = "white")
ggsave(file.path(output_dir, "19_Figure1_study_design.pdf"),
       fig1, width = 9, height = 11.5, bg = "white")

write_csv(boxes, file.path(data_dir, "19_Figure1_box_coords.csv"))

cat("\n=== END OF STEP 36 v4 ===\n")
cat("Outputs:\n")
cat(" - 19_Figure1_study_design.png/pdf (v4: tighter, larger text, white fill)\n")
