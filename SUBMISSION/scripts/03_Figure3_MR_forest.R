#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-
# =====================================================================
# M-LIGHT Phase B - Asset 3: Figure 3 (MR Forest Plot)
# =====================================================================
# Comprehensive forest plot for the 5 Causal Anchors, visualizing:
# (1) Primary UVMR effect size (beta + 95% CI)
# (2) CREAM Right/Left validation effect sizes
# (3) Bayesian Colocalization PP.H4/PP.H1 textual annotations
#
# Source: 26_master_numbers_v3.csv
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

# -- Paths --
ROOT      <- "C:/Projectbulid/Myopia/CP6_assembly"
MASTER    <- file.path(ROOT, "data/26_master_numbers_v3.csv")
OUT_PDF   <- file.path(ROOT, "assets_v2/Figure3_MR_Forest.pdf")
OUT_PNG   <- file.path(ROOT, "assets_v2/Figure3_MR_Forest.png")
dir.create(dirname(OUT_PDF), showWarnings = FALSE, recursive = TRUE)

stopifnot(file.exists(MASTER))
master <- fread(MASTER)

get_val <- function(field) as.numeric(master[Field == field, Value[1]])
get_char <- function(field) as.character(master[Field == field, Value[1]])

# ---------------------------------------------------------------------
# 1. Compile Data for the 5 Anchors
# ---------------------------------------------------------------------
anchors <- c("TGFB1", "CD55", "CTNNB1", "RDH5", "FBN1")

plot_data <- lapply(anchors, function(g) {
  # UVMR
  b  <- get_val(sprintf("%s_beta_UKB", g))
  p  <- switch(g,
               "TGFB1" = get_val("TGFB1_P_UKB"),
               "CD55" = 3.6e-5,
               "CTNNB1" = 4.4e-5,
               "RDH5" = 1.2e-6,
               "FBN1" = 3.3e-4)
  # Calculate SE from beta and p (two-tailed)
  se <- abs(b) / abs(qnorm(p/2))
  
  # CREAM
  cr_b <- get_val(sprintf("%s_CREAM_R_beta", g))
  cl_b <- get_val(sprintf("%s_CREAM_L_beta", g))
  
  # Coloc
  h4 <- get_val(sprintf("%s_coloc_PP.H4", g))
  h1 <- get_val(sprintf("%s_coloc_PP.H1", g))
  h3 <- get_val(sprintf("%s_coloc_PP.H3", g))
  
  coloc_str <- switch(g,
                      "CD55" = sprintf("PP.H4 = %.2f", h4),
                      "RDH5" = sprintf("PP.H4 = %.2f", h4),
                      "TGFB1" = sprintf("PP.H1 = %.2f", h1),
                      "CTNNB1" = sprintf("PP.H3 = %.2f", h3),
                      "FBN1" = sprintf("PP.H1 = %.2f", h1))
  
  tier <- ifelse(g %in% c("CD55", "RDH5"), "Tier A", "Tier B")
  
  data.table(
    Gene = g,
    Beta = b,
    SE = se,
    LCI = b - 1.96*se,
    UCI = b + 1.96*se,
    Pval = p,
    CREAM_R = cr_b,
    CREAM_L = cl_b,
    Coloc = coloc_str,
    Tier = tier
  )
})

df <- rbindlist(plot_data)

# Factor levels to keep the order from top to bottom
df$Gene <- factor(df$Gene, levels = rev(anchors))

# ---------------------------------------------------------------------
# 2. Main Forest Plot (Panel A: UVMR)
# ---------------------------------------------------------------------
p_main <- ggplot(df, aes(x = Beta, y = Gene, color = Tier)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth=0.8) +
  geom_errorbarh(aes(xmin = LCI, xmax = UCI), height = 0.2, linewidth = 1) +
  geom_point(size = 4, shape=18) +
  scale_color_manual(values = c("Tier A" = "#D55E00", "Tier B" = "#0072B2")) +
  theme_minimal(base_size = 14) +
  labs(x = "Causal Effect on Myopia (β ± 95% CI)", y = NULL, title = "A. Mendelian Randomization (UKB)") +
  theme(
    legend.position = "none",
    axis.text.y = element_text(face = "bold", size = 12),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

# ---------------------------------------------------------------------
# 3. Text Data Table Plot (Panel B: Metrix)
# ---------------------------------------------------------------------
# Format data for text table
df_text <- df[, .(
  Gene,
  Pval_str = sprintf("%.1e", Pval),
  Coloc_str = Coloc,
  CREAM_str = sprintf("R: %+.3f\nL: %+.3f", CREAM_R, CREAM_L),
  Y = as.numeric(Gene)
)]

p_text <- ggplot(df_text) +
  geom_text(aes(x = 1, y = Y, label = Pval_str), hjust = 0.5, size = 4) +
  geom_text(aes(x = 2, y = Y, label = Coloc_str), hjust = 0.5, size = 4) +
  geom_text(aes(x = 3, y = Y, label = CREAM_str), hjust = 0.5, size = 3.5, lineheight = 0.8) +
  scale_y_continuous(limits = c(0.5, 5.5), expand = c(0,0)) +
  scale_x_continuous(limits = c(0.5, 3.5)) +
  theme_void() +
  labs(title = "B. Validation Metrics") +
  theme(
    plot.title = element_text(face = "bold", size = 14, margin = margin(b=15)),
    plot.margin = margin(t = 5, r = 10, b = 5, l = 10)
  ) +
  # Add column headers manually
  annotate("text", x = 1, y = 5.8, label = "UKB P-value", fontface = "bold", size = 4) +
  annotate("text", x = 2, y = 5.8, label = "Colocalization", fontface = "bold", size = 4) +
  annotate("text", x = 3, y = 5.8, label = "CREAM Valid", fontface = "bold", size = 4)


# ---------------------------------------------------------------------
# 4. Composite Plot
# ---------------------------------------------------------------------
composite <- p_main + p_text + plot_layout(widths = c(2, 1.5))

ggsave(OUT_PDF, composite, width = 10, height = 4.5, dpi = 300)
ggsave(OUT_PNG, composite, width = 10, height = 4.5, dpi = 300, bg="white")
cat(sprintf("Wrote PDF: %s\n", OUT_PDF))
cat(sprintf("Wrote PNG: %s\n", OUT_PNG))
