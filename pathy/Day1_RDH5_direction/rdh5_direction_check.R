# Day 1: RDH5 direction check
# 1. Phase A 5-anchor master numbers v3 loading
library(readr)
library(dplyr)

master_numbers <- read_csv("../../CP6_assembly/data/26_master_numbers_v3.csv")

# 2. Extract UKB vs CREAM betas for the 5 anchors
anchors <- c("TGFB1", "CD55", "CTNNB1", "RDH5", "FBN1")

get_beta <- function(gene, prefix) {
  val <- master_numbers$Value[master_numbers$Field == paste0(gene, "_", prefix)]
  if(length(val) > 0) as.numeric(val) else NA
}

df <- data.frame(
  Gene = anchors,
  UKB_beta = sapply(anchors, function(x) get_beta(x, "beta_UKB")),
  CREAM_R_beta = sapply(anchors, function(x) get_beta(x, "CREAM_R_beta")),
  CREAM_L_beta = sapply(anchors, function(x) get_beta(x, "CREAM_L_beta"))
)

print(df)

# Check correlation
cor_ukb_creamR <- cor(df$UKB_beta, df$CREAM_R_beta)
cat(sprintf("Correlation between UKB beta and CREAM_R beta: %.3f\n", cor_ukb_creamR))

# Determine direction
# If correlation is near -1, it means UKB and CREAM scales are exactly inverted.
# We will verify RDH5's biological direction based on this.

# Assume CREAM scale: higher SER (positive) = hyperopia, lower SER (negative) = myopia.
# If CREAM_beta is negative, it means higher protein level -> lower SER -> MORE myopia.
# So RDH5 (CREAM_R_beta = -0.1454) means higher RDH5 -> more myopia.
# FBN1 (CREAM_R_beta = -0.0669) means higher FBN1 -> more myopia.
# TGFB1 (CREAM_R_beta = +0.252) means higher TGFB1 -> less myopia (hyperopia).
# CD55 (CREAM_R_beta = +0.0418) means higher CD55 -> less myopia (hyperopia).
# CTNNB1 (CREAM_R_beta = +0.0588) means higher CTNNB1 -> less myopia (hyperopia).

cat("\n--- Verdict Analysis ---\n")
for(i in 1:nrow(df)) {
  g <- df$Gene[i]
  u <- df$UKB_beta[i]
  c <- df$CREAM_R_beta[i]
  
  cat(sprintf("%s: UKB=%.4f, CREAM=%.4f\n", g, u, c))
}
