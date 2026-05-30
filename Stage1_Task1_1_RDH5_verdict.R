# ===== Stage 1, Task 1.1: RDH5 verdict final lock =====
# Goal: lock manuscript-ready RDH5 direction paragraph

ROOT <- "C:/Projectbulid/Myopia"
VERDICT <- file.path(ROOT, "pathy/Day1_RDH5_direction/verdict.md")

# Read existing verdict
cat("===== Current verdict.md =====\n")
cat(readLines(VERDICT), sep = "\n")

# Write final manuscript-ready version
final_verdict <- c(
  "### Day 1: RDH5 Direction Check Verdict (Manuscript-Ready Final)",
  "",
  "**1. UKB vs CREAM Outcome Scaling Interpretation**",
  "",
  "Across all five anchor genes, the UK Biobank (UKB) self-reported myopia outcome",
  "and the CREAM spherical equivalent refraction (SER) outcome show strict inverse",
  "directional scaling. The UKB outcome was encoded such that a positive beta",
  "indicates increased myopia risk, while the CREAM SER outcome uses standard",
  "diopter scaling where a negative beta indicates myopic shift. Effect directions",
  "across the two cohorts are therefore consistent under outcome-scale-aware",
  "interpretation for all five anchors:",
  "",
  "- Protective direction (expression up = less myopia):",
  "  TGFB1 (UKB beta = -0.027, CREAM_R beta = +0.252),",
  "  CD55 (UKB = -0.0028, CREAM_R = +0.0418),",
  "  CTNNB1 (UKB = -0.0055, CREAM_R = +0.0588).",
  "",
  "- Risk-increasing direction (expression up = more myopia):",
  "  RDH5 (UKB = +0.0089, CREAM_R = -0.1454),",
  "  FBN1 (UKB = +0.0075, CREAM_R = -0.0669).",
  "",
  "**2. RDH5 Effect Direction and Clinical Discordance (Manuscript Paragraph)**",
  "",
  "Genetically instrumented variation in RDH5 expression yielded directionally",
  "consistent associations across both cohorts (UKB beta = +0.0089, P = 1.2e-6;",
  "CREAM_R beta = -0.145, P = 1.5e-15), supporting RDH5 as a colocalization-",
  "supported causal anchor for human myopia (PP.H4 = 0.991). The directionality",
  "of this association -- whereby genetic variants predicting increased RDH5",
  "expression associate with myopia risk -- appears to contrast with prior",
  "clinical evidence linking loss-of-function RDH5 mutations to fundus",
  "albipunctatus with high myopia (Sergouniotis 2011). Two non-mutually-exclusive",
  "interpretations are biologically plausible. First, complete-loss clinical",
  "phenotypes and quantitative expression-level genetic effects may operate on",
  "non-monotonic dose-response relationships in the visual cycle, where both",
  "excessive and deficient RDH5 activity could disrupt retinoid homeostasis.",
  "Second, the blood-derived cis-eQTL instrument may not faithfully represent",
  "retinal pigment epithelium-specific regulation. Tissue-specific (retinal)",
  "eQTL replication, while not feasible in the present study, is a natural",
  "next step for future work.",
  "",
  "**3. Final Lock Statement (Title/Abstract Use)**",
  "",
  "RDH5 may be referred to as a 'colocalization-supported causal anchor for",
  "human myopia' in Title and Abstract. The term 'protective' or 'risk-increasing'",
  "should be avoided in Title and Abstract; effect direction is reported with",
  "outcome-scale interpretation in Results 3.X and Discussion 4.X."
)

writeLines(final_verdict, VERDICT)
cat("\n===== Final verdict written to:\n", VERDICT, "\n")
cat("\nPreview first 30 lines:\n")
cat(readLines(VERDICT)[1:30], sep = "\n")
