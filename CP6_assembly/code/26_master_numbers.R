# ============================================================================
# 26_master_numbers.R
# Purpose: Master numbers - single source of truth for manuscript reconstruction
# Compiles all verified key numbers from Stages 1-4 into one csv
# ============================================================================

required_pkgs <- c("readr", "dplyr")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
  }
}

library(readr)
library(dplyr)

Sys.setlocale("LC_ALL", "C")

cat("\n=== STEP 38: Master numbers.csv ===\n")

# ----------------------------------------------------------------------------
# All verified numbers (compiled from raw csvs and STEP 31.5/31.7)
# ----------------------------------------------------------------------------
master <- tibble::tribble(
  ~Section,        ~Stage, ~Item,                              ~Value,                               ~Source_file,                              ~Notes,

  # --- INPUT ---
  "Input",         "0",    "Atropine targets (CTD + DrugBank + SwissTarget)",  "128 unique genes",                 "CP1/results/Step1_Atropine_Targets.csv",  "Multi-DB integration",
  "Input",         "0",    "Myopia-related genes",             "195 genes",                          "CP1/results/Step2_Myopia_Genes.csv",      "Curated + M-LIGHT extension",
  "Input",         "0",    "Atropine-myopia intersection",     "47 genes",                           "CP1/results/Step3_Intersection_Genes.csv","Core analytical set",

  # --- Stage 1: Network Pharmacology ---
  "Stage 1",       "CP1",  "Network nodes",                    "47 genes",                           "Step3_Intersection_Genes.csv",            "All intersection genes",
  "Stage 1",       "CP1",  "Network edges (STRING >=0.7)",     "191 edges",                          "13_PPI_edges.csv",                        "High-confidence PPI",
  "Stage 1",       "CP1",  "Connected nodes",                  "44 / 47",                            "Step3_Hub_Gene_Analysis.csv",             "3 singletons excluded",
  "Stage 1",       "CP1",  "Singletons",                       "ACHE, ADRA2B, CHRM4",                "S1 Table",                                "Degree = 0",
  "Stage 1",       "CP1",  "Network density",                  "0.177",                              "C1_Permutation_Report.txt",               "44-node subgraph",
  "Stage 1",       "CP1",  "Mean degree",                      "8.13",                               "C1_Permutation_Report.txt",               "44-node subgraph",
  "Stage 1",       "CP1",  "Top hub gene",                     "TP53 (degree=21, BC=0.0582)",        "Step3_Hub_Gene_Analysis.csv",             "Bonferroni betweenness rank #1",
  "Stage 1",       "CP1",  "TGFB1 network position",           "degree=12, non-hub",                 "Step3_Hub_Gene_Analysis.csv",             "Is_Core_Hub = FALSE",
  "Stage 1",       "CP1",  "Receptor convergence: muscarinic", "5 nodes, 40 paths",                  "Step5_Convergence_Analysis.csv",          "All within <=4 steps to Hippo",
  "Stage 1",       "CP1",  "Receptor convergence: nicotinic",  "5 nodes, 32 paths",                  "Step5_Convergence_Analysis.csv",          "All within <=4 steps",
  "Stage 1",       "CP1",  "Receptor convergence: adrenergic", "3 nodes, 24 paths (max dist=4)",     "Step5_Convergence_Analysis.csv",          "ADRA2A path is dist=4",
  "Stage 1",       "CP1",  "Receptor convergence: dopaminergic","2 nodes, 16 paths",                 "Step5_Convergence_Analysis.csv",          "DRD1->FOS->TP53->LATS1",
  "Stage 1",       "CP1",  "Permutation P-value (paths)",      "P = 0.010",                          "C1_Permutation_Report.txt",               "10000 permutations",
  "Stage 1",       "CP1",  "Permutation P-value (combined)",   "P = 0.048",                          "C1_Permutation_Report.txt",               "Score-based combined",

  # --- Stage 1 (KEGG) ---
  "Stage 1 KEGG",  "CP1",  "Top KEGG pathway",                 "AGE-RAGE (FDR=1.44e-20, 15 genes)",  "Step4_KEGG_Pathways.csv",                 "Includes TGFB1",
  "Stage 1 KEGG",  "CP1",  "Cholinergic synapse rank",         "#5 (FDR=1.19e-18, 14 genes)",        "Step4_KEGG_Pathways.csv",                 "Atropine primary class",
  "Stage 1 KEGG",  "CP1",  "Neuroactive ligand-receptor rank", "#9 (FDR=5.94e-17, 17 genes)",        "Step4_KEGG_Pathways.csv",                 "All 4 receptor classes",
  "Stage 1 KEGG",  "CP1",  "Hippo pathway rank",               "#157 (FDR=0.013)",                   "Step4_KEGG_Pathways.csv",                 "Not in main top 20",

  # --- Stage 2: Evidence Mapping ---
  "Stage 2",       "CP2",  "DEG cross-validation studies",     "6 published",                        "CP2_Evidence_Mapping.md",                 "Liu, Huang, Wnt5a, Yao, Wu, Sclera",
  "Stage 2",       "CP2",  "Most consistently dysregulated",   "TGFB1",                              "CP2_Evidence_Mapping.md",                 "Triple convergence",
  "Stage 2",       "CP2",  "Other convergent genes",           "LATS2, YAP1, HIF1A, COL1A1",         "CP2_Evidence_Mapping.md",                 "Double or near-triple",

  # --- Stage 3: MR ---
  "Stage 3 UVMR",  "CP3",  "TGFB1 instrument",                 "rs1963413 (1 SNP)",                  "MR_CDE_consolidated.csv",                 "p < 5e-8 cis-eQTL",
  "Stage 3 UVMR",  "CP3",  "TGFB1 F-statistic",                "27.2",                               "enhanced_table1_iv_details.csv",          "Single instrument",
  "Stage 3 UVMR",  "CP3",  "TGFB1 UVMR (Wald ratio)",          "beta = -0.0271, P = 0.003",          "MR_CDE_consolidated.csv",                 "Significant",
  "Stage 3 UVMR",  "CP3",  "True LATS2 instrument",            "rs80327562 + rs9552332 (2 SNPs)",    "16_true_LATS2_inst.csv",                  "ENSG00000150457",
  "Stage 3 UVMR",  "CP3",  "True LATS2 F-statistic",           "338.1",                              "enhanced_table1_iv_details.csv",          "Mean of 2 SNPs",
  "Stage 3 UVMR",  "CP3",  "True LATS2 IVW",                   "beta = -0.00117, P = 0.528",         "STEP 31.7 reanalysis",                    "NULL",
  "Stage 3 UVMR",  "CP3",  "Legacy LATS2 (DLAT) issue",        "ENSG00000150768 -> DLAT",            "MR_B_results.csv",                        "Gene-symbol mapping error",
  "Stage 3 UVMR",  "CP3",  "HIF1A IVW",                        "beta = -0.0039, P = 0.154",          "MR_CDE_consolidated.csv",                 "Null",
  "Stage 3 UVMR",  "CP3",  "COMT IVW",                         "beta = -0.0017, P = 0.191",          "MR_A_COMT_strict.csv",                    "Null (NOT dopamine refuted)",
  "Stage 3 UVMR",  "CP3",  "CHRM3 Wald",                       "beta = -0.0088, P = 0.403",          "MR_CDE_consolidated.csv",                 "Null",
  "Stage 3 UVMR",  "CP3",  "ADRA2A IVW",                       "beta = +0.001, P = 0.796",           "MR_CDE_consolidated.csv",                 "Null",
  "Stage 3 UVMR",  "CP3",  "LOX Wald",                         "beta = +0.002, P = 0.743",           "MR_CDE_consolidated.csv",                 "Null",
  "Stage 3 UVMR",  "CP3",  "VEGFA IVW",                        "beta = +0.0005, P = 0.805",          "MR_CDE_consolidated.csv",                 "Null",
  "Stage 3 UVMR",  "CP3",  "Insufficient instruments",         "LATS1, YAP1, TEAD1, WWTR1",          "MR_B_results.csv",                        "Tissue-specific eQTL limitation",

  "Stage 3 MVMR",  "CP3",  "MVMR Total effect",                "beta = -0.0271 (-0.0477, -0.0064), P = 0.010",   "12_MVMR_delta_method_results.csv", "Delta method",
  "Stage 3 MVMR",  "CP3",  "MVMR Direct (height-adj)",         "beta = -0.0254 (-0.0458, -0.0050), P = 0.015",   "12_MVMR_delta_method_results.csv", "Delta method",
  "Stage 3 MVMR",  "CP3",  "MVMR Indirect (via height)",       "beta = -0.0017 (-0.0027, -0.0007), P = 0.001",   "12_MVMR_delta_method_results.csv", "Sobel Z=-3.30",
  "Stage 3 MVMR",  "CP3",  "Direct effect proportion",         "93.8% (95% CI 88.8%, 98.8%)",        "12_MVMR_delta_method_results.csv",        "Primary mechanism",
  "Stage 3 MVMR",  "CP3",  "Indirect effect proportion",       "6.2% (95% CI 1.2%, 11.2%)",          "12_MVMR_delta_method_results.csv",        "Height-mediation",

  "Stage 3 Sens",  "CP3",  "Steiger directionality",           "Confirmed",                          "Steiger_directionality.csv",              "Correct direction",
  "Stage 3 Sens",  "CP3",  "Reverse MR (myopia -> TGFB1)",     "IVW P = 0.901",                      "Reverse_MR.csv",                          "Null (no reverse causation)",
  "Stage 3 Sens",  "CP3",  "Coloc PP.H1",                      "94.95%",                             "coloc_results_local_vcf.csv",             "Distinct causal variants",
  "Stage 3 Sens",  "CP3",  "Coloc PP.H4",                      "1.79%",                              "coloc_results_local_vcf.csv",             "Provisional shared variant",
  "Stage 3 Sens",  "CP3",  "CREAM Replication: Right eye",     "P = 0.0004",                         "CREAM_replication.csv",                   "Independent",
  "Stage 3 Sens",  "CP3",  "CREAM Replication: Left eye",      "P = 0.0002",                         "CREAM_replication.csv",                   "Independent",

  # --- Stage 4: Docking ---
  "Stage 4",       "CP4",  "Tropane PPI mean affinity",        "-7.4 kcal/mol (n=6)",                "06f_docking_4x4_master.csv",              "Atropine + Scopolamine",
  "Stage 4",       "CP4",  "Non-tropane PPI mean affinity",    "-6.0 kcal/mol (n=6)",                "06f_docking_4x4_master.csv",              "Tropicamide + Caffeine",
  "Stage 4",       "CP4",  "Welch's t-test",                   "t = -4.71, df = 5.74, P = 0.004",    "07_docking_4x4_statistics.R",             "Tropane vs non-tropane",
  "Stage 4",       "CP4",  "Cohen's d",                        "-2.72 (large)",                      "07_docking_4x4_statistics.R",             "Effect size",
  "Stage 4",       "CP4",  "Atropine + 5CXV (FitDock)",        "-9.0 kcal/mol",                      "06f_docking_4x4_master.csv",              "CHRM1 orthosteric",
  "Stage 4",       "CP4",  "Atropine + 3KFD (PPI)",            "-7.5 kcal/mol",                      "06f_docking_4x4_master.csv",              "TGFb-Hippo PPI",
  "Stage 4",       "CP4",  "Drug-like pass at PPI",            "Atropine 3/3, Tropicamide 0/3",      "06f_docking_4x4_master.csv",              "Tropane scaffold dependency"
)

cat("\nMaster numbers compiled:", nrow(master), "rows\n")

# ----------------------------------------------------------------------------
# Save
# ----------------------------------------------------------------------------
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/data"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

write_csv(master, file.path(output_dir, "26_master_numbers.csv"))

cat("\n=== END OF STEP 38 ===\n")
cat("Output:\n")
cat(" - 26_master_numbers.csv (", nrow(master), " rows)\n", sep = "")
cat("\nUse this csv as single source of truth during manuscript reconstruction (Phase 4).\n")
