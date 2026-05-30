# ===== Stage 2, Task 2.1: Master Numbers v4 =====
# Goal: integrate all Stage 1 lock results into master_numbers_v4.csv

library(data.table)

ROOT <- "C:/Projectbulid/Myopia"
DATA <- file.path(ROOT, "CP6_assembly/data")
PATHY_QC <- file.path(ROOT, "pathy/Stage1_QC")
OUT_DIR <- file.path(ROOT, "pathy/Stage2_Assets")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

cat("===== Step 1: Load existing master numbers v3 =====\n")
m3 <- fread(file.path(DATA, "26_master_numbers_v3.csv"))
cat(sprintf("v3 rows: %d  cols: %d\n", nrow(m3), ncol(m3)))

cat("\n===== Step 2: Build Stage 1 additions =====\n")

# Stage 1.2: Full denominator
stage12 <- data.table(
  Section = "Stage 1.2 Full denominator",
  Field = c(
    "expanded_MR_total_candidates",
    "expanded_MR_Bonferroni_pass_Tier1",
    "TGFB1_added_from_Phase_A",
    "final_suppl_table_rows",
    "Tier_A_count", "Tier_B_count", "Null_count"
  ),
  Value = c(
    "112", "4", "1", "113",
    "2 (RDH5, CD55)", "3 (TGFB1, CTNNB1, FBN1)", "108"
  ),
  Source = "Stage1_Task1.2"
)

# Stage 1.3: PheWAS (5 anchors)
stage13 <- data.table(
  Section = "Stage 1.3 PheWAS",
  Field = c(
    "RDH5_direct_hits", "RDH5_region_eye_traits", "RDH5_region_noneye_traits", "RDH5_pleiotropy_flag",
    "CD55_direct_hits", "CD55_region_eye_traits", "CD55_region_noneye_traits", "CD55_pleiotropy_flag",
    "CTNNB1_direct_hits", "CTNNB1_region_eye_traits", "CTNNB1_region_noneye_traits", "CTNNB1_pleiotropy_flag",
    "FBN1_direct_hits", "FBN1_region_eye_traits", "FBN1_region_noneye_traits", "FBN1_pleiotropy_flag",
    "TGFB1_direct_hits", "TGFB1_region_eye_traits", "TGFB1_region_noneye_traits", "TGFB1_pleiotropy_flag",
    "GWAS_Catalog_total_associations"
  ),
  Value = c(
    "1 (Myopia P=8E-27)", "26", "4", "LOW",
    "0", "5", "18 (complement-specific)", "YES (complement)",
    "1 (Math ability)", "5", "17 (developmental)", "YES (broad)",
    "0", "7", "78 (height/connective)", "YES (Marfan-like)",
    "1 (Colorectal P=1E-6)", "2", "102 (TGFB1 protein, BMD, height)", "YES (broad)",
    "1099366"
  ),
  Source = "Stage1_Task1.3"
)

# Stage 1.4: Coloc sensitivity
stage14 <- data.table(
  Section = "Stage 1.4 Coloc sensitivity",
  Field = c(
    "RDH5_PP.H4_default", "RDH5_PP.H4_conservative", "RDH5_PP.H4_liberal", "RDH5_robust",
    "CD55_PP.H4_default", "CD55_PP.H4_conservative", "CD55_PP.H4_liberal", "CD55_prior_dependent",
    "CTNNB1_PP.H3_default", "CTNNB1_PP.H3_conservative",
    "FBN1_PP.H1_default", "FBN1_PP.H1_conservative",
    "TGFB1_PP.H1_default", "TGFB1_PP.H1_conservative"
  ),
  Value = c(
    "0.991", "0.916", "0.999", "TRUE",
    "0.801", "0.287", "0.976", "TRUE",
    "0.767", "0.793",
    "0.702", "0.824",
    "0.944", "0.960"
  ),
  Source = "Stage1_Task1.4"
)

# Stage 1.5: CD55 biology references
stage15 <- data.table(
  Section = "Stage 1.5 CD55 biology",
  Field = c(
    "CD55_pubmed_total_papers",
    "CD55_direct_mechanism_paper_PMID",
    "CD55_KO_model_paper_PMID",
    "CD55_complement_myopia_review_PMID",
    "complement_microglia_retina_PMID",
    "TGFB_complement_myopia_PMID",
    "IOVS_2024_drug_target_paper_PMID",
    "IOVS_2024_overlap_anchors"
  ),
  Value = c(
    "73",
    "38795684 (Mol Immunol 2024)",
    "26149093 (Exp Eye Res 2015)",
    "41002181 (Sci Prog 2025)",
    "40774393 (Surv Ophthalmol 2026)",
    "39971325 (Br J Ophthalmol 2025)",
    "39110588 (IOVS 2024 Wang Y)",
    "CD55 only (RDH5/TGFB1/CTNNB1/FBN1 unique to us)"
  ),
  Source = "Stage1_Task1.5"
)

# Stage 1.6: Title + Novelty
stage16 <- data.table(
  Section = "Stage 1.6 Title and Novelty",
  Field = c(
    "Title_locked",
    "Novelty_positioning",
    "Atropine_direct_target_status",
    "Target_journal_primary",
    "Target_journal_backup"
  ),
  Value = c(
    "An atropine-motivated Mendelian randomization framework prioritizes RDH5 and CD55 as genetic anchors for human myopia",
    "RDH5-first, CD55-convergent, atropine-constrained",
    "Unresolved by transcriptomic MR (honest disclosure)",
    "IOVS",
    "EER"
  ),
  Source = "Stage1_Task1.6"
)

# Revision card additions
revision_card <- data.table(
  Section = "Revision card (NOT in main)",
  Field = c(
    "Retinal_eQTL_status",
    "decode_pQTL_status",
    "Tedja2018_Hysi2020_replication"
  ),
  Value = c(
    "EyeGEx feasibility check only; full MR deferred",
    "Plasma pQTL not retina-relevant; deferred",
    "Available via GWAS Catalog; deferred"
  ),
  Source = "Strategic decision"
)

# Combine
m4_additions <- rbindlist(list(
  stage12, stage13, stage14, stage15, stage16, revision_card
), use.names = TRUE)

cat(sprintf("Stage 1 additions: %d rows\n", nrow(m4_additions)))

# Append to v3
m4 <- rbindlist(list(m3, m4_additions), use.names = TRUE, fill = TRUE)
cat(sprintf("v4 total rows: %d\n", nrow(m4)))

# Save
out_path <- file.path(OUT_DIR, "26_master_numbers_v4.csv")
fwrite(m4, out_path)
cat(sprintf("Wrote: %s\n", out_path))

cat("\n===== Verification: Stage 1 additions =====\n")
print(m4_additions[, .(Section, Field, Value)])

cat("\n===== Done =====\n")
