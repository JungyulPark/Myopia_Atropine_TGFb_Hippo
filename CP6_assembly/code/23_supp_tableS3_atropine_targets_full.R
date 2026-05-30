# ============================================================================
# 23_supp_tableS3_atropine_targets_full.R
# Purpose: Supplementary Table S3 - Atropine 47 intersection genes 
#          by receptor class with CTD interaction details
# Source: 
#   - CP1/results/Step3_Intersection_Genes.csv (47 genes, source labels)
#   - CP1/gene/CTD_D001285_genes.csv (CTD interaction count)
#   - CP1/gene/CTD_D001285_ixns.csv (CTD action types)
# ============================================================================

required_pkgs <- c("readr", "dplyr", "tidyr", "stringr",
                    "flextable", "officer", "knitr")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
  }
}

library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(flextable)
library(officer)
library(knitr)

Sys.setlocale("LC_ALL", "C")

cat("\n=== STEP 37.4 Phase 2: Build Supp Table S3 (Atropine targets) ===\n")

# ----------------------------------------------------------------------------
# Paths
# ----------------------------------------------------------------------------
intersection_path <- "C:/Projectbulid/Myopia/CP1/results/Step3_Intersection_Genes.csv"
genes_path        <- "C:/Projectbulid/Myopia/CP1/gene/CTD_D001285_genes_20260410045913.csv"
ixns_path         <- "C:/Projectbulid/Myopia/CP1/gene/CTD_D001285_ixns_20260410045907.csv"

# ----------------------------------------------------------------------------
# Load
# ----------------------------------------------------------------------------
intersection <- read_csv(intersection_path, show_col_types = FALSE)
genes_raw    <- read_csv(genes_path,        show_col_types = FALSE)
ixns_raw     <- read_csv(ixns_path,         show_col_types = FALSE)

cat("\nLoaded:\n")
cat(" - Intersection: ", nrow(intersection), " rows\n", sep = "")
cat(" - CTD genes   : ", nrow(genes_raw),    " rows\n", sep = "")
cat(" - CTD ixns    : ", nrow(ixns_raw),     " rows\n", sep = "")

# ----------------------------------------------------------------------------
# Standardize column names (CTD csv uses spaces, not underscores)
# ----------------------------------------------------------------------------
genes_raw <- genes_raw %>%
  rename(
    Gene = `Gene Symbol`,
    CTD_Interaction_Count = `Interaction Count`
  ) %>%
  select(Gene, CTD_Interaction_Count)

ixns_raw <- ixns_raw %>%
  rename(
    Gene = `Gene Symbol`,
    Action = `Interaction Actions`
  ) %>%
  select(Gene, Action)

# ----------------------------------------------------------------------------
# Summarize CTD action types per gene (categorize into broad classes)
# ----------------------------------------------------------------------------
ixns_summary <- ixns_raw %>%
  filter(Gene %in% intersection$Gene) %>%
  mutate(
    Has_binding    = str_detect(Action, "binding"),
    Has_activity   = str_detect(Action, "activity"),
    Has_expression = str_detect(Action, "expression"),
    Has_reaction   = str_detect(Action, "reaction"),
    Has_phosphory  = str_detect(Action, "phosphorylation")
  ) %>%
  group_by(Gene) %>%
  summarise(
    N_actions = n(),
    Binding   = ifelse(any(Has_binding),    "Yes", "-"),
    Activity  = ifelse(any(Has_activity),   "Yes", "-"),
    Expr      = ifelse(any(Has_expression), "Yes", "-"),
    Reaction  = ifelse(any(Has_reaction),   "Yes", "-"),
    Phospho   = ifelse(any(Has_phosphory),  "Yes", "-"),
    .groups = "drop"
  )

# ----------------------------------------------------------------------------
# Merge: 47 intersection (left) + CTD count + ixns summary
# ----------------------------------------------------------------------------
merged <- intersection %>%
  left_join(genes_raw,    by = "Gene") %>%
  left_join(ixns_summary, by = "Gene") %>%
  mutate(
    CTD_Interaction_Count = ifelse(is.na(CTD_Interaction_Count),
                                    NA_integer_, CTD_Interaction_Count),
    N_actions = ifelse(is.na(N_actions), 0L, N_actions),
    Binding   = ifelse(is.na(Binding),   "-", Binding),
    Activity  = ifelse(is.na(Activity),  "-", Activity),
    Expr      = ifelse(is.na(Expr),      "-", Expr),
    Reaction  = ifelse(is.na(Reaction),  "-", Reaction),
    Phospho   = ifelse(is.na(Phospho),   "-", Phospho)
  )

# ----------------------------------------------------------------------------
# Sort: receptor class -> CTD interaction count desc
# ----------------------------------------------------------------------------
class_order <- c("Muscarinic", "Nicotinic", "Adrenergic",
                  "Dopaminergic", "GABA", "Other")
merged <- merged %>%
  mutate(Receptor_Type = ifelse(Receptor_Type == "Dopamine", "Dopaminergic", Receptor_Type)) %>%
  mutate(Receptor_Type = factor(Receptor_Type, levels = class_order)) %>%
  arrange(Receptor_Type,
          desc(replace_na(CTD_Interaction_Count, 0L)),
          Gene)

# ----------------------------------------------------------------------------
# Display formatting
# ----------------------------------------------------------------------------
display <- merged %>%
  mutate(
    Source_DB = Atropine_Sources,
    CTD_Count_display = ifelse(is.na(CTD_Interaction_Count), "Not in CTD",
                                sprintf("%d", as.integer(CTD_Interaction_Count))),
    N_actions_display = ifelse(N_actions == 0, "-", as.character(N_actions))
  ) %>%
  select(
    Gene,
    Receptor_class = Receptor_Type,
    Source_DB,
    CTD_count = CTD_Count_display,
    Actions = N_actions_display,
    Binding,
    Activity,
    Expr,
    Reaction
  )

cat("\n--- First 15 rows of S3 ---\n")
print(head(display, 15))

cat("\n--- Receptor class summary ---\n")
class_summary <- display %>%
  count(Receptor_class) %>%
  arrange(match(Receptor_class, class_order))
print(class_summary)

# ----------------------------------------------------------------------------
# Build flextable
# ----------------------------------------------------------------------------
ft <- flextable(display) %>%
  set_header_labels(
    Gene = "Gene",
    Receptor_class = "Receptor class",
    Source_DB = "Source database(s)",
    CTD_count = "CTD interaction count",
    Actions = "N actions",
    Binding = "Binding",
    Activity = "Activity",
    Expr = "Expression",
    Reaction = "Reaction"
  ) %>%
  theme_booktabs() %>%
  bold(part = "header") %>%
  align(align = "center", part = "all") %>%
  align(j = c(1, 2, 3), align = "left") %>%
  fontsize(size = 9, part = "all") %>%
  bg(i = ~ Receptor_class %in% c("Muscarinic", "Nicotinic",
                                   "Adrenergic", "Dopaminergic"),
      bg = "#F0F4F8") %>%
  bold(j = "Gene") %>%
  width(j = 1, width = 0.7) %>%
  width(j = 2, width = 1.0) %>%
  width(j = 3, width = 1.4) %>%
  width(j = 4, width = 0.9) %>%
  width(j = 5, width = 0.5) %>%
  width(j = 6, width = 0.6) %>%
  width(j = 7, width = 0.6) %>%
  width(j = 8, width = 0.7) %>%
  width(j = 9, width = 0.6)

# ----------------------------------------------------------------------------
# Save docx
# ----------------------------------------------------------------------------
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/figures"
data_dir   <- "C:/Projectbulid/Myopia/CP6_assembly/data"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# Build receptor class summary text
class_text <- paste(
  sprintf("%s (%d)", class_summary$Receptor_class, class_summary$n),
  collapse = ", "
)

doc <- read_docx()
doc <- body_add_par(doc,
    "Supplementary Table S3. Atropine targets among the 47 intersection genes, classified by receptor family",
    style = "heading 1")
doc <- body_add_par(doc, "", style = "Normal")
doc <- body_add_flextable(doc, ft)
doc <- body_add_par(doc, "", style = "Normal")
doc <- body_add_par(doc,
    sprintf("Receptor class composition (n = 47): %s. Genes are sorted by receptor class then by CTD interaction count. Highlighted rows indicate the four canonical receptor classes targeted by atropine. Eleven genes (ADRA2A, ADRA2B, ADRA2C, CHRNA3, CHRNA7, CHRNB4, DRD1, DRD2, GABRA1, GABRB2, GABRG2) are absent from CTD and were retrieved through DrugBank or SwissTargetPrediction; their inclusion required a multi-database approach. Action columns are derived from CTD interaction text (binding, activity, expression, reaction).",
            class_text),
    style = "Normal")

print(doc, target = file.path(output_dir, "23_TableS3_atropine_targets.docx"))

# ----------------------------------------------------------------------------
# Save underlying data
# ----------------------------------------------------------------------------
write_csv(display, file.path(data_dir, "23_TableS3_display.csv"))
write_csv(merged,  file.path(data_dir, "23_TableS3_merged_full.csv"))

cat("\n=== END OF STEP 37.4 Phase 2 ===\n")
cat("Outputs:\n")
cat(" - 23_TableS3_atropine_targets.docx\n")
cat(" - 23_TableS3_display.csv\n")
cat(" - 23_TableS3_merged_full.csv\n")
