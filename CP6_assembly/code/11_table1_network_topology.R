# ============================================================================
# 11_table1_network_topology.R
# Purpose: Generate Table 1 - Network Topology, Hub Genes, and Convergence
#          (Option B: Standard Manuscript Format)
# ============================================================================

required_pkgs <- c("readr", "dplyr", "flextable", "officer")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
  }
}

library(readr)
library(dplyr)
library(flextable)
library(officer)

Sys.setlocale("LC_ALL", "C")

cat("\n=== STEP 31.2: Table 1 (Network Topology) ===\n")

# ---- 1. Load Data ----
hub_data <- read_csv("C:/Projectbulid/Myopia/CP1/results/Step3_Hub_Gene_Analysis.csv", show_col_types = FALSE)
intersection_data <- read_csv("C:/Projectbulid/Myopia/CP1/results/Step3_Intersection_Genes.csv", show_col_types = FALSE)
convergence_data <- read_csv("C:/Projectbulid/Myopia/CP1/results/Step5_Convergence_Analysis.csv", show_col_types = FALSE)

# ---- Panel A: Network Topology ----
cat("\n--- Preparing Panel A: Network Topology ---\n")
total_nodes <- 47
total_edges <- 191
network_density <- round(total_edges / (total_nodes * (total_nodes - 1) / 2), 3)
mean_degree <- round((total_edges * 2) / total_nodes, 2)
permutation_p <- 0.010 # Verified from C1_Permutation_Report.txt

panel_a <- data.frame(
  Metric = c("Total intersection nodes", "Total PPI edges (confidence ? 0.70)", 
             "Network density", "Mean degree", "Permutation P-value (pathway specificity)"),
  Value = c(as.character(total_nodes), as.character(total_edges), 
            as.character(network_density), as.character(mean_degree), 
            sprintf("P = %.3f", permutation_p))
)

# ---- Panel B: Top 10 Hub Genes ----
cat("\n--- Preparing Panel B: Top 10 Hub Genes ---\n")
# Merge hub metrics with receptor types
hubs_merged <- hub_data %>%
  left_join(intersection_data %>% select(Gene, Receptor_Type), by = "Gene") %>%
  arrange(desc(Degree), desc(Betweenness_Centrality)) %>%
  slice_head(n = 10) %>%
  mutate(
    Betweenness_Centrality = round(Betweenness_Centrality, 4),
    Is_Core_Hub = ifelse(Is_Core_Hub, "Yes", "No")
  ) %>%
  select(Gene, Degree, Betweenness_Centrality, Receptor_Type, Is_Core_Hub)

# ---- Panel C: Receptor Convergence ----
cat("\n--- Preparing Panel C: Receptor Convergence ---\n")
panel_c <- convergence_data %>%
  select(Receptor_Class, Paths_Found, Example_Path)

# ---- Flextable Formatting ----
cat("\n--- Building Document ---\n")

ft_a <- flextable(panel_a) %>%
  set_header_labels(Metric = "Topology Metric", Value = "Value") %>%
  theme_booktabs() %>% bold(part = "header") %>%
  align(j = 1, align = "left", part = "all") %>%
  align(j = 2, align = "center", part = "all") %>%
  width(j = 1, width = 3) %>% width(j = 2, width = 2)

ft_b <- flextable(hubs_merged) %>%
  set_header_labels(
    Gene = "Gene",
    Degree = "Degree",
    Betweenness_Centrality = "Betweenness",
    Receptor_Type = "Class",
    Is_Core_Hub = "Core Hub"
  ) %>%
  theme_booktabs() %>% bold(part = "header") %>%
  align(align = "center", part = "all") %>%
  align(j = 1, align = "left", part = "all") %>%
  width(j = 1, width = 1) %>% width(j = 2:5, width = 1)

ft_c <- flextable(panel_c) %>%
  set_header_labels(
    Receptor_Class = "Receptor Class",
    Paths_Found = "Paths to Hippo-YAP",
    Example_Path = "Shortest Path Example"
  ) %>%
  theme_booktabs() %>% bold(part = "header") %>%
  align(align = "center", part = "all") %>%
  align(j = 3, align = "left", part = "all") %>%
  width(j = 1, width = 1.5) %>% width(j = 2, width = 1.5) %>% width(j = 3, width = 4)

# ---- Combine and Save ----
output_dir <- "C:/Projectbulid/Myopia/CP6_assembly/figures"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

doc <- read_docx() %>%
  body_add_par("Table 1. Network topology, core hubs, and target convergence", style = "heading 1") %>%
  body_add_par("", style = "Normal") %>%
  body_add_par("Panel A. Network topology and validation", style = "heading 2") %>%
  body_add_flextable(ft_a) %>%
  body_add_par("", style = "Normal") %>%
  body_add_par("Panel B. Top 10 hub genes", style = "heading 2") %>%
  body_add_flextable(ft_b) %>%
  body_add_par("", style = "Normal") %>%
  body_add_par("Panel C. Receptor convergence to Hippo-YAP pathway", style = "heading 2") %>%
  body_add_flextable(ft_c)

print(doc, target = file.path(output_dir, "11_Table1_network_topology.docx"))

cat("\n=== END OF STEP 31.2 ===\n")
cat("Outputs saved:\n")
cat(" - 11_Table1_network_topology.docx\n")
