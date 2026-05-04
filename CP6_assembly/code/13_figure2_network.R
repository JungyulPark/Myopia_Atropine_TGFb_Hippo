# ============================================================================
# 13_figure2_network.R
# Purpose: Generate Manuscript Figure 2 (Network + Receptor Convergence)
#          Pure R - calls STRING API directly, no Python dependency
# Author: Park Jungyul
# Date: 2026-05-04
# ============================================================================

required_pkgs <- c("readr", "dplyr", "tidyr", "httr", "jsonlite",
                    "igraph", "ggraph", "ggplot2", "patchwork",
                    "RColorBrewer", "scales", "tibble")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
  }
}

library(readr)
library(dplyr)
library(tidyr)
library(httr)
library(jsonlite)
library(igraph)
library(ggraph)
library(ggplot2)
library(patchwork)
library(RColorBrewer)
library(scales)
library(tibble)

Sys.setlocale("LC_ALL", "C")
set.seed(42)

cat("\n=== STEP 32: Figure 2 (Network + Convergence) ===\n")

# ============================================================================
# 1. Load 47 intersection genes + receptor types
# ============================================================================
cat("\n--- 1. Loading intersection genes ---\n")

intersection <- read_csv(
  "C:/Projectbulid/Myopia/CP1/results/Step3_Intersection_Genes.csv",
  show_col_types = FALSE
)

cat(sprintf("  Total intersection genes: %d\n", nrow(intersection)))
cat("\nReceptor type distribution:\n")
print(intersection %>% count(Receptor_Type, sort = TRUE))

# Get gene list
gene_list <- intersection$Gene
cat(sprintf("\n  Gene list: %d genes\n", length(gene_list)))

# ============================================================================
# 2. Call STRING API for PPI edges (confidence >= 0.70)
# ============================================================================
cat("\n--- 2. Calling STRING API ---\n")

# Check if cached
edges_cache <- "C:/Projectbulid/Myopia/CP6_assembly/data/13_string_edges_cache.csv"
dir.create(dirname(edges_cache), showWarnings = FALSE, recursive = TRUE)

if (file.exists(edges_cache)) {
  cat("  Loading cached edges...\n")
  string_edges <- read_csv(edges_cache, show_col_types = FALSE)
} else {
  cat("  Calling STRING API (this may take 30-60 seconds)...\n")
  
  # STRING API - network endpoint
  string_api_url <- "https://string-db.org/api/tsv-no-header/network"
  
  # POST request with gene list
  response <- POST(
    string_api_url,
    body = list(
      identifiers = paste(gene_list, collapse = "%0d"),
      species = "9606",  # Homo sapiens
      required_score = "700",  # confidence >= 0.70 (STRING uses 0-1000 scale)
      caller_identity = "MLIGHT_R_pipeline"
    ),
    encode = "form"
  )
  
  if (status_code(response) != 200) {
    stop("STRING API error: ", status_code(response))
  }
  
  # Parse TSV response
  raw_text <- content(response, "text", encoding = "UTF-8")
  
  # STRING returns: stringId_A, stringId_B, preferredName_A, preferredName_B, 
  #                 ncbiTaxonId, score, nscore, fscore, pscore, ascore, escore, dscore, tscore
  string_edges <- read.table(
    text = raw_text,
    sep = "\t",
    header = FALSE,
    stringsAsFactors = FALSE
  )
  
  colnames(string_edges) <- c("stringId_A", "stringId_B",
                               "from", "to",
                               "ncbiTaxonId", "score",
                               "nscore", "fscore", "pscore",
                               "ascore", "escore", "dscore", "tscore")
  
  # Filter to only genes in our list (STRING may return aliases)
  string_edges <- string_edges %>%
    filter(from %in% gene_list & to %in% gene_list)
  
  # Remove duplicates (A-B and B-A)
  string_edges <- string_edges %>%
    rowwise() %>%
    mutate(
      pair = paste(sort(c(from, to)), collapse = "_")
    ) %>%
    ungroup() %>%
    distinct(pair, .keep_all = TRUE) %>%
    select(-pair)
  
  # Save cache
  write_csv(string_edges, edges_cache)
  cat(sprintf("  Saved cache: %d unique edges\n", nrow(string_edges)))
}

cat(sprintf("  Total edges (STRING confidence >= 0.70): %d\n", nrow(string_edges)))

# ============================================================================
# 3. Build igraph network
# ============================================================================
cat("\n--- 3. Building network ---\n")

# Edge list
edge_df <- string_edges %>%
  select(from, to, weight = score) %>%
  mutate(weight = weight / 1000)  # 0-1 scale

# Node attributes
node_df <- intersection %>%
  select(name = Gene, Receptor_Type) %>%
  mutate(
    Receptor_Type = ifelse(is.na(Receptor_Type) | Receptor_Type == "", 
                            "Other", Receptor_Type)
  )

# Hub gene info (from Step3_Hub_Gene_Analysis.csv)
hub_data <- read_csv(
  "C:/Projectbulid/Myopia/CP1/results/Step3_Hub_Gene_Analysis.csv",
  show_col_types = FALSE
)

# Merge hub info with node_df
node_df <- node_df %>%
  left_join(hub_data %>% select(name = Gene, Degree, Betweenness_Centrality, 
                                 Is_Core_Hub),
            by = "name") %>%
  mutate(
    Degree = ifelse(is.na(Degree), 0, Degree),
    Is_Core_Hub = ifelse(is.na(Is_Core_Hub), FALSE, Is_Core_Hub),
    # Highlight key genes (mediators in manuscript)
    Highlight = case_when(
      name %in% c("TGFB1", "LATS2") ~ "Mediator",
      Is_Core_Hub == TRUE ~ "Core hub",
      TRUE ~ "Other"
    )
  )

# Build igraph
g <- graph_from_data_frame(d = edge_df, vertices = node_df, directed = FALSE)

cat(sprintf("  Nodes: %d, Edges: %d\n", vcount(g), ecount(g)))
cat(sprintf("  Network density: %.3f\n", edge_density(g)))
cat(sprintf("  Mean degree: %.2f\n", mean(degree(g))))

# ============================================================================
# 4. Panel A: Network plot (ggraph)
# ============================================================================
cat("\n--- 4. Panel A: Network plot ---\n")

# Receptor color palette (manuscript-friendly)
receptor_colors <- c(
  "Muscarinic" = "#1f77b4",
  "Nicotinic" = "#ff7f0e",
  "Adrenergic" = "#2ca02c",
  "Dopamine" = "#d62728",
  "GABA" = "#9467bd",
  "Other" = "#888888"
)

# Set deterministic layout
set.seed(42)
layout_coords <- create_layout(g, layout = "fr", niter = 1000)

# Identify nodes to label (top hubs + mediators)
labels_to_show <- c("TP53", "AKT1", "IL6", "CTNNB1", "TNF", "JUN", "IL1B",
                    "EGFR", "CASP3", "FOS",
                    "TGFB1", "LATS2",
                    "CHRM1", "CHRM3", "ADRA2A", "DRD1", "CHRNA3")
layout_coords$show_label <- layout_coords$name %in% labels_to_show

p_network <- ggraph(layout_coords) +
  geom_edge_link(aes(alpha = weight), color = "gray50", linewidth = 0.3) +
  scale_edge_alpha(range = c(0.1, 0.6), guide = "none") +
  
  # Nodes
  geom_node_point(aes(fill = Receptor_Type, size = Degree, 
                       shape = Highlight),
                  color = "black", stroke = 0.4) +
  scale_fill_manual(values = receptor_colors, name = "Receptor class") +
  scale_size(range = c(3, 12), name = "Degree") +
  scale_shape_manual(
    values = c("Mediator" = 23, "Core hub" = 21, "Other" = 21),
    name = "Node type"
  ) +
  
  # Labels (only for top hubs + mediators)
  geom_node_text(aes(label = ifelse(show_label, name, "")),
                  size = 3, color = "black",
                  fontface = ifelse(layout_coords$Highlight == "Mediator", 
                                     "bold.italic", 
                                     ifelse(layout_coords$Highlight == "Core hub",
                                            "bold", "plain")),
                  repel = TRUE,
                  max.overlaps = Inf,
                  segment.color = "gray60",
                  segment.size = 0.2,
                  bg.color = "white",
                  bg.r = 0.1) +
  
  labs(
    title = "A. PPI network of atropine targets and myopia genes",
    subtitle = sprintf("47 intersection genes, %d edges (STRING confidence >= 0.70)",
                       ecount(g))
  ) +
  theme_void() +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 10, color = "gray40"),
    legend.position = "right",
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8)
  ) +
  guides(
    fill = guide_legend(override.aes = list(size = 5, shape = 21), order = 1),
    size = guide_legend(order = 2),
    shape = guide_legend(override.aes = list(size = 5), order = 3)
  )

# ============================================================================
# 5. Panel B: Receptor convergence
# ============================================================================
cat("\n--- 5. Panel B: Receptor convergence ---\n")

convergence <- read_csv(
  "C:/Projectbulid/Myopia/CP1/results/Step5_Convergence_Analysis.csv",
  show_col_types = FALSE
)

# Order receptors
convergence <- convergence %>%
  mutate(
    Receptor_Class = factor(Receptor_Class, 
                             levels = c("Muscarinic", "Nicotinic", 
                                        "Adrenergic", "Dopamine"))
  ) %>%
  arrange(Receptor_Class) %>%
  mutate(
    # Extract dist from example path
    Dist = ifelse(grepl("dist=4", Example_Path), 4, 3)
  )

p_convergence <- ggplot(convergence, 
                          aes(x = Receptor_Class, y = Paths_Found,
                              fill = Receptor_Class)) +
  geom_col(color = "black", linewidth = 0.4, width = 0.7) +
  geom_text(aes(label = paste0(Paths_Found, "\n(", Receptors_in_Network, " R)")),
            vjust = -0.3, size = 3.3, fontface = "bold") +
  geom_text(aes(y = -2, label = paste0("dist=", Dist)),
            size = 3, color = "gray30", fontface = "italic") +
  scale_fill_manual(
    values = c("Muscarinic" = "#1f77b4",
               "Nicotinic" = "#ff7f0e",
               "Adrenergic" = "#2ca02c",
               "Dopamine" = "#d62728"),
    guide = "none"
  ) +
  scale_y_continuous(limits = c(-4, 50), breaks = seq(0, 40, 10),
                      expand = expansion(mult = c(0, 0.1))) +
  labs(
    title = "B. Receptor-pathway convergence to Hippo-YAP",
    subtitle = "All four atropine receptor classes converge within four steps; (R) = number of receptors in network",
    x = "Receptor class",
    y = "Number of paths to Hippo-YAP nodes"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 9, color = "gray40"),
    axis.text.x = element_text(size = 11, face = "bold")
  )

# ============================================================================
# 6. Combine and save
# ============================================================================
cat("\n--- 6. Combining and saving ---\n")

combined <- p_network / p_convergence +
  plot_layout(heights = c(1.5, 1)) +
  plot_annotation(
    title = "Figure 2. Network pharmacology and receptor convergence",
    theme = theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0,
                                 margin = margin(b = 10))
    )
  )

fig_dir <- "C:/Projectbulid/Myopia/CP6_assembly/figures"
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

ggsave(file.path(fig_dir, "13_Figure2_network_combined.png"),
       combined, width = 12, height = 14, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "13_Figure2_network_combined.pdf"),
       combined, width = 12, height = 14)

ggsave(file.path(fig_dir, "13_Figure2A_network.png"),
       p_network, width = 11, height = 8, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "13_Figure2B_convergence.png"),
       p_convergence, width = 9, height = 5, dpi = 300, bg = "white")

# Save edges as csv (for reproducibility)
write_csv(string_edges, 
          "C:/Projectbulid/Myopia/CP6_assembly/data/13_PPI_edges.csv")

cat("\n=== END OF STEP 32 ===\n")
cat("Outputs saved:\n")
cat(" - 13_Figure2_network_combined.png/pdf\n")
cat(" - 13_Figure2A_network.png\n")
cat(" - 13_Figure2B_convergence.png\n")
cat(" - 13_PPI_edges.csv (191 edges, reproducibility)\n")
