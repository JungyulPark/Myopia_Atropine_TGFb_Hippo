import os
import requests
import pandas as pd
import networkx as nx
import io
import datetime

print("\n=== 03_recompute_centrality.py ===")
print("Purpose: Reproducibly compute Table 1 metrics from STRING PPI data using Python")

# ---- 1. Load 47 intersection genes ----
intersection_path = r"C:\Projectbulid\Myopia\CP1\results\Step3_Intersection_Genes.csv"
genes_df = pd.read_csv(intersection_path)
genes_list = genes_df['Gene'].tolist()

print("\n=== STEP 1: 47 INTERSECTION GENES LOADED ===")
print(f"Number of genes: {len(genes_list)}")
print(f"First 5 genes: {', '.join(genes_list[:5])}")

# ---- 2. Query STRING API for PPI edges ----
print("\n=== STEP 2: QUERYING STRING API (v12.0) ===")
print("This may take a few seconds...")

string_api_url = "https://string-db.org/api/tsv/network"
params = {
    "identifiers": "\r".join(genes_list),
    "species": 9606,
    "caller_identity": "MLIGHT_centrality_recompute"
}

response = requests.post(string_api_url, data=params)
if response.status_code != 200:
    raise Exception(f"STRING API request failed: {response.status_code}")

string_raw = response.text
string_edges = pd.read_csv(io.StringIO(string_raw), sep='\t')

print("STRING response received")
print(f"Total edges before filtering: {len(string_edges)}")
print(f"Columns: {', '.join(string_edges.columns)}")

output_dir = r"C:\Projectbulid\Myopia\CP6_assembly\data"
os.makedirs(output_dir, exist_ok=True)
string_edges.to_csv(os.path.join(output_dir, "03_string_edges_RAW.tsv"), sep='\t', index=False)

# ---- 3. Apply confidence threshold (>= 0.700) ----
print("\n=== STEP 3: APPLYING STRING CONFIDENCE THRESHOLD (>= 0.700) ===")

score_col = 'score' if 'score' in string_edges.columns else 'combined_score'
print(f"Score column used: {score_col}")

edges_filtered = string_edges[string_edges[score_col] >= 0.700].copy()
print(f"Edges after confidence >= 0.700: {len(edges_filtered)}")

src_col = 'preferredName_A' if 'preferredName_A' in edges_filtered.columns else 'node1'
tgt_col = 'preferredName_B' if 'preferredName_B' in edges_filtered.columns else 'node2'

# Keep only edges between the 47 genes
edges_clean = edges_filtered[(edges_filtered[src_col].isin(genes_list)) & (edges_filtered[tgt_col].isin(genes_list))].copy()

# Remove duplicate undirected edges
edges_clean['pair_key'] = edges_clean.apply(lambda row: "_".join(sorted([row[src_col], row[tgt_col]])), axis=1)
edges_undirected = edges_clean.drop_duplicates(subset=['pair_key']).drop(columns=['pair_key'])

print(f"Edges after undirected dedup: {len(edges_undirected)}")
print("??Manuscript claims: 191 edges")
print(f"??Recomputed:        {len(edges_undirected)} edges")
if len(edges_undirected) == 191:
    print("??EDGE COUNT VERIFIED")
else:
    print("??EDGE COUNT MISMATCH ??investigation needed")

edges_undirected.to_csv(os.path.join(output_dir, "03_string_edges_full.csv"), index=False)

# ---- 4. Build networkx network ----
print("\n=== STEP 4: BUILDING NETWORKX NETWORK ===")

G = nx.Graph()
G.add_nodes_from(genes_list)
edge_tuples = list(zip(edges_undirected[src_col], edges_undirected[tgt_col]))
G.add_edges_from(edge_tuples)

print(f"Total vertices (47 genes): {G.number_of_nodes()}")
print(f"Total edges: {G.number_of_edges()}")

connected_components = list(nx.connected_components(G))
print(f"Number of connected components: {len(connected_components)}")
print(f"Component sizes: {', '.join([str(len(c)) for c in sorted(connected_components, key=len, reverse=True)])}")

largest_cc = max(connected_components, key=len)
G_connected = G.subgraph([n for n in G.nodes() if G.degree(n) > 0]).copy()

print(f"Largest connected component: {G_connected.number_of_nodes()} nodes, {G_connected.number_of_edges()} edges")
print("??Manuscript claims: 44 connected nodes")
print(f"??Recomputed:        {G_connected.number_of_nodes()} connected nodes")

if G_connected.number_of_nodes() == 44:
    print("??CONNECTED NODE COUNT VERIFIED")
else:
    print("??CONNECTED NODE COUNT MISMATCH")

disconnected_genes = set(genes_list) - set(G_connected.nodes())
print(f"Disconnected genes: {', '.join(disconnected_genes)}")

# ---- 5. Compute centrality metrics ----
print("\n=== STEP 5: COMPUTING CENTRALITY METRICS ===")

deg = dict(G_connected.degree())
bet = nx.betweenness_centrality(G_connected, normalized=True, endpoints=False)
clo = nx.closeness_centrality(G_connected)

centrality_df = pd.DataFrame({
    'Gene': list(G_connected.nodes()),
    'Degree': [deg[n] for n in G_connected.nodes()],
    'Degree_Centrality': [deg[n] / (G_connected.number_of_nodes() - 1) for n in G_connected.nodes()],
    'Betweenness_Centrality': [bet[n] for n in G_connected.nodes()],
    'Closeness_Centrality': [clo[n] for n in G_connected.nodes()]
})

# Sort
centrality_df = centrality_df.sort_values(by=['Degree', 'Betweenness_Centrality'], ascending=[False, False]).reset_index(drop=True)
centrality_df['Hub_Rank_New'] = centrality_df.index + 1

# Merge Receptor Type
if 'Receptor_Type' in genes_df.columns:
    centrality_df = centrality_df.merge(genes_df[['Gene', 'Receptor_Type']], on='Gene', how='left')
else:
    centrality_df['Receptor_Type'] = np.nan

print("Top 15 by degree (with BC tie-breaking):")
print(centrality_df.head(15)[['Hub_Rank_New', 'Gene', 'Degree', 'Betweenness_Centrality', 'Closeness_Centrality', 'Receptor_Type']].to_string(index=False))

centrality_df.to_csv(os.path.join(output_dir, "03_table1_ground_truth.csv"), index=False)

# ---- 6. Compare with existing Step3_Hub_Gene_Analysis.csv ----
print("\n=== STEP 6: COMPARING NEW vs OLD CENTRALITY ===")

old_path = r"C:\Projectbulid\Myopia\CP1\results\Step3_Hub_Gene_Analysis.csv"
old_df = pd.read_csv(old_path)

comparison = centrality_df[['Gene', 'Degree', 'Betweenness_Centrality', 'Closeness_Centrality', 'Hub_Rank_New']].rename(columns={
    'Degree': 'Degree_New',
    'Betweenness_Centrality': 'BC_New',
    'Closeness_Centrality': 'CC_New',
    'Hub_Rank_New': 'Rank_New'
})

old_df_sub = old_df[['Gene', 'Degree', 'Betweenness_Centrality', 'Closeness_Centrality']].rename(columns={
    'Degree': 'Degree_Old',
    'Betweenness_Centrality': 'BC_Old',
    'Closeness_Centrality': 'CC_Old'
})

comparison = comparison.merge(old_df_sub, on='Gene', how='inner')
comparison['Degree_Match'] = comparison['Degree_New'] == comparison['Degree_Old']
comparison['BC_Match'] = abs(comparison['BC_New'] - comparison['BC_Old']) < 0.001
comparison['CC_Match'] = abs(comparison['CC_New'] - comparison['CC_Old']) < 0.001

print(f"Comparison summary (44 connected genes):")
print(f"Degree matches: {comparison['Degree_Match'].sum()} / {len(comparison)}")
print(f"BC matches (within 0.001): {comparison['BC_Match'].sum()} / {len(comparison)}")
print(f"CC matches (within 0.001): {comparison['CC_Match'].sum()} / {len(comparison)}")

discordant = comparison[~comparison['Degree_Match'] | ~comparison['BC_Match'] | ~comparison['CC_Match']]
if len(discordant) > 0:
    print("\nDiscordant rows (if any):")
    print(discordant[['Gene', 'Degree_New', 'Degree_Old', 'BC_New', 'BC_Old', 'CC_New', 'CC_Old']].to_string(index=False))
else:
    print("\nAll metrics match ??Cytoscape values were correct")

comparison.to_csv(os.path.join(output_dir, "03_centrality_comparison.csv"), index=False)

# ---- 7. Top 10 hub genes (Table 1 ground truth) ----
print("\n=== STEP 7: TOP 10 HUB GENES (Table 1 GROUND TRUTH) ===")
top10 = centrality_df[centrality_df['Hub_Rank_New'] <= 10]
print(top10[['Hub_Rank_New', 'Gene', 'Degree', 'Betweenness_Centrality', 'Closeness_Centrality', 'Receptor_Type']].to_string(index=False))

egfr_casp3 = centrality_df[centrality_df['Gene'].isin(['EGFR', 'CASP3'])][['Hub_Rank_New', 'Gene', 'Degree', 'Betweenness_Centrality']]
print("\n??EGFR vs CASP3 (degree=17 tie):")
print(egfr_casp3.to_string(index=False))

# ---- 8. Manuscript reconciliation summary ----
print("\n=== STEP 8: MANUSCRIPT RECONCILIATION ===")
egfr_rank = centrality_df.loc[centrality_df['Gene'] == 'EGFR', 'Hub_Rank_New'].values[0]
casp3_rank = centrality_df.loc[centrality_df['Gene'] == 'CASP3', 'Hub_Rank_New'].values[0]

reconcile = pd.DataFrame({
    'Item': ["Total intersection genes", "Connected nodes", "Total edges (191 claim)", "Disconnected genes", "EGFR rank", "CASP3 rank"],
    'Manuscript': ["47", "44", "191", "CHRM4, ACHE, ADRA2B", "9", "8"],
    'Recomputed': [str(len(genes_list)), str(G_connected.number_of_nodes()), str(G_connected.number_of_edges()), ", ".join(disconnected_genes), str(egfr_rank), str(casp3_rank)]
})

print(reconcile.to_string(index=False))

print("\n=== ALL DONE ===")
