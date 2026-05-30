import pandas as pd
import numpy as np
import os
import matplotlib.pyplot as plt

print("\n=== 01_verify_permutation.py ===")

# ---- 1. Load raw data ----
input_path = r"C:\Projectbulid\Myopia\CP1\revision\C1_permutation_results.csv"
perm = pd.read_csv(input_path)

print("\n=== RAW PERMUTATION DATA OVERVIEW ===")
print(f"Total rows: {len(perm)}")
print(f"Columns: {', '.join(perm.columns)}\n")

# ---- 2. Observed (Hippo-YAP) values from STEP 8 report ----
observed_n_paths = 12
observed_mean_distance = 4.500
observed_combined_score = 12 / 4.500  # 2.667

print("=== OBSERVED HIPPO-YAP VALUES (from report) ===")
print(f"n_paths:        {observed_n_paths}")
print(f"mean_distance:  {observed_mean_distance}")
print(f"combined_score: {observed_combined_score:.3f}\n")

# ---- 3. Process null distribution ----
# Replace inf with NaN for distance
perm['mean_distance'] = perm['mean_distance'].replace([np.inf, -np.inf], np.nan)
perm['has_path'] = perm['n_paths'] > 0

# Combined score
perm['combined_score'] = np.where(perm['has_path'] & perm['mean_distance'].notna(),
                                  perm['n_paths'] / perm['mean_distance'], 
                                  0)

# ---- 4. Summary statistics of null distribution ----
print("=== NULL DISTRIBUTION SUMMARY (1000 random KEGG pathways) ===")
print(f"\n--- n_paths ---")
print(perm['n_paths'].describe())
print(f"Pathways with 0 paths: {(perm['n_paths'] == 0).sum()}")
print(f"Pathways with paths >0: {(perm['n_paths'] > 0).sum()}")

print(f"\n--- mean_distance (only reachable pathways) ---")
print(perm.loc[perm['has_path'], 'mean_distance'].describe())

print(f"\n--- combined_score ---")
print(perm['combined_score'].describe())

# ---- 5. Recompute empirical P-values ----
def empirical_p(observed, null_dist, direction="greater"):
    if direction == "greater":
        return (null_dist >= observed).sum() / len(null_dist)
    else:
        return (null_dist <= observed).sum() / len(null_dist)

p_paths = empirical_p(observed_n_paths, perm['n_paths'], "greater")
p_score = empirical_p(observed_combined_score, perm['combined_score'], "greater")

# For distance, we only consider those with paths > 0? The original R code used all, but NA is ignored.
valid_dists = perm['mean_distance'].dropna()
p_dist = (valid_dists <= observed_mean_distance).sum() / len(valid_dists)

print("\n=== RECOMPUTED EMPIRICAL P-VALUES ===")
print(f"P(n_paths >= {observed_n_paths}):           {p_paths:.4f}")
print(f"P(score >= {observed_combined_score:.3f}):           {p_score:.4f}")
print(f"P(mean_distance <= {observed_mean_distance:.3f}):   {p_dist:.4f} (out of {len(valid_dists)} valid)")

# ---- 6. Comparison with manuscript reported values ----
print("\n=== MANUSCRIPT vs RAW DATA RECONCILIATION ===")
print(f"{'Statistic':<30} | {'Observed':<10} | {'Manuscript_P':<15} | {'Raw_P':<10}")
print("-" * 75)
print(f"{'Reachable paths (n_paths)':<30} | {observed_n_paths:<10} | {'0.010':<15} | {p_paths:.4f}")
print(f"{'Combined score':<30} | {observed_combined_score:<10.3f} | {'0.010 (★)':<15} | {p_score:.4f}")
print(f"{'Mean distance':<30} | {observed_mean_distance:<10} | {'Not reported':<15} | {p_dist:.4f}")

# ---- 7. Top non-Hippo-YAP pathways ----
print("\n=== TOP 10 NULL PATHWAYS BY n_paths ===")
top10 = perm.sort_values(by='n_paths', ascending=False).head(10)[['pathway_id', 'pathway_name', 'n_genes', 'n_paths', 'mean_distance']]
print(top10.to_string(index=False))

# ---- 8. Save and Plot ----
output_dir = r"C:\Projectbulid\Myopia\CP6_assembly\data"
fig_dir = r"C:\Projectbulid\Myopia\CP6_assembly\figures"
os.makedirs(output_dir, exist_ok=True)
os.makedirs(fig_dir, exist_ok=True)

perm.to_csv(os.path.join(output_dir, "permutation_results_processed.csv"), index=False)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

# Plot A
ax1.hist(perm['n_paths'], bins=range(0, int(perm['n_paths'].max())+2), color='#4682B4', edgecolor='white', alpha=0.8)
ax1.axvline(x=observed_n_paths, color='#D62728', linestyle='dashed', linewidth=2)
ax1.text(observed_n_paths + 0.5, ax1.get_ylim()[1]*0.8, f"Observed = {observed_n_paths}\nP = {p_paths:.3f}", color='#D62728', fontweight='bold')
ax1.set_title("A. Path Count Distribution", fontweight='bold')
ax1.set_xlabel("Reachable receptor-to-target pairs")
ax1.set_ylabel("Frequency (of 1,000 KEGG pathways)")

# Plot B
ax2.hist(perm['combined_score'], bins=30, color='#4682B4', edgecolor='white', alpha=0.8)
ax2.axvline(x=observed_combined_score, color='#D62728', linestyle='dashed', linewidth=2)
ax2.text(observed_combined_score + 0.2, ax2.get_ylim()[1]*0.8, f"Observed = {observed_combined_score:.2f}\nP = {p_score:.3f}", color='#D62728', fontweight='bold')
ax2.set_title("B. Convergence Score Distribution", fontweight='bold')
ax2.set_xlabel("Convergence score (n_paths / mean_distance)")
ax2.set_ylabel("Frequency (of 1,000 KEGG pathways)")

plt.tight_layout()
plt.savefig(os.path.join(fig_dir, "FigS1_Permutation_v4_Python.png"), dpi=300)
print(f"\n✓ Saved Figure to {os.path.join(fig_dir, 'FigS1_Permutation_v4_Python.png')}")
