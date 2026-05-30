import pandas as pd
import numpy as np
import os
import matplotlib.pyplot as plt

print("\n=== 02_exact_permutation.py ===")

# ---- 1. Strategy A: Use unique pathways from existing data ----
input_path = r"C:\Projectbulid\Myopia\CP1\revision\C1_permutation_results.csv"
perm_raw = pd.read_csv(input_path)

print("\n=== STRATEGY A: DEDUPLICATE EXISTING DATA ===")
print(f"Total rows (with replacement): {len(perm_raw)}")

# Deduplicate by pathway_id, keeping first occurrence
perm_unique = perm_raw.drop_duplicates(subset=['pathway_id'], keep='first').copy()
N_unique = len(perm_unique)
print(f"Unique pathways (without replacement): {N_unique}\n")

# Process columns
def process_df(df):
    df['mean_distance'] = df['mean_distance'].replace([np.inf, -np.inf], np.nan)
    df['has_path'] = df['n_paths'] > 0
    df['combined_score'] = np.where(df['has_path'] & df['mean_distance'].notna(),
                                    df['n_paths'] / df['mean_distance'], 0)
    return df

perm_unique = process_df(perm_unique)
perm_raw = process_df(perm_raw)

# ---- 2. Observed values ----
observed_n_paths = 12
observed_mean_distance = 4.500
observed_combined_score = 12 / 4.500  # = 2.667

print("=== OBSERVED HIPPO-YAP VALUES ===")
print(f"n_paths:        {observed_n_paths}")
print(f"mean_distance:  {observed_mean_distance}")
print(f"combined_score: {observed_combined_score:.3f}\n")

# ---- 3. Exact P-values (without replacement) ----
n_paths_exact_count = (perm_unique['n_paths'] >= observed_n_paths).sum()
p_paths_exact = n_paths_exact_count / N_unique

score_exact_count = (perm_unique['combined_score'] >= observed_combined_score).sum()
p_score_exact = score_exact_count / N_unique

dist_exact_count = (perm_unique['mean_distance'].dropna() <= observed_mean_distance).sum()
p_dist_exact = dist_exact_count / N_unique

print("=== EXACT P-VALUES (WITHOUT REPLACEMENT) ===")
print(f"Total unique pathways: {N_unique}")
print(f"P_exact(n_paths >= {observed_n_paths}):       {p_paths_exact:.4f} ({n_paths_exact_count}/{N_unique})")
print(f"P_exact(score >= {observed_combined_score:.3f}):       {p_score_exact:.4f} ({score_exact_count}/{N_unique})")
print(f"P_exact(mean_dist <= {observed_mean_distance:.3f}):   {p_dist_exact:.4f} ({dist_exact_count}/{N_unique})\n")

# ---- 4. Compare with-replacement (flawed) vs without-replacement (correct) ----
N_full = len(perm_raw)

p_paths_flawed = (perm_raw['n_paths'] >= observed_n_paths).sum() / N_full
p_score_flawed = (perm_raw['combined_score'] >= observed_combined_score).sum() / N_full

print("=== METHODOLOGY COMPARISON ===")
print(f"{'Statistic':<25} | {'With_Replacement':<18} | {'Without_Replacement_Exact':<28} | {'Difference'}")
print("-" * 85)
print(f"{'Reachable paths (P)':<25} | {p_paths_flawed:<18.4f} | {p_paths_exact:<28.4f} | {p_paths_exact - p_paths_flawed:.4f}")
print(f"{'Combined score (P)':<25} | {p_score_flawed:<18.4f} | {p_score_exact:<28.4f} | {p_score_exact - p_score_flawed:.4f}\n")

# ---- 5. Investigate duplication ----
print("=== DUPLICATION ANALYSIS ===")
dup_counts = perm_raw.groupby(['pathway_id', 'pathway_name']).size().reset_index(name='n').sort_values('n', ascending=False)
dup_table = dup_counts[dup_counts['n'] > 1]
print(f"Pathways appearing >1 time: {len(dup_table)}")
print("Most duplicated pathways:")
print(dup_table.head(15).to_string(index=False))

print("\nNicotine addiction (likely culprit):")
print(perm_raw[perm_raw['pathway_name'].str.contains("Nicotine", case=False, na=False)].head(5).to_string(index=False))
print(f"(Total appearances: {len(perm_raw[perm_raw['pathway_name'].str.contains('Nicotine', case=False, na=False)])})")

# ---- 6. Top high-convergence pathways (unique) ----
print("\n=== TOP 15 PATHWAYS BY n_paths (UNIQUE) ===")
top_unique = perm_unique.sort_values(by='n_paths', ascending=False).head(15)[['pathway_id', 'pathway_name', 'n_genes', 'n_paths', 'mean_distance', 'combined_score']]
print(top_unique.to_string(index=False))

# ---- 7. Final reporting summary ----
print("\n=== MANUSCRIPT REVISION SUMMARY ===")
print("CURRENT (flawed):")
print(f"  '1,000 pathways with replacement, P={p_paths_flawed:.4f}'\n")
print("RECOMMENDED (correct):")
print(f"  'All {N_unique} unique KEGG pathways (5-50 genes, excluding hsa04390),")
print(f"   exhaustive enumeration without replacement, P_exact={p_paths_exact:.4f}'\n")

# ---- 8. Save outputs ----
output_dir = r"C:\Projectbulid\Myopia\CP6_assembly\data"
fig_dir = r"C:\Projectbulid\Myopia\CP6_assembly\figures"
os.makedirs(output_dir, exist_ok=True)
os.makedirs(fig_dir, exist_ok=True)

perm_unique.to_csv(os.path.join(output_dir, "permutation_unique_pathways.csv"), index=False)

# ---- 9. Generate corrected figure ----
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

# Plot A
ax1.hist(perm_unique['n_paths'], bins=range(0, int(perm_unique['n_paths'].max())+2), color='#4682B4', edgecolor='white', alpha=0.8)
ax1.axvline(x=observed_n_paths, color='#D62728', linestyle='dashed', linewidth=2)
ax1.text(observed_n_paths + 0.5, ax1.get_ylim()[1]*0.7, f"Observed = {observed_n_paths}\nP_exact = {p_paths_exact:.4f}", color='#D62728', fontweight='bold')
ax1.set_title(f"A. Path Count (Exact Test, N = {N_unique} unique pathways)", fontweight='bold')
ax1.set_xlabel("Reachable receptor-to-target pairs")
ax1.set_ylabel("Frequency")

# Plot B
ax2.hist(perm_unique['combined_score'], bins=30, color='#4682B4', edgecolor='white', alpha=0.8)
ax2.axvline(x=observed_combined_score, color='#D62728', linestyle='dashed', linewidth=2)
ax2.text(observed_combined_score + 0.1, ax2.get_ylim()[1]*0.7, f"Observed = {observed_combined_score:.2f}\nP_exact = {p_score_exact:.4f}", color='#D62728', fontweight='bold')
ax2.set_title("B. Convergence Score (Exact Test)", fontweight='bold')
ax2.set_xlabel("Convergence score (n_paths / mean_distance)")
ax2.set_ylabel("Frequency")

plt.tight_layout()
plt.savefig(os.path.join(fig_dir, "FigS1_Permutation_Exact_Python.png"), dpi=300)

print("=== ALL OUTPUTS SAVED ===")
print(f" Saved: {os.path.join(output_dir, 'permutation_unique_pathways.csv')}")
print(f" Saved: {os.path.join(fig_dir, 'FigS1_Permutation_Exact_Python.png')}")
