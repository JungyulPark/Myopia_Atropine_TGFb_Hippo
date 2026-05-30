#!/usr/bin/env python3
# -*- coding: ascii -*-
"""
M-LIGHT Phase A3-1: Degree-matched permutation test
===================================================
Purpose
-------
Test whether the observed receptor-to-Hippo convergence (unmatched
permutation P = 0.010 in the original analysis) survives a stricter null
in which random gene sets are matched, node-by-node, on the degree
distribution of the original 14-receptor source set. This addresses the
predictable reviewer attack: "the convergence reflects high mean degree
of the receptor source set, not genuine pathway proximity to Hippo".

Method
------
For each of N_ITERATIONS iterations:
  1. For each of the 14 receptor nodes (with their original G_ext degree
     d_1, ..., d_14), sample one node uniformly from a candidate pool of
     non-receptor, non-Hippo nodes whose degree falls within a +-bin of
     the target degree (proportional binning, see DEGREE_BIN_*).
  2. Sampling is without replacement across the 14 receptors.
  3. Compute K (reachable receptor-to-Hippo pairs) and K* (sum of 1/d
     over reachable pairs) from the sampled gene set to the 8 a priori
     Hippo-YAP target genes.
  4. Record null K and K*.

Empirical one-sided P = (#iterations with null >= observed + 1) / (N + 1)

Phase A1 verified ground truth (do NOT change without re-verification)
----------------------------------------------------------------------
- Hippo-YAP a priori target set: 8 genes
    LATS1, LATS2, YAP1, WWTR1, TEAD1, TEAD2, TEAD3, TEAD4
- Receptor source set: 14 genes (from raw cp1_network_pharmacology.py)
    Muscarinic   (5): CHRM1, CHRM2, CHRM3, CHRM4, CHRM5
    Nicotinic    (4): CHRNA3, CHRNA4, CHRNA7, CHRNB2
    Adrenergic   (3): ADRA2A, ADRA2B, ADRA2C
    Dopaminergic (2): DRD1, DRD2
- Observed master numbers: 40 + 32 + 24 + 16 = 112 reachable pairs
- Original unmatched P (paths)    = 0.010
- Original unmatched P (combined) = 0.048

Prerequisite
------------
This script requires the extended STRING subgraph G_ext that was used in
cp1_network_pharmacology.py. The simplest way to make it available:

  1. Open C:\\Projectbulid\\Myopia\\CP1\\scripts\\cp1_network_pharmacology.py
  2. AFTER the line where G_ext is fully constructed (e.g., near the end,
     after all add_node / add_edge calls), add these two lines:

         import pickle, os
         os.makedirs(r"C:\\Projectbulid\\Myopia\\CP1\\data", exist_ok=True)
         with open(r"C:\\Projectbulid\\Myopia\\CP1\\data\\G_ext.pkl", "wb") as f:
             pickle.dump(G_ext, f)

  3. Re-run cp1_network_pharmacology.py once. This creates G_ext.pkl.
  4. Run THIS script.

Output
------
  C:\\Projectbulid\\Myopia\\CP6_assembly\\data\\27_perm_degmatched.csv
      Per-iteration null values (iteration, K, Kstar).
  C:\\Projectbulid\\Myopia\\CP6_assembly\\data\\27_perm_degmatched_summary.txt
      Human-readable summary including observed values, null statistics,
      and empirical P-values.

After running: paste the [STEP 4] and [STEP 5] console output back into
the chat for Phase A3-1 verification, then we proceed to A3-2.

Author: M-LIGHT analysis pipeline
Seed:   20260410 (matches original permutation; reproducible)
Python: 3.10+; depends on networkx, numpy
"""

import os
import sys
import csv
import pickle
import random
from collections import defaultdict
from datetime import datetime

import numpy as np
import networkx as nx


# =====================================================================
# CONFIGURATION  --  EDIT PATHS BELOW IF YOUR LOCAL SETUP DIFFERS
# =====================================================================

GEXT_PICKLE_PATH = r"C:\Projectbulid\Myopia\CP1\data\G_ext.pkl"
OUTPUT_DIR       = r"C:\Projectbulid\Myopia\CP6_assembly\data"
OUTPUT_CSV       = "27_perm_degmatched.csv"
OUTPUT_SUMMARY   = "27_perm_degmatched_summary.txt"

N_ITERATIONS = 10000
RANDOM_SEED  = 20260410

HIPPO_TARGETS = ["LATS1", "LATS2", "YAP1", "WWTR1",
                 "TEAD1", "TEAD2", "TEAD3", "TEAD4"]

RECEPTORS = {
    "Muscarinic":   ["CHRM1", "CHRM2", "CHRM3", "CHRM4", "CHRM5"],
    "Nicotinic":    ["CHRNA3", "CHRNA4", "CHRNA7", "CHRNB2"],
    "Adrenergic":   ["ADRA2A", "ADRA2B", "ADRA2C"],
    "Dopaminergic": ["DRD1", "DRD2"],
}

# Degree-matching bin: proportional with floor and pool-size guard.
DEGREE_BIN_PROPORTIONAL = 0.20  # +-20 percent of target degree
DEGREE_BIN_MIN          = 2     # absolute floor: at least +-2
MIN_POOL_SIZE           = 10    # expand bin if pool smaller than this


# =====================================================================
# HELPERS
# =====================================================================

def load_graph(path):
    if not os.path.isfile(path):
        sys.exit(
            "[ERROR] Could not find G_ext pickle at:\n  " + path +
            "\nSee the docstring at the top of this script for instructions"
            " on saving G_ext from cp1_network_pharmacology.py."
        )
    with open(path, "rb") as fh:
        G = pickle.load(fh)
    print("[INFO] Loaded G_ext: %d nodes, %d edges"
          % (G.number_of_nodes(), G.number_of_edges()))
    return G


def filter_receptors(G, receptor_dict):
    """Match the original cp1 filter: r in G_ext and degree(r) > 0."""
    out = []
    for cls, members in receptor_dict.items():
        for r in members:
            if r in G.nodes() and G.degree(r) > 0:
                out.append((cls, r, G.degree(r)))
    return out


def compute_K_Kstar(G, sources, targets):
    """K = reachable (s, t) pair count.  K* = sum 1/d over reachable pairs."""
    K = 0
    Kstar = 0.0
    for s in sources:
        if s not in G:
            continue
        for t in targets:
            if t not in G or s == t:
                continue
            try:
                d = nx.shortest_path_length(G, s, t)
            except nx.NetworkXNoPath:
                continue
            if d > 0:
                K += 1
                Kstar += 1.0 / d
    return K, Kstar


def build_degree_pool(G, exclude_set):
    pool = defaultdict(list)
    for n in G.nodes():
        if n in exclude_set:
            continue
        pool[G.degree(n)].append(n)
    return pool


def sample_degree_matched(target_degrees, degree_pool, rng):
    """Sample one node per target degree (without replacement)."""
    sampled = []
    used = set()
    max_deg = max(degree_pool.keys()) if degree_pool else 1

    for d in target_degrees:
        bin_w = max(int(round(d * DEGREE_BIN_PROPORTIONAL)), DEGREE_BIN_MIN)
        # initial candidate pool
        candidates = []
        for deg in range(max(1, d - bin_w), d + bin_w + 1):
            for n in degree_pool.get(deg, []):
                if n not in used:
                    candidates.append(n)

        # expand bin until pool is large enough
        expand = bin_w
        while len(candidates) < MIN_POOL_SIZE and expand < max_deg:
            expand += 1
            for deg in (d - expand, d + expand):
                if deg < 1:
                    continue
                for n in degree_pool.get(deg, []):
                    if n not in used and n not in candidates:
                        candidates.append(n)

        if not candidates:
            unused = [n for v in degree_pool.values()
                      for n in v if n not in used]
            if not unused:
                raise RuntimeError("No unused node available for d=%d" % d)
            picked = rng.choice(unused)
        else:
            picked = candidates[rng.randint(0, len(candidates) - 1)]

        sampled.append(picked)
        used.add(picked)

    return sampled


# =====================================================================
# MAIN
# =====================================================================

def main():
    print("=" * 70)
    print("M-LIGHT Phase A3-1: Degree-matched permutation test")
    print("Seed = %d, Iterations = %d" % (RANDOM_SEED, N_ITERATIONS))
    print("=" * 70)

    G = load_graph(GEXT_PICKLE_PATH)

    receptor_info = filter_receptors(G, RECEPTORS)
    receptor_nodes = [r[1] for r in receptor_info]
    receptor_degs  = [r[2] for r in receptor_info]

    print("\n[STEP 0] Receptor source set in G_ext (%d nodes):"
          % len(receptor_info))
    for cls, r, d in receptor_info:
        print("  %-14s %-8s degree=%d" % (cls, r, d))

    missing_hippo = [t for t in HIPPO_TARGETS if t not in G]
    if missing_hippo:
        print("\n[WARNING] Hippo targets missing from G_ext: %s"
              % missing_hippo)

    # ---- Observed values ----
    print("\n[STEP 1] Observed K and K* on real receptor source set...")
    K_obs, Kstar_obs = compute_K_Kstar(G, receptor_nodes, HIPPO_TARGETS)
    print("  Observed K  (reachable pairs)     = %d   "
          "[expected sanity = 112]" % K_obs)
    print("  Observed K* (combined inverse-d)  = %.4f" % Kstar_obs)

    if K_obs != 112:
        print("\n[CAUTION] Observed K differs from master numbers (112).")
        print("          This usually means G_ext differs from the original.")
        print("          Verify the pickle was created from the final version")
        print("          of cp1_network_pharmacology.py before trusting P-values.")

    # ---- Build pool ----
    print("\n[STEP 2] Building degree-stratified candidate pool...")
    exclude = set(receptor_nodes) | set(HIPPO_TARGETS)
    pool = build_degree_pool(G, exclude)
    pool_size = sum(len(v) for v in pool.values())
    print("  Pool size                         = %d" % pool_size)
    print("  Degree range in pool              = %d - %d"
          % (min(pool.keys()), max(pool.keys())))

    # ---- Permutation ----
    print("\n[STEP 3] Running %d degree-matched permutations..."
          % N_ITERATIONS)
    rng = random.Random(RANDOM_SEED)
    rows = []
    for i in range(N_ITERATIONS):
        sampled = sample_degree_matched(receptor_degs, pool, rng)
        Ki, Ksi = compute_K_Kstar(G, sampled, HIPPO_TARGETS)
        rows.append((i + 1, Ki, Ksi))
        if (i + 1) % 1000 == 0:
            print("  Iteration %d / %d" % (i + 1, N_ITERATIONS))

    # ---- Empirical P-values ----
    K_null     = np.array([r[1] for r in rows])
    Kstar_null = np.array([r[2] for r in rows])
    P_K     = (np.sum(K_null     >= K_obs)     + 1) / (N_ITERATIONS + 1)
    P_Kstar = (np.sum(Kstar_null >= Kstar_obs) + 1) / (N_ITERATIONS + 1)

    print("\n[STEP 4] Empirical P-values (degree-matched null):")
    print("  K  (path count): obs = %d, null mean = %.2f, null SD = %.2f, P = %.4f"
          % (K_obs, K_null.mean(), K_null.std(), P_K))
    print("  K* (combined):   obs = %.4f, null mean = %.4f, null SD = %.4f, P = %.4f"
          % (Kstar_obs, Kstar_null.mean(), Kstar_null.std(), P_Kstar))

    print("\n[STEP 5] Comparison vs unmatched permutation (original):")
    print("  Original P (paths,    unmatched)  = 0.010")
    print("  This run P (paths,    degree-matched) = %.4f" % P_K)
    print("  Original P (combined, unmatched)  = 0.048")
    print("  This run P (combined, degree-matched) = %.4f" % P_Kstar)

    # ---- Outputs ----
    if not os.path.isdir(OUTPUT_DIR):
        os.makedirs(OUTPUT_DIR, exist_ok=True)

    csv_path = os.path.join(OUTPUT_DIR, OUTPUT_CSV)
    with open(csv_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["iteration", "K_random", "Kstar_random"])
        for r in rows:
            w.writerow(r)

    summary_path = os.path.join(OUTPUT_DIR, OUTPUT_SUMMARY)
    with open(summary_path, "w", encoding="utf-8") as fh:
        fh.write("M-LIGHT Phase A3-1 - Degree-matched permutation test\n")
        fh.write("=" * 60 + "\n")
        fh.write("Date:       %s\n" % datetime.now().isoformat())
        fh.write("Seed:       %d\n" % RANDOM_SEED)
        fh.write("Iterations: %d\n\n" % N_ITERATIONS)
        fh.write("Receptor source set (%d nodes):\n" % len(receptor_info))
        for cls, r, d in receptor_info:
            fh.write("  %s: %s (degree %d)\n" % (cls, r, d))
        fh.write("\nHippo target set (8 genes): %s\n" % ", ".join(HIPPO_TARGETS))
        fh.write("\n")
        fh.write("Observed K  = %d\n" % K_obs)
        fh.write("Observed K* = %.4f\n\n" % Kstar_obs)
        fh.write("Null K  mean (SD) = %.2f (%.2f)\n"
                 % (K_null.mean(), K_null.std()))
        fh.write("Null K* mean (SD) = %.4f (%.4f)\n\n"
                 % (Kstar_null.mean(), Kstar_null.std()))
        fh.write("Empirical P (K, paths)        = %.4f\n" % P_K)
        fh.write("Empirical P (K*, combined)    = %.4f\n\n" % P_Kstar)
        fh.write("Comparison vs unmatched permutation (original):\n")
        fh.write("  Unmatched P (paths)    = 0.010\n")
        fh.write("  Matched   P (paths)    = %.4f\n" % P_K)
        fh.write("  Unmatched P (combined) = 0.048\n")
        fh.write("  Matched   P (combined) = %.4f\n" % P_Kstar)

    print("\n[OUTPUT] Per-iteration null values: %s" % csv_path)
    print("[OUTPUT] Summary file:               %s" % summary_path)
    print("\n" + "=" * 70)
    print("DONE -- paste [STEP 4] and [STEP 5] output back into the chat")
    print("=" * 70)


if __name__ == "__main__":
    main()
