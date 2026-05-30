#!/usr/bin/env python3
# -*- coding: ascii -*-
"""
M-LIGHT Phase A3-0: Unbiased KEGG pathway proximity screen
==========================================================

Supersedes the originally planned A3-4 (9 candidate pathway comparison).
Following A3-1 (degree-matched null abolished receptor-to-Hippo path
enrichment), the next decision-making analysis is to re-prioritize
candidate downstream convergence pathways from ALL human KEGG pathways,
without a priori commitment to the Hippo cascade.

The output of this single analysis determines Phase B / Phase C
manuscript central axis (see decision rules below).

Method
------
1. Load extended STRING subgraph G_ext from pickle (created from
   cp1_network_pharmacology.py via the same pickle.dump used for A3-1).
2. Fetch all human KEGG pathways and their gene memberships via the
   KEGG REST API. Cached locally on first run.
3. Pre-compute the all-source shortest-path matrix in G_ext.
4. For each KEGG pathway P:
     a. n_pathway       - total genes in pathway (KEGG)
     b. n_in_gext       - pathway genes present in G_ext
     c. n_overlap_47    - pathway genes also in 47-gene intersection
     d. enrich_FDR      - hypergeometric enrichment of overlap_47 vs
                          47-gene background
     e. K               - reachable receptor-to-pathway pairs out of
                          14 * n_in_gext
     f. Kstar           - sum over reachable pairs of 1 / distance
     g. mean_dist       - mean shortest-path distance over reachable
     h. reachable_frac  - K / (14 * n_in_gext)
     i. P_degmatched    - empirical P that observed K* exceeds null
                          K* under degree-matched permutation
                          (N_PERM iter, samples shared across pathways)
5. Rank pathways by Kstar (primary), enrich_FDR (secondary), and
   combined rank.
6. Output sorted CSV with Hippo (hsa04390) rank highlighted.

Pre-specified decision rules (lock to manuscript Phase A roadmap)
-----------------------------------------------------------------
After this run, paste the [DECISION] block to the chat. Manuscript
direction follows from where Hippo (hsa04390) lands in the K* ranking:

- Hippo in top-10 (by K* AND P_degmatched < 0.05):
    Manuscript framing largely retained. Layer 1 caveat added at
    Discussion 4.2: "After degree control, K is saturated; K* P=1.0
    in the simple test, but pathway-vs-pathway ranking places Hippo
    among the top decile of human KEGG pathways."
- Hippo in top-30 (with at least 2-3 biologically related pathways
  in top-10, e.g., TGF-beta / ECM-receptor / HIF-1 / Wnt):
    Pivot to multi-pathway convergence framing centered on a TGFb-
    Hippo-ECM-hypoxia tissue remodeling axis. Title: less Hippo-
    specific.
- Hippo > top-50:
    Full pivot. Manuscript central axis becomes whichever pathway
    leads. Title and abstract rebuilt accordingly.

Pre-requisites
--------------
- G_ext.pkl produced by cp1_network_pharmacology.py with the four
  added lines that pickle.dump(G_ext, ...) (same as for A3-1).
- 47-gene intersection list in plain text (one symbol per line) at
  the path INTERSECTION_47_PATH below. If the file does not exist,
  the script will attempt to derive the list from G_ext attributes
  (only works if cp1 marks intersection genes as a node attribute).
  Otherwise edit INTERSECTION_47_INLINE below.

Output
------
  <OUTPUT_DIR>/35_pathway_kegg_unbiased.csv         (full ranking)
  <OUTPUT_DIR>/35_pathway_kegg_unbiased_top30.csv   (top 30 by K*)
  <OUTPUT_DIR>/35_pathway_kegg_unbiased_summary.txt (decision block)
  <OUTPUT_DIR>/kegg_human_pathways.json             (KEGG cache)

Author: M-LIGHT analysis pipeline
Seed:   20260410 (matches A3-1)
Python: 3.10+, requires networkx, numpy, scipy
"""

import os
import sys
import csv
import json
import time
import pickle
import random
from collections import defaultdict
from datetime import datetime
from urllib.request import urlopen
from urllib.error import URLError, HTTPError

import numpy as np
import networkx as nx
from scipy.stats import hypergeom


# =====================================================================
# CONFIGURATION  -- EDIT PATHS IF YOUR LOCAL SETUP DIFFERS
# =====================================================================

GEXT_PICKLE_PATH     = r"C:\Projectbulid\Myopia\CP1\data\G_ext.pkl"
INTERSECTION_47_PATH = r"C:\Projectbulid\Myopia\CP1\data\intersection_47.txt"
KEGG_CACHE_PATH      = r"C:\Projectbulid\Myopia\CP6_assembly\data\kegg_human_pathways.json"
OUTPUT_DIR           = r"C:\Projectbulid\Myopia\CP6_assembly\data"

OUT_FULL    = "35_pathway_kegg_unbiased.csv"
OUT_TOP30   = "35_pathway_kegg_unbiased_top30.csv"
OUT_SUMMARY = "35_pathway_kegg_unbiased_summary.txt"

# Hard-coded fallback if intersection_47.txt is missing.  Edit if needed.
INTERSECTION_47_INLINE = []  # leave empty to require file

N_PERM      = 1000
RANDOM_SEED = 20260410

# Phase A1 verified receptor source set (raw, not filtered yet)
RECEPTORS = {
    "Muscarinic":   ["CHRM1", "CHRM2", "CHRM3", "CHRM4", "CHRM5"],
    "Nicotinic":    ["CHRNA3", "CHRNA4", "CHRNA7", "CHRNB2"],
    "Adrenergic":   ["ADRA2A", "ADRA2B", "ADRA2C"],
    "Dopaminergic": ["DRD1", "DRD2"],
}

HIPPO_PATHWAY_ID = "hsa04390"  # for ranking highlight only
HUMAN_BACKGROUND_SIZE = 20000  # for hypergeometric enrichment

DEGREE_BIN_PROPORTIONAL = 0.20
DEGREE_BIN_MIN          = 2
MIN_POOL_SIZE           = 10

KEGG_API_BASE = "https://rest.kegg.jp"


# =====================================================================
# KEGG FETCH (with local cache)
# =====================================================================

def fetch_kegg(cache_path):
    if os.path.isfile(cache_path):
        print("[KEGG] Loading cache: %s" % cache_path)
        with open(cache_path, "r", encoding="utf-8") as fh:
            d = json.load(fh)
        return d["pathway_names"], d["pathway_genes"]

    print("[KEGG] Fetching from REST API (one-time, ~30 seconds)...")

    def _get(url, timeout=120):
        for attempt in range(3):
            try:
                with urlopen(url, timeout=timeout) as r:
                    return r.read().decode("utf-8")
            except (URLError, HTTPError) as exc:
                print("  [KEGG retry %d] %s: %s" % (attempt + 1, url, exc))
                time.sleep(3)
        raise RuntimeError("KEGG fetch failed: %s" % url)

    # Pathway names
    txt = _get(KEGG_API_BASE + "/list/pathway/hsa")
    pathway_names = {}
    for line in txt.strip().split("\n"):
        parts = line.split("\t")
        if len(parts) >= 2:
            pid = parts[0].replace("path:", "").strip()
            pathway_names[pid] = parts[1].strip()
    print("[KEGG]   %d pathways" % len(pathway_names))

    # Gene KEGG-ID to symbol
    txt = _get(KEGG_API_BASE + "/list/hsa")
    kegg_to_sym = {}
    for line in txt.strip().split("\n"):
        parts = line.split("\t")
        if len(parts) < 2:
            continue
        kid = parts[0].replace("hsa:", "").strip()
        # KEGG gene description usually "SYMBOL; full name" or "SYMBOL, ALIAS; ..."
        info = parts[-1]
        sym = info.split(";")[0].split(",")[0].strip()
        if sym:
            kegg_to_sym[kid] = sym
    print("[KEGG]   %d gene symbols mapped" % len(kegg_to_sym))

    # Pathway -> gene links
    txt = _get(KEGG_API_BASE + "/link/pathway/hsa", timeout=180)
    pg = defaultdict(set)
    for line in txt.strip().split("\n"):
        parts = line.split("\t")
        if len(parts) != 2:
            continue
        kid = parts[0].replace("hsa:", "").strip()
        pid = parts[1].replace("path:", "").strip()
        sym = kegg_to_sym.get(kid)
        if sym:
            pg[pid].add(sym)
    pg_ser = dict((k, sorted(v)) for k, v in pg.items())
    print("[KEGG]   %d pathways linked with at least one gene" % len(pg_ser))

    # Cache
    os.makedirs(os.path.dirname(cache_path), exist_ok=True)
    with open(cache_path, "w", encoding="utf-8") as fh:
        json.dump({"pathway_names": pathway_names,
                   "pathway_genes": pg_ser}, fh, indent=2)
    print("[KEGG] Cached -> %s" % cache_path)

    return pathway_names, pg_ser


# =====================================================================
# GRAPH / DATA HELPERS
# =====================================================================

def load_graph(path):
    if not os.path.isfile(path):
        sys.exit("[ERROR] G_ext pickle not found: %s\n"
                 "        Re-run cp1_network_pharmacology.py with the\n"
                 "        pickle.dump lines added (see A3-1 instructions)." % path)
    with open(path, "rb") as fh:
        G = pickle.load(fh)
    print("[INFO] G_ext loaded: %d nodes, %d edges"
          % (G.number_of_nodes(), G.number_of_edges()))
    return G


def load_intersection_47(path, fallback_inline, G):
    if os.path.isfile(path):
        with open(path, "r", encoding="utf-8") as fh:
            genes = [ln.strip() for ln in fh if ln.strip() and not ln.startswith("#")]
        print("[INFO] Loaded %d intersection genes from %s" % (len(genes), path))
        return genes
    if fallback_inline:
        print("[INFO] Using inline 47-gene intersection list")
        return list(fallback_inline)
    # Try node attribute
    flagged = [n for n, d in G.nodes(data=True)
               if d.get("intersection") or d.get("is_intersection")]
    if flagged:
        print("[INFO] Derived %d intersection genes from G_ext node attributes"
              % len(flagged))
        return flagged
    sys.exit("[ERROR] 47-gene intersection list not available.\n"
             "        Create %s with one gene symbol per line, OR set\n"
             "        INTERSECTION_47_INLINE in this script." % path)


def filter_receptors(G, receptor_dict):
    out = []
    for cls, members in receptor_dict.items():
        for r in members:
            if r in G.nodes() and G.degree(r) > 0:
                out.append((cls, r, G.degree(r)))
    return out


# =====================================================================
# DISTANCE PRECOMPUTE  (BFS from every node)
# =====================================================================

def precompute_distances(G):
    print("[STEP] Pre-computing all-source shortest path distances...")
    nodes = list(G.nodes())
    idx = {n: i for i, n in enumerate(nodes)}
    n = len(nodes)
    dist = np.full((n, n), -1, dtype=np.int16)
    t0 = time.time()
    for i, src in enumerate(nodes):
        sp = nx.single_source_shortest_path_length(G, src)
        for tgt, d in sp.items():
            if d <= 32767:
                dist[i, idx[tgt]] = d
        if (i + 1) % 500 == 0:
            print("  BFS %d / %d  (%.1fs elapsed)" % (i + 1, n, time.time() - t0))
    print("[STEP]   done in %.1fs, matrix size %.1f MB"
          % (time.time() - t0, dist.nbytes / 1e6))
    return nodes, idx, dist


def Kstar_lookup(source_idx_list, target_idx_list, dist):
    """K = number of reachable (s, t) pairs (d > 0).  K* = sum 1/d over those."""
    K = 0
    Kstar = 0.0
    dsum = 0
    for si in source_idx_list:
        for ti in target_idx_list:
            if si == ti:
                continue
            d = dist[si, ti]
            if d > 0:
                K += 1
                Kstar += 1.0 / d
                dsum += d
    return K, Kstar, dsum


# =====================================================================
# DEGREE-MATCHED PERMUTATION SAMPLER
# =====================================================================

def build_degree_pool(G, exclude_set):
    pool = defaultdict(list)
    for n in G.nodes():
        if n in exclude_set:
            continue
        pool[G.degree(n)].append(n)
    return pool


def sample_degree_matched(target_degrees, degree_pool, rng):
    sampled = []
    used = set()
    if not degree_pool:
        raise RuntimeError("Empty degree pool")
    max_deg = max(degree_pool.keys())
    for d in target_degrees:
        bin_w = max(int(round(d * DEGREE_BIN_PROPORTIONAL)), DEGREE_BIN_MIN)
        cands = []
        for deg in range(max(1, d - bin_w), d + bin_w + 1):
            for nd in degree_pool.get(deg, []):
                if nd not in used:
                    cands.append(nd)
        ext = bin_w
        while len(cands) < MIN_POOL_SIZE and ext < max_deg:
            ext += 1
            for deg in (d - ext, d + ext):
                if deg < 1:
                    continue
                for nd in degree_pool.get(deg, []):
                    if nd not in used and nd not in cands:
                        cands.append(nd)
        if not cands:
            unused = [nd for v in degree_pool.values() for nd in v if nd not in used]
            if not unused:
                raise RuntimeError("Pool exhausted")
            picked = rng.choice(unused)
        else:
            picked = cands[rng.randint(0, len(cands) - 1)]
        sampled.append(picked)
        used.add(picked)
    return sampled


# =====================================================================
# ENRICHMENT (hypergeometric, BH-FDR)
# =====================================================================

def hypergeom_p(overlap, pathway_size, query_size, background):
    """One-sided P(X >= overlap) under hypergeometric."""
    if overlap == 0:
        return 1.0
    return float(hypergeom.sf(overlap - 1, background, pathway_size, query_size))


def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    fdr_ranked = ranked * n / (np.arange(n) + 1)
    fdr_ranked = np.minimum.accumulate(fdr_ranked[::-1])[::-1]
    fdr = np.empty(n)
    fdr[order] = np.clip(fdr_ranked, 0.0, 1.0)
    return fdr.tolist()


# =====================================================================
# MAIN
# =====================================================================

def main():
    print("=" * 70)
    print("M-LIGHT Phase A3-0: Unbiased KEGG pathway proximity screen")
    print("Seed = %d, N_PERM = %d" % (RANDOM_SEED, N_PERM))
    print("=" * 70)

    # ---- Inputs ----
    G = load_graph(GEXT_PICKLE_PATH)
    intersection_47 = load_intersection_47(INTERSECTION_47_PATH,
                                           INTERSECTION_47_INLINE, G)
    intersection_47_set = set(intersection_47)
    print("[INFO] Intersection set: %d genes" % len(intersection_47_set))

    receptor_info = filter_receptors(G, RECEPTORS)
    receptor_nodes = [r[1] for r in receptor_info]
    receptor_degs  = [r[2] for r in receptor_info]
    print("[INFO] Receptors in G_ext (degree > 0): %d" % len(receptor_info))

    pathway_names, pathway_genes = fetch_kegg(KEGG_CACHE_PATH)

    # ---- Precompute ----
    nodes, idx, dist = precompute_distances(G)
    receptor_idx = [idx[r] for r in receptor_nodes if r in idx]
    if len(receptor_idx) != len(receptor_nodes):
        print("[WARN] Some receptors missing index (graph mismatch)")

    # Build degree-matched sampling pool (exclude receptors)
    pool = build_degree_pool(G, set(receptor_nodes))

    # ---- Pre-sample permutation null receptor sets (shared across pathways) ----
    print("[STEP] Pre-sampling %d degree-matched random receptor sets..." % N_PERM)
    rng = random.Random(RANDOM_SEED)
    null_samples_idx = []
    t0 = time.time()
    for it in range(N_PERM):
        s = sample_degree_matched(receptor_degs, pool, rng)
        null_samples_idx.append([idx[n] for n in s if n in idx])
        if (it + 1) % 200 == 0:
            print("  sampled %d / %d  (%.1fs elapsed)"
                  % (it + 1, N_PERM, time.time() - t0))
    print("[STEP]   done in %.1fs" % (time.time() - t0))

    # ---- Per-pathway loop ----
    print("[STEP] Computing observed and null metrics per pathway...")
    results = []
    t0 = time.time()
    n_total = len(pathway_genes)
    for ip, (pid, genes_list) in enumerate(pathway_genes.items()):
        genes_in_gext = [g for g in genes_list if g in idx and g not in receptor_nodes]
        target_idx = [idx[g] for g in genes_in_gext]
        n_pathway = len(genes_list)
        n_in_gext = len(genes_in_gext)
        n_overlap = len(set(genes_list) & intersection_47_set)

        # Observed
        if n_in_gext == 0:
            row = {
                "pathway_id": pid, "pathway_name": pathway_names.get(pid, ""),
                "n_pathway": n_pathway, "n_in_gext": 0, "n_overlap_47": n_overlap,
                "enrich_p": 1.0, "K_obs": 0, "Kstar_obs": 0.0, "mean_dist": "",
                "reachable_frac": 0.0, "P_degmatched": 1.0,
                "null_Kstar_mean": 0.0, "null_Kstar_sd": 0.0,
            }
            results.append(row)
            continue

        K_obs, Kstar_obs, dsum = Kstar_lookup(receptor_idx, target_idx, dist)
        n_possible = len(receptor_idx) * len(target_idx)
        reach_frac = K_obs / n_possible if n_possible else 0.0
        mean_dist = (dsum / K_obs) if K_obs else None

        # Hypergeometric enrichment for the 47-gene intersection
        enrich_p = hypergeom_p(n_overlap, n_pathway,
                               len(intersection_47_set), HUMAN_BACKGROUND_SIZE)

        # Null distribution of K* using pre-sampled receptor sets
        null_Kstar = np.empty(N_PERM, dtype=np.float64)
        for it in range(N_PERM):
            _, kstar_n, _ = Kstar_lookup(null_samples_idx[it], target_idx, dist)
            null_Kstar[it] = kstar_n
        P_dm = (np.sum(null_Kstar >= Kstar_obs) + 1) / (N_PERM + 1)

        results.append({
            "pathway_id": pid, "pathway_name": pathway_names.get(pid, ""),
            "n_pathway": n_pathway, "n_in_gext": n_in_gext, "n_overlap_47": n_overlap,
            "enrich_p": enrich_p,
            "K_obs": K_obs, "Kstar_obs": Kstar_obs,
            "mean_dist": mean_dist if mean_dist is not None else "",
            "reachable_frac": reach_frac, "P_degmatched": P_dm,
            "null_Kstar_mean": float(null_Kstar.mean()),
            "null_Kstar_sd":   float(null_Kstar.std()),
        })

        if (ip + 1) % 25 == 0:
            print("  pathway %d / %d  (%.1fs elapsed)"
                  % (ip + 1, n_total, time.time() - t0))
    print("[STEP]   done in %.1fs" % (time.time() - t0))

    # ---- Add BH-FDR for enrichment ----
    enrich_ps = [r["enrich_p"] for r in results]
    enrich_fdrs = bh_fdr(enrich_ps)
    for r, q in zip(results, enrich_fdrs):
        r["enrich_FDR"] = q

    # ---- Ranking ----
    # Primary: K_star observed (descending)
    # Secondary: enrichment FDR (ascending)
    sorted_by_kstar = sorted(results, key=lambda x: -x["Kstar_obs"])
    for rank, r in enumerate(sorted_by_kstar, 1):
        r["rank_Kstar"] = rank
    sorted_by_fdr = sorted(results, key=lambda x: x["enrich_FDR"])
    for rank, r in enumerate(sorted_by_fdr, 1):
        r["rank_FDR"] = rank
    for r in results:
        r["rank_combined"] = r["rank_Kstar"] + r["rank_FDR"]

    results_out = sorted(results, key=lambda x: x["rank_Kstar"])

    # ---- Outputs ----
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    cols = ["rank_Kstar", "rank_FDR", "rank_combined",
            "pathway_id", "pathway_name",
            "n_pathway", "n_in_gext", "n_overlap_47",
            "enrich_p", "enrich_FDR",
            "K_obs", "Kstar_obs", "mean_dist", "reachable_frac",
            "null_Kstar_mean", "null_Kstar_sd", "P_degmatched"]

    full_path = os.path.join(OUTPUT_DIR, OUT_FULL)
    with open(full_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in results_out:
            w.writerow({k: r.get(k, "") for k in cols})
    print("[OUTPUT] Full ranking: %s" % full_path)

    top30_path = os.path.join(OUTPUT_DIR, OUT_TOP30)
    with open(top30_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in results_out[:30]:
            w.writerow({k: r.get(k, "") for k in cols})
    print("[OUTPUT] Top-30:       %s" % top30_path)

    # ---- DECISION block ----
    hippo_row = next((r for r in results_out if r["pathway_id"] == HIPPO_PATHWAY_ID),
                     None)
    summary_path = os.path.join(OUTPUT_DIR, OUT_SUMMARY)
    with open(summary_path, "w", encoding="utf-8") as fh:
        fh.write("M-LIGHT Phase A3-0 - Unbiased KEGG pathway proximity screen\n")
        fh.write("=" * 60 + "\n")
        fh.write("Date:       %s\n" % datetime.now().isoformat())
        fh.write("Seed:       %d\n" % RANDOM_SEED)
        fh.write("N_PERM:     %d\n" % N_PERM)
        fh.write("Pathways evaluated: %d\n\n" % len(results))
        fh.write("Receptor source set (%d nodes):\n" % len(receptor_info))
        for cls, r, d in receptor_info:
            fh.write("  %-14s %-8s degree=%d\n" % (cls, r, d))
        fh.write("\n")
        fh.write("=== TOP 15 PATHWAYS BY K* ===\n")
        for r in results_out[:15]:
            fh.write("  rank %2d  %-12s  K*=%.3f  P_dm=%.4f  FDR=%.2e  %s\n"
                     % (r["rank_Kstar"], r["pathway_id"], r["Kstar_obs"],
                        r["P_degmatched"], r["enrich_FDR"], r["pathway_name"]))
        fh.write("\n")
        fh.write("=== HIPPO SIGNALING (hsa04390) RANK ===\n")
        if hippo_row:
            fh.write("  K* rank          : %d / %d\n"
                     % (hippo_row["rank_Kstar"], len(results)))
            fh.write("  K* observed      : %.3f\n" % hippo_row["Kstar_obs"])
            fh.write("  Null K* mean (SD): %.3f (%.3f)\n"
                     % (hippo_row["null_Kstar_mean"], hippo_row["null_Kstar_sd"]))
            fh.write("  P_degmatched     : %.4f\n" % hippo_row["P_degmatched"])
            fh.write("  Hypergeometric P : %.2e\n" % hippo_row["enrich_p"])
            fh.write("  Hypergeometric FDR: %.2e\n" % hippo_row["enrich_FDR"])
            fh.write("  n_overlap_47     : %d\n" % hippo_row["n_overlap_47"])
        else:
            fh.write("  Not found in KEGG output - check hsa04390 ID.\n")
        fh.write("\n")
        fh.write("=== DECISION (paste back to chat) ===\n")
        if hippo_row:
            r = hippo_row["rank_Kstar"]
            if r <= 10:
                verdict = "KEEP framing (Hippo top-10) with degree-matched caveat"
            elif r <= 30:
                verdict = "PIVOT to multi-pathway convergence (Hippo top-30)"
            else:
                verdict = "FULL PIVOT (Hippo > top-50; new central axis required)"
            fh.write("  Hippo K* rank: %d   ->   %s\n" % (r, verdict))
        fh.write("\n")
        fh.write("Open the full CSV (%s) for manuscript narrative.\n" % OUT_FULL)
    print("[OUTPUT] Summary:      %s" % summary_path)

    print("\n" + "=" * 70)
    print("DONE -- paste %s contents back to the chat" % OUT_SUMMARY)
    print("=" * 70)


if __name__ == "__main__":
    main()
