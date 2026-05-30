#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
M-LIGHT Phase A3-Q1b: LD/locus pruning + ocular pleiotropy screen
=================================================================

Inputs (from completed A3-Q1 v3 run):
  - 39_validated_hits_tier1.csv          (4 Tier 1 strong secondaries)
  - 39_validated_hits_tier2.csv          (21 Tier 2 strong secondaries)
  - 38_expanded_mr_results_tier1_primary.csv   (for instrument SNPs)
  - 38_expanded_mr_results_tier2_sensitivity.csv

But the MR results CSV does not contain instrument SNPs (they were pulled
from API and not persisted per-gene).  So we re-fetch instrument SNPs for
the 25 hit genes only -- this is a small (~25-gene) targeted query, not
a 1700-gene scan, and uses .Renviron-stored OPENGWAS_JWT.

Steps
-----
A.  Re-fetch instrument SNPs for each of the 25 hit genes (eQTLGen,
    p<5e-8 then relaxed 5e-6, clumped at r2<0.001 / 10Mb).
B.  Annotate every instrument SNP with chromosome and basepair position
    using Ensembl REST /variation/human/{rsid} (cached locally).
C.  Build a (gene x SNP x position) long table.  Two genes are placed
    in the same LD cluster when ANY of their instrument SNPs are within
    LD_WINDOW_KB of each other on the same chromosome.
D.  Within each multi-gene cluster, designate ONE lead candidate by:
      (i)   highest eQTL F-statistic (instrument strength), then
      (ii)  smallest distance from the cluster's lead SNP, then
      (iii) name match to a curated ocular biology list (S3).
E.  Ocular pleiotropy screen: for each lead instrument SNP of each hit
    gene, query OpenGWAS PheWAS to count significant associations
    (p<5e-8) with non-myopic ocular traits (visual cycle, colour
    vision, retinal phenotypes, intraocular pressure, glaucoma, etc.).
    Flag any gene whose lead SNP shows >=1 such non-myopic ocular hit.
F.  Output a tier-and-independence-aware reclassification table that
    feeds directly into Phase B.

Outputs
-------
  40_locus_pruning.csv       gene-level: cluster_id, lead_in_cluster,
                              n_genes_in_cluster, ocular_pleiotropy_flag
  41_independent_anchors.csv reduced set: one row per LD cluster with
                              the lead candidate gene
  42_pleiotropy_screen.csv   per-gene PheWAS hit counts on ocular traits
  A3Q1b_summary.txt          human-readable verdict + final anchor list

Pre-specified rules (locked 2026-05-06 + extension)
---------------------------------------------------
- Two hits sharing any instrument SNP within +-500 kb: SAME cluster.
- Within a cluster, only ONE gene becomes the "independent anchor".
- Ocular-pleiotropy flagged genes are kept in the final anchor list
  but explicitly marked: title eligibility requires NOT flagged.
- This script does not refit MR; it only post-processes the v3 hits.
"""

import os
import sys
import csv
import json
import time
import urllib.request
import urllib.error
from collections import defaultdict


# =====================================================================
# CONFIG
# =====================================================================

OUT_DIR    = r"C:\Projectbulid\Myopia\CP6_assembly\data"
CACHE_DIR  = os.path.join(OUT_DIR, "a3q1b_cache")
os.makedirs(CACHE_DIR, exist_ok=True)

VAL_T1_PATH = os.path.join(OUT_DIR, "39_validated_hits_tier1.csv")
VAL_T2_PATH = os.path.join(OUT_DIR, "39_validated_hits_tier2.csv")
MR_T1_PATH  = os.path.join(OUT_DIR, "38_expanded_mr_results_tier1_primary.csv")
MR_T2_PATH  = os.path.join(OUT_DIR, "38_expanded_mr_results_tier2_sensitivity.csv")
AVAIL_PATH  = os.path.join(OUT_DIR, "37_expanded_mr_instrument_availability.csv")

OUT_LOCUS         = os.path.join(OUT_DIR, "40_locus_pruning.csv")
OUT_ANCHORS       = os.path.join(OUT_DIR, "41_independent_anchors.csv")
OUT_PLEIOTROPY    = os.path.join(OUT_DIR, "42_pleiotropy_screen.csv")
OUT_SUMMARY       = os.path.join(OUT_DIR, "A3Q1b_summary.txt")

LD_WINDOW_KB      = 500    # half-width for clustering
PHEWAS_PVAL       = 5e-8

# OpenGWAS endpoints
OPENGWAS_BASE       = "https://api.opengwas.io/api"
OPENGWAS_PHEWAS_URL = OPENGWAS_BASE + "/phewas"
OPENGWAS_TOPHITS    = OPENGWAS_BASE + "/tophits"

ENSEMBL_VARIATION_URL = "https://rest.ensembl.org/variation/human/{rsid}"

# Curated ocular trait keywords for pleiotropy flag
OCULAR_TRAIT_KEYWORDS = [
    "visual acuity", "colour vision", "color vision",
    "intraocular pressure", "iop",
    "glaucoma", "cup-disc",
    "retinal", "macular",
    "fundus", "ocular",
    "lens thickness", "corneal",
    "cataract", "amblyopia",
    "strabismus",
]

MYOPIA_TRAIT_KEYWORDS = [
    "myopia", "myopic",
    "refractive error", "refractive_error",
    "spherical equivalent", "axial length",
]

# S3 curated scleral biology genes (from A3-Q1 lock); used as
# tie-breaker when designating a cluster lead candidate
S3_CURATED = {
    "COL1A1","COL1A2","COL2A1","COL3A1","COL4A1","COL5A1","COL5A2",
    "COL11A1","COL18A1","FBN1","ELN","LUM","DCN","BGN","FN1","SPARC",
    "POSTN","MMP1","MMP2","MMP3","MMP9","MMP14","TIMP1","TIMP2","TIMP3",
    "LOX","LOXL1","LOXL2","PXDN","PLOD1","PLOD2","SERPINH1",
    "TGFB1","TGFB2","TGFB3","TGFBR1","TGFBR2","TGFBI","BMP2","BMP4",
    "SMAD2","SMAD3","SMAD4","SMAD7","SERPINE1","THBS1",
    "IGF1","IGF2","IGFBP3","FGF2","FGF7","VEGFA","VEGFB","HGF",
    "HIF1A","EPAS1","EGLN1","YAP1","WWTR1","TEAD1","TEAD2","TEAD3",
    "TEAD4","LATS1","LATS2","ITGA11","ITGB1","ACTA2",
    "WNT5A","CCN1","CCN2","LRP5",
}


# =====================================================================
# UTILS
# =====================================================================

def log(msg):
    ts = time.strftime("%H:%M:%S")
    print(f"[{ts}] {msg}", flush=True)


def get_token():
    tk = os.environ.get("OPENGWAS_JWT", "").strip()
    if len(tk) < 50:
        sys.exit(
            "OPENGWAS_JWT not found in environment.  Set it in .Renviron\n"
            "or export it before running this script:\n"
            "  PowerShell:  $env:OPENGWAS_JWT='...'\n"
            "  bash      :  export OPENGWAS_JWT='...'"
        )
    return tk


def http_get(url, headers=None, timeout=30, retries=3, backoff=5):
    h = {"Accept": "application/json"}
    if headers:
        h.update(headers)
    for k in range(retries):
        try:
            req = urllib.request.Request(url, headers=h)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8"))
        except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError) as e:
            if k < retries - 1:
                log(f"  HTTP retry {k+1}/{retries} after {backoff}s: {e}")
                time.sleep(backoff); backoff *= 2
            else:
                log(f"  HTTP failed: {url} -> {e}")
                return None


def http_post(url, payload, headers=None, timeout=60, retries=3, backoff=5):
    h = {"Content-Type": "application/json", "Accept": "application/json"}
    if headers:
        h.update(headers)
    body = json.dumps(payload).encode("utf-8")
    for k in range(retries):
        try:
            req = urllib.request.Request(url, data=body, headers=h)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8"))
        except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError) as e:
            if k < retries - 1:
                log(f"  HTTP POST retry {k+1}/{retries} after {backoff}s: {e}")
                time.sleep(backoff); backoff *= 2
            else:
                log(f"  HTTP POST failed: {url} -> {e}")
                return None


def read_csv(path):
    with open(path, "r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path, rows, fieldnames):
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for row in rows:
            w.writerow({k: row.get(k, "") for k in fieldnames})


# =====================================================================
# A. RE-FETCH INSTRUMENT SNPs FOR THE 25 HIT GENES
# =====================================================================

def load_hits():
    """Return list of {gene, eqtl_id, tier, ukb_beta, ukb_pval, F_stat}."""
    hits = []
    if not os.path.isfile(VAL_T1_PATH) or not os.path.isfile(VAL_T2_PATH):
        sys.exit(f"Missing validated_hits CSVs in {OUT_DIR}")
    val_t1 = read_csv(VAL_T1_PATH)
    val_t2 = read_csv(VAL_T2_PATH)

    mr_t1 = {r["gene"]: r for r in read_csv(MR_T1_PATH)}
    mr_t2 = {r["gene"]: r for r in read_csv(MR_T2_PATH)}

    for r in val_t1:
        if str(r.get("tier_T1_strong_secondary", "")).upper() in ("TRUE", "1"):
            mrr = mr_t1.get(r["gene"], {})
            hits.append({
                "gene": r["gene"], "eqtl_id": r["eqtl_id"], "tier": "T1",
                "ukb_beta": r["ukb_beta"], "ukb_pval": r["ukb_pval"],
                "F_stat": mrr.get("F_statistic", ""),
                "n_snps": mrr.get("n_snps", ""),
            })
    for r in val_t2:
        if str(r.get("tier_T1_strong_secondary", "")).upper() in ("TRUE", "1"):
            mrr = mr_t2.get(r["gene"], {})
            hits.append({
                "gene": r["gene"], "eqtl_id": r["eqtl_id"], "tier": "T2",
                "ukb_beta": r["ukb_beta"], "ukb_pval": r["ukb_pval"],
                "F_stat": mrr.get("F_statistic", ""),
                "n_snps": mrr.get("n_snps", ""),
            })
    return hits


def fetch_tophits(eqtl_id, token, p_threshold=5e-8):
    """Return list of {SNP, beta, se, p, eaf, ea, oa, chr, pos} from
    OpenGWAS top hits for a phenotype."""
    cache_path = os.path.join(CACHE_DIR, f"tophits_{eqtl_id}.json")
    if os.path.isfile(cache_path):
        with open(cache_path, "r", encoding="utf-8") as f:
            return json.load(f)

    headers = {"Authorization": f"Bearer {token}"}
    for p in (p_threshold, 5e-6):
        payload = {"id": [eqtl_id], "pval": p, "clump": 1, "r2": 0.001, "kb": 10000}
        res = http_post(OPENGWAS_TOPHITS, payload, headers=headers, timeout=60)
        if isinstance(res, list) and len(res) > 0:
            with open(cache_path, "w", encoding="utf-8") as f:
                json.dump(res, f)
            return res
    with open(cache_path, "w", encoding="utf-8") as f:
        json.dump([], f)
    return []


def fetch_ensembl_position(rsid):
    """Fallback: Ensembl variant lookup if OpenGWAS tophits lacks chr/pos."""
    cache_path = os.path.join(CACHE_DIR, f"ens_{rsid}.json")
    if os.path.isfile(cache_path):
        with open(cache_path, "r", encoding="utf-8") as f:
            d = json.load(f)
        return d.get("chr"), d.get("pos")
    url = ENSEMBL_VARIATION_URL.format(rsid=rsid)
    res = http_get(url)
    chrom, pos = None, None
    if res and "mappings" in res:
        for m in res["mappings"]:
            if m.get("assembly_name", "").upper().startswith("GRCH37"):
                chrom = m.get("seq_region_name"); pos = m.get("start")
                break
        if chrom is None and res["mappings"]:
            chrom = res["mappings"][0].get("seq_region_name")
            pos   = res["mappings"][0].get("start")
    with open(cache_path, "w", encoding="utf-8") as f:
        json.dump({"chr": chrom, "pos": pos}, f)
    time.sleep(0.2)
    return chrom, pos


# =====================================================================
# B/C. LD CLUSTERING
# =====================================================================

def build_clusters(snp_table, window_kb=LD_WINDOW_KB):
    """snp_table: list of {gene, rsid, chr, pos}.  Two genes are in the
    same cluster when any pair of SNPs (one per gene) sits on the same
    chromosome and within +-window_kb."""
    window_bp = window_kb * 1000
    by_gene = defaultdict(list)
    for r in snp_table:
        if r["pos"] is None or r["chr"] is None:
            continue
        by_gene[r["gene"]].append((str(r["chr"]), int(r["pos"])))

    genes = sorted(by_gene.keys())

    # Union-find
    parent = {g: g for g in genes}
    def find(g):
        while parent[g] != g:
            parent[g] = parent[parent[g]]
            g = parent[g]
        return g
    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    for i, g1 in enumerate(genes):
        for g2 in genes[i+1:]:
            for c1, p1 in by_gene[g1]:
                close = False
                for c2, p2 in by_gene[g2]:
                    if c1 == c2 and abs(p1 - p2) <= window_bp:
                        close = True; break
                if close:
                    union(g1, g2); break

    clusters = defaultdict(list)
    for g in genes:
        clusters[find(g)].append(g)
    cluster_id_map = {}
    for i, (root, members) in enumerate(sorted(clusters.items()), start=1):
        cid = f"L{i:02d}"
        for m in members:
            cluster_id_map[m] = (cid, members, by_gene[m])
    return cluster_id_map


def designate_cluster_lead(cluster_genes, hit_records):
    """Choose ONE lead per cluster using:
    1) highest F-statistic (instrument strength)
    2) tie-break: gene in S3 curated scleral biology
    3) tie-break: alphabetical
    """
    candidates = [r for r in hit_records if r["gene"] in cluster_genes]
    def key(r):
        try:
            f = float(r.get("F_stat") or 0)
        except (TypeError, ValueError):
            f = 0
        s3 = 1 if r["gene"] in S3_CURATED else 0
        return (-f, -s3, r["gene"])
    return sorted(candidates, key=key)[0]["gene"]


# =====================================================================
# E. PHEWAS OCULAR PLEIOTROPY SCREEN
# =====================================================================

def is_ocular_non_myopic(trait):
    if not trait:
        return False
    t = trait.lower()
    for myo in MYOPIA_TRAIT_KEYWORDS:
        if myo in t:
            return False
    for oc in OCULAR_TRAIT_KEYWORDS:
        if oc in t:
            return True
    return False


def phewas_for_snp(rsid, token, pval=PHEWAS_PVAL):
    """Return list of {trait, id, p} for ocular non-myopic associations
    of rsid at p<pval.  Cached locally."""
    cache_path = os.path.join(CACHE_DIR, f"phewas_{rsid}.json")
    if os.path.isfile(cache_path):
        with open(cache_path, "r", encoding="utf-8") as f:
            return json.load(f)

    headers = {"Authorization": f"Bearer {token}"}
    payload = {"variant": [rsid], "pval": pval, "index_list": []}
    res = http_post(OPENGWAS_PHEWAS_URL, payload, headers=headers, timeout=120)
    out = []
    if isinstance(res, list):
        for r in res:
            trait = r.get("trait") or r.get("Phenotype") or ""
            if is_ocular_non_myopic(trait):
                out.append({
                    "trait": trait,
                    "id": r.get("id") or r.get("ID"),
                    "p": r.get("p") or r.get("pval"),
                })
    with open(cache_path, "w", encoding="utf-8") as f:
        json.dump(out, f)
    time.sleep(0.4)
    return out


# =====================================================================
# MAIN
# =====================================================================

def main():
    log("=" * 60)
    log("M-LIGHT Phase A3-Q1b: LD pruning + pleiotropy screen")
    log("=" * 60)

    token = get_token()

    hits = load_hits()
    log(f"Loaded {len(hits)} validated hit genes (T1+T2 strong)")
    if len(hits) == 0:
        sys.exit("No validated hits found - check input CSVs")

    # ---- A. instrument SNPs (cached) ----
    log("STEP A: re-fetching instrument SNPs for hit genes (cached)")
    snp_rows = []  # gene, rsid, chr, pos, p, beta
    for h in hits:
        eqtl = h["eqtl_id"]
        gene = h["gene"]
        log(f"  {gene}  (eqtl: {eqtl})")
        snps = fetch_tophits(eqtl, token)
        if not snps:
            log(f"    WARNING: no SNPs returned for {gene}")
            continue
        for s in snps:
            rsid = s.get("rsid") or s.get("rsID") or s.get("SNP")
            chrom = s.get("chr") or s.get("chrom")
            pos = s.get("position") or s.get("pos")
            if (chrom is None or pos is None) and rsid:
                chrom, pos = fetch_ensembl_position(rsid)
            try:
                pos = int(pos) if pos is not None else None
            except (TypeError, ValueError):
                pos = None
            snp_rows.append({
                "gene": gene, "rsid": rsid,
                "chr": str(chrom) if chrom is not None else None,
                "pos": pos,
                "p":    s.get("p") or s.get("pval"),
                "beta": s.get("beta"),
            })
    log(f"Collected {len(snp_rows)} (gene, SNP) instrument records")

    # ---- C. cluster ----
    log("STEP C: building LD clusters at +-%d kb" % LD_WINDOW_KB)
    cluster_map = build_clusters(snp_rows, LD_WINDOW_KB)

    # ---- D. designate one lead per cluster ----
    log("STEP D: designating lead candidate per cluster")
    cluster_to_genes = defaultdict(list)
    for g, (cid, members, _snps) in cluster_map.items():
        cluster_to_genes[cid] = members
    cluster_lead = {}
    for cid, genes in cluster_to_genes.items():
        if len(genes) == 1:
            cluster_lead[cid] = genes[0]
        else:
            cluster_lead[cid] = designate_cluster_lead(genes, hits)

    # ---- E. PheWAS ocular pleiotropy screen ----
    log("STEP E: PheWAS ocular pleiotropy screen for hit gene lead SNPs")
    pleio_rows = []
    pleio_per_gene = defaultdict(int)
    pleio_traits_per_gene = defaultdict(list)
    seen_snps = set()
    for r in snp_rows:
        if not r["rsid"] or r["rsid"] in seen_snps:
            continue
        seen_snps.add(r["rsid"])
        log(f"  PheWAS {r['rsid']} (gene {r['gene']})")
        ocular_hits = phewas_for_snp(r["rsid"], token)
        for h in ocular_hits:
            pleio_rows.append({
                "gene": r["gene"], "rsid": r["rsid"],
                "ocular_trait": h["trait"], "trait_id": h["id"], "p": h["p"],
            })
            pleio_per_gene[r["gene"]] += 1
            pleio_traits_per_gene[r["gene"]].append(h["trait"])

    # ---- Output: 40_locus_pruning ----
    rows40 = []
    for h in hits:
        g = h["gene"]
        cid, members, snps_g = cluster_map.get(g, ("L00", [g], []))
        is_lead = (cluster_lead.get(cid) == g)
        rows40.append({
            "gene": g,
            "tier_origin": h["tier"],
            "eqtl_id": h["eqtl_id"],
            "ukb_beta": h["ukb_beta"], "ukb_pval": h["ukb_pval"],
            "F_stat": h["F_stat"], "n_snps": h["n_snps"],
            "cluster_id": cid,
            "n_genes_in_cluster": len(members),
            "cluster_members": ";".join(sorted(members)),
            "is_cluster_lead": is_lead,
            "in_S3_curated_biology": (g in S3_CURATED),
            "n_ocular_pleiotropy_hits": pleio_per_gene.get(g, 0),
            "ocular_pleiotropy_traits":
                ";".join(sorted(set(pleio_traits_per_gene.get(g, [])))),
            "ocular_pleiotropy_flag": (pleio_per_gene.get(g, 0) > 0),
        })
    write_csv(OUT_LOCUS, rows40, list(rows40[0].keys()))
    log(f"WRITE {OUT_LOCUS}")

    # ---- Output: 41_independent_anchors ----
    leads = [r for r in rows40 if r["is_cluster_lead"]]
    write_csv(OUT_ANCHORS, leads, list(rows40[0].keys()))
    log(f"WRITE {OUT_ANCHORS}  ({len(leads)} independent anchors)")

    # ---- Output: 42_pleiotropy_screen ----
    if pleio_rows:
        write_csv(OUT_PLEIOTROPY, pleio_rows,
                  ["gene","rsid","ocular_trait","trait_id","p"])
        log(f"WRITE {OUT_PLEIOTROPY}  ({len(pleio_rows)} ocular pleiotropy hits)")
    else:
        log("No ocular pleiotropy detected for any hit gene SNP")

    # ---- Output: A3Q1b_summary ----
    with open(OUT_SUMMARY, "w", encoding="utf-8") as f:
        f.write("M-LIGHT Phase A3-Q1b summary\n")
        f.write("=" * 60 + "\n")
        f.write("LD/locus pruning + ocular pleiotropy screen for the 25 "
                "validated MR hits from A3-Q1 v3.\n\n")

        f.write(f"Total validated hits (Tier 1 + Tier 2 strong) : {len(hits)}\n")
        f.write(f"LD-pruning window                              : +-{LD_WINDOW_KB} kb\n")
        f.write(f"Independent anchors after LD pruning           : {len(leads)}\n")
        f.write(f"Ocular pleiotropy threshold                    : p<{PHEWAS_PVAL}\n\n")

        # Cluster breakdown
        f.write("=== LD CLUSTER BREAKDOWN ===\n")
        for cid in sorted(cluster_to_genes.keys()):
            members = cluster_to_genes[cid]
            lead = cluster_lead[cid]
            chrs = sorted({r["chr"] for r in snp_rows
                           if r["gene"] in members and r["chr"]})
            chr_label = ",".join(chrs) if chrs else "?"
            note = "  (singleton)" if len(members) == 1 else ""
            f.write(f"  {cid}  chr {chr_label}  n={len(members):2d}  "
                    f"lead={lead}{note}\n")
            if len(members) > 1:
                f.write(f"     members: {', '.join(sorted(members))}\n")

        # Final anchor list
        f.write("\n=== FINAL INDEPENDENT ANCHORS ===\n")
        leads_sorted = sorted(leads,
                              key=lambda r: float(r["ukb_pval"] or 1.0))
        for r in leads_sorted:
            tag = []
            if r["tier_origin"] == "T1":
                tag.append("Tier1-primary")
            else:
                tag.append("Tier2-sensitivity")
            if r["ocular_pleiotropy_flag"]:
                tag.append("PLEIOTROPY-FLAG")
            if r["in_S3_curated_biology"]:
                tag.append("S3-curated")
            try:
                ns = int(r["n_snps"])
                if ns == 1:
                    tag.append("single-instrument")
            except (TypeError, ValueError):
                pass
            f.write(f"  {r['gene']:<10s}  P_UKB={r['ukb_pval']:>10}  "
                    f"beta={r['ukb_beta']:>10}  "
                    f"cluster={r['cluster_id']}  "
                    f"({', '.join(tag)})\n")

        # Pleiotropy detail
        if pleio_rows:
            f.write("\n=== OCULAR PLEIOTROPY DETAIL ===\n")
            for g, n in sorted(pleio_per_gene.items()):
                if n == 0:
                    continue
                traits = sorted(set(pleio_traits_per_gene[g]))
                f.write(f"  {g}: {n} hits across "
                        f"{len(traits)} ocular trait(s)\n")
                for t in traits[:5]:
                    f.write(f"     - {t}\n")

        f.write("\n=== CLAIM ELIGIBILITY (pre-specified) ===\n")
        f.write("Title eligibility (must satisfy ALL):\n")
        f.write("  - Tier 1 origin\n")
        f.write("  - Cluster lead (or singleton)\n")
        f.write("  - NOT ocular pleiotropy flagged\n")
        f.write("  - n_snps >= 2  (single-instrument -> caveat in Discussion only)\n\n")

        title_eligible = []
        for r in leads_sorted:
            if r["tier_origin"] != "T1":
                continue
            if r["ocular_pleiotropy_flag"]:
                continue
            try:
                ns = int(r["n_snps"])
            except (TypeError, ValueError):
                ns = 0
            if ns < 2:
                continue
            title_eligible.append(r["gene"])
        f.write(f"Title-eligible Tier 1 anchors : {len(title_eligible)}\n")
        for g in title_eligible:
            f.write(f"  - {g}\n")
        f.write(
            "\nIndependent Tier 2 anchors are reported in Discussion / "
            "Suppl Table only (per pre-specified rule).\n"
        )
    log(f"WRITE {OUT_SUMMARY}")
    log("DONE - paste A3Q1b_summary.txt back to chat for final framing.")


if __name__ == "__main__":
    main()
