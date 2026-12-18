#!/usr/bin/env python3
"""Conditional overall-positive count check across S12/S13; Python 3.9+ stdlib."""
import argparse
from collections import defaultdict
from decimal import Decimal
from itertools import combinations
import json
from math import ceil, floor
from pathlib import Path
import verify

COUNTS_FILE = "41421_2021_271_MOESM26_ESM.xlsx"
COUNTS_SHA256 = "7ac4eafe18d3b862e3a7d6444d5b64529486a24515de78a7a68e9818f11386d0"
MARKERS_FILE = "41421_2021_271_MOESM25_ESM.xlsx"
HALF_LAST_DIGIT = Decimal("0.0005")

def detected_bound(p, n):
    """Include both ties regardless of software/platform floating-point tie handling."""
    return max(0, ceil(n * (p - HALF_LAST_DIGIT))), min(n, floor(n * (p + HALF_LAST_DIGIT)))

def total_bound(n, N, pd):
    target = detected_bound(pd["pct.1"], n)
    rest = detected_bound(pd["pct.2"], N - n)
    if target[0] > target[1] or rest[0] > rest[1]:
        return None
    return target[0] + rest[0], target[1] + rest[1]

def intersect(a, b):
    if a is None or b is None:
        return None
    lo, hi = max(a[0], b[0]), min(a[1], b[1])
    return (lo, hi) if lo <= hi else None

def run(directory):
    sources = {
        "S12": {"url": verify.BASE + MARKERS_FILE, "sha256": verify.SOURCES[25][1]},
        "S13": {"url": verify.BASE + COUNTS_FILE, "sha256": COUNTS_SHA256},
        "scope": "Both tests use all cells summarized in S13 as their common universe, with the target cluster as group 1, its complement as group 2, and the same detection definition for each gene.",
        "seurat_percentage_definition": "https://github.com/satijalab/seurat/blob/v3.1.0/R/differential_expression.R#L505-L516",
        "seurat_complement_default": "https://github.com/satijalab/seurat/blob/v3.1.0/R/differential_expression.R#L789-L797",
        "paper_methods": "https://pmc.ncbi.nlm.nih.gov/articles/PMC8149399/#Sec18",
    }
    sheets = dict(verify.xml_workbook(verify.load(directory, COUNTS_FILE, COUNTS_SHA256)))
    source_rows = dict(sheets["Table S13"])
    count_cols = "CDEFG"
    counts = {int(source_rows[i]["A"]): dict(row=i, categories={source_rows[2][c]: int(source_rows[i][c]) for c in count_cols})
              for i in range(3, 13)}
    for part in counts.values():
        part["total"] = sum(part["categories"].values())
    sum_categories = {source_rows[2][c]: sum(part["categories"][source_rows[2][c]] for part in counts.values()) for c in count_cols}
    totals_row = {source_rows[2][c]:int(source_rows[13][c]) for c in count_cols}
    assert sum_categories == totals_row
    N = sum(totals_row.values())
    ns = {i: c["total"] for i, c in counts.items()}
    tables, bounds = {}, {}
    display = {}
    for sheet, rows in verify.xml_workbook(verify.load(directory, MARKERS_FILE, verify.SOURCES[25][1])):
        i = int(sheet.rsplit("-", 1)[1]) - 1
        markers = verify.extract(rows)
        tables[i] = {g:(r, {k:d[k] for k in ("pct.1", "pct.2")}) for g,r,d in markers}
        assert len(tables[i]) == len(markers)
        bounds[i] = {g: total_bound(ns[i], N, d) for g,(_,d) in tables[i].items()}
        display[i] = sheet

    pairs = []
    for i, j in combinations(sorted(tables), 2):
        common = sorted(set(tables[i]) & set(tables[j]))
        disjoint = []
        for g in common:
            aa, bb = bounds[i][g], bounds[j][g]
            if intersect(aa,bb) is None:
                disjoint.append(dict(gene=g, left_row=tables[i][g][0], right_row=tables[j][g][0],
                    left_total=aa,right_total=bb))
        pairs.append(dict(left_cluster=i,right_cluster=j,shared_genes=len(common),disjoint=disjoint))

    def summarize_pairs(records):
        return dict(pairs=len(records),pairs_with_shared_genes=sum(r["shared_genes"]>0 for r in records),
                    shared_gene_pair_tests=sum(r["shared_genes"] for r in records),
                    pairs_with_disjoint_genes=sum(bool(r["disjoint"]) for r in records),
                    disjoint_gene_pair_tests=sum(len(r["disjoint"]) for r in records))

    consensus = {}
    by_gene = defaultdict(list)
    for i in sorted(set(tables) - {2,3}):
        for g in set(tables[2]) & set(tables[i]):
            r,d = tables[i][g]
            assert bounds[i][g] is not None
            by_gene[g].append(dict(cluster=i,sheet=display[i],row=r,pct=d,total=bounds[i][g]))
    for g, rows in sorted(by_gene.items()):
        low, high = max(r["total"][0] for r in rows), min(r["total"][1] for r in rows)
        assert low <= high
        consensus[g] = (low, high)

    def overlap_how_many(n):
        return sum(intersect(total_bound(n,N,tables[2][g][1]), bb) is not None for g,bb in consensus.items())
    feasible = [n for n in range(1,N) if overlap_how_many(n) == len(consensus)]
    s2_s3 = [p for p in pairs if (p["left_cluster"],p["right_cluster"])==(2,3)][0]
    assert (ns[2],ns[3],N) == (2099,1595,13163)
    assert len(s2_s3["disjoint"]) == 11
    assert summarize_pairs(pairs) == dict(pairs=45,pairs_with_shared_genes=32,
        shared_gene_pair_tests=270,pairs_with_disjoint_genes=8,disjoint_gene_pair_tests=36)
    assert all(2 in (p["left_cluster"],p["right_cluster"]) for p in pairs if p["disjoint"])
    assert feasible == list(range(1577,1611))
    return dict(sources=sources, counts=counts, totals_row=totals_row, common_universe_size=N,
        count_check=dict(all=summarize_pairs(pairs),
            omitting_cluster_2=summarize_pairs([p for p in pairs if 2 not in (p["left_cluster"],p["right_cluster"])]),
            involving_cluster_2=summarize_pairs([p for p in pairs if 2 in (p["left_cluster"],p["right_cluster"])])),
        cluster_2_vs_3=dict(shared=s2_s3["shared_genes"], disjoint=len(s2_s3["disjoint"]),
            all_gene_bounds={g:{"cluster_2":bounds[2][g],"cluster_3":bounds[3][g]} for g in sorted(set(tables[2])&set(tables[3]))}),
        pair_details=pairs, references_excluding_2_and_3=dict(sources_per_gene=dict(sorted(by_gene.items())),
            consensus_total_per_gene=consensus, total_genes=len(consensus),
            number_compatible_using_cluster2_n=overlap_how_many(ns[2]),
            number_compatible_using_cluster3_n=overlap_how_many(ns[3]),
            whole_range_search=[1,N-1],all_feasible_target_denominators=feasible))

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--source-dir", type=Path, help="Local directory with original S12 and S13 XLSX files; default: direct public download.")
    a = p.parse_args()
    print(json.dumps(run(a.source_dir), ensure_ascii=False, indent=2, default=str))
