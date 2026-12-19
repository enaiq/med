#!/usr/bin/env python3
"""Audit the published FU-ESCC aggregate evidence, disclosing no case IDs or profiles."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from functools import lru_cache
from hashlib import file_digest, sha256
from itertools import combinations
import json
from math import fsum
from pathlib import Path
import re
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET
from zipfile import ZipFile

from openpyxl import load_workbook
from openpyxl.utils import get_column_letter
from scipy.stats import fisher_exact

HERE = Path(__file__).resolve().parent
CASE = re.compile(r"(?<![A-Za-z0-9])E[0-9]{6}(?![A-Za-z0-9])")
CELL = re.compile(r"([A-Z]+)([0-9]+)")
XLS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def acquire(cfg, cache, offline):
    cache.mkdir(parents=True, exist_ok=True)

    def get(item):
        label, source = item
        p = cache / source["file"]
        if not p.exists():
            if offline:
                raise FileNotFoundError(p)
            tmp = p.with_suffix(p.suffix + ".part")
            with urlopen(Request(source["url"], headers={"User-Agent": "AcademicSourceReplay/1.0"}), timeout=80) as data, tmp.open("wb") as out:
                while buf := data.read(1024 * 1024):
                    out.write(buf)
            tmp.replace(p)
        with p.open("rb") as f:
            if file_digest(f, "sha256").hexdigest() != source["sha256"]:
                raise ValueError(f"Source digest changed for {p.name}")
        assert p.stat().st_size == source["bytes"]
        return label, p

    with ThreadPoolExecutor(max_workers=5) as workers:
        return dict(workers.map(get, cfg["replay"].items()))


def read_rows(p):
    book = load_workbook(p, read_only=True, data_only=True)
    try:
        assert len(book.worksheets) == 1
        return list(book.active.values)
    finally:
        book.close()


def case(v):
    x = CASE.search(v) if isinstance(v, str) else None
    return x.group() if x else None


def whitespace(s):
    return " ".join(s.split())


def cletter(i):
    return get_column_letter(i + 1)


def raw_number_map(p):
    with ZipFile(p) as z:
        root = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    result = {}
    for cell in root.iter(XLS + "c"):
        address = cell.get("r")
        col, row = CELL.fullmatch(address).groups()
        if int(row) < 2 or col in {"A", "B"}:
            continue
        assert cell.find(XLS + "f") is None and cell.get("t", "n") == "n"
        value = cell.findtext(XLS + "v")
        assert value is not None and address not in result
        result[address] = value
    return result


def expression(p):
    table = read_rows(p)
    rows = table[1:]
    assert table[0][:2] == ("Gene", "Average_exp_FPKM")
    genes = [r[0] for r in rows]
    assert len(set(genes)) == len(genes) == 20
    keys = [case(x) for x in table[0][2:]]
    assert len(keys) == len(set(keys)) == 201 and None not in keys
    assert all(x.split("_")[-2] == "T" for x in table[0][2:])
    cols = tuple(cletter(i) for i in range(2, len(table[0])))
    num = raw_number_map(p)
    literal = [tuple(num[f"{col}{row}"] for row in range(2, 22)) for col in cols]
    values = [tuple(map(Decimal, items)) for items in literal]
    assert len(num) == len(rows) * len(cols) == 4020
    for j, vec in enumerate(values):
        assert all(float(v) == float(r[j+2]) for v, r in zip(vec, rows))

    groups = defaultdict(list)
    for j, vec in enumerate(values):
        groups[vec].append(j)
    hist = Counter(sum(x == y for x, y in zip(a, b)) for a, b in combinations(values, 2))
    dup = []
    ij = []
    for ids in groups.values():
        if len(ids) > 1:
            assert len(ids) == 2
            a, b = ids
            ij.append((a, b))
            assert keys[a] != keys[b]
            dup.append({
                "table_S3_ranges": [f"{cols[a]}2:{cols[a]}21", f"{cols[b]}2:{cols[b]}21"],
                "equal_exact_decimals": sum(x == y for x, y in zip(values[a], values[b])),
                "identical_stored_numeric_strings": sum(x == y for x, y in zip(literal[a], literal[b])),
                "nonzero_values_per_vector": sum(v != 0 for v in values[a]),
                "distinct_values_per_vector": len(set(values[a])),
                "stored_with_at_least_9_digits_after_decimal": sum(len(v.split(".")[-1]) >= 9 for v in literal[a] if "." in v),
                "distinct_case_keys": 2,
            })
    assert len(ij) == 2 and hist[20] == 2
    assert [(cols[a], cols[b]) for a, b in ij] == [("V", "AI"), ("AO", "AV")]

    def means_after(drop):
        return [fsum(float(col[i]) for j, col in enumerate(values) if j not in drop)/(len(values)-len(drop))
                for i in range(len(rows))]

    orig = [float(r[1]) for r in rows]
    baseline = means_after(set())
    max_error = max(abs(a-b) for a,b in zip(orig, baseline))
    assert max_error < 1e-12
    selected = [gene for gene, v in zip(genes, baseline) if v > 1]
    scenarios = {}
    for label, drop in [("one_per_pair", {b for _, b in ij}),
                        ("both_columns_of_both_pairs", {j for two in ij for j in two})]:
        means = means_after(drop)
        hit = [gene for gene, v in zip(genes, means) if v > 1]
        assert hit == selected
        scenarios[label] = {
            "expression_columns_remaining": len(cols)-len(drop),
            "same_15_genes": True,
            "max_abs_change_in_row_mean_fpkm": max(abs(a-b) for a,b in zip(baseline, means)),
            "nearest_included_mean_above_1": min(v for v in means if v > 1),
        }
    return {"gene_rows": len(rows), "tumor_columns": len(cols), "unique_case_keys": len(set(keys)),
            "numeric_cells": len(num), "all_column_pairs": sum(hist.values()),
            "pairwise_identical_cell_count_histogram": dict(sorted(hist.items())),
            "distinct_expression_vectors": len(groups),
            "nearest_nonduplicate_pair_equal_cells": max(n for n in hist if n < len(rows)),
            "exact_duplicate_pairs": dup, "published_mean_rows_reproduced": len(orig),
            "published_mean_max_abs_error": max_error,
            "selected_at_mean_FPKM_gt_1": len(selected), "delete_duplicate_sensitivity": scenarios}, keys, ij, genes, selected


@lru_cache(maxsize=None)
def fisher(a, b, c, d):
    f = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    return (float(f.pvalue), "co-occurrence" if a*d > b*c else "exclusivity" if a*d < b*c else "neutral")


def pos(v):
    return v is not None and v not in (0, "0", "", "0.0")


def figure_pairs(genetable, selection, start, stop, expected):
    out = []
    ntests = 0
    for a, b in combinations(selection, 2):
        ntests += 1
        x = Counter((pos(u),pos(v)) for u,v in zip(genetable[a][start:stop], genetable[b][start:stop]))
        p, sign = fisher(x[True,True], x[True,False], x[False,True], x[False,False])
        if p < .05:
            out.append({"pair": [a, b], "p_2sided": p, "direction": sign})
    hits = {(frozenset(r["pair"]), r["direction"]) for r in out}
    return {"tests": ntests, "nominal_p_lt_0_05": len(out),
            "matches_printed_pair_and_direction": len(hits & expected), "nominal_pairs": out}


def genotype(p, cfg, keys, dup_index, genes, selected):
    table = read_rows(p)
    header, rows = table[0], table[1:]
    annotated = [case(v) for v in header[:-1]]
    assert len(annotated) == len(set(annotated)) == 199 and None not in annotated
    assert len(header) == 200 and header[-1] is None
    gene_order = [r[0] for r in rows]
    assert len(rows) == len(set(gene_order)) == 3000 and gene_order[:20] == genes
    assert sum(isinstance(r[0],str) for r in rows) == 3000
    assert all(r[-1] == 0 for r in rows)
    by_gene = dict(zip(gene_order, rows))
    # Workbook exported row labels in column A without their header, not an experimental sample.
    col = {k: j + 1 for j, k in enumerate(annotated)}
    expected = {(frozenset(row[:2]),row[2]) for row in cfg["figure2f_transcription"]}
    fixed = figure_pairs(by_gene, selected, 1, 200, expected)
    literal = figure_pairs(by_gene, selected, 0, 199, expected)
    assert fixed["nominal_p_lt_0_05"] == fixed["matches_printed_pair_and_direction"] == len(expected) == 5
    td = sum(pos(x) for x in by_gene["TP53"][1:])
    assert td == cfg["figure2a_TP53_positive_count"] == 174
    assert sum(pos(x) for x in by_gene["TP53"][:-1]) == 175
    overlap = []
    for a,b in dup_index:
        assert keys[a] in col and keys[b] in col
        i,j = col[keys[a]], col[keys[b]]
        x = {n:r[i] for n,r in enumerate(rows) if pos(r[i])}
        y = {n:r[j] for n,r in enumerate(rows) if pos(r[j])}
        common = x.keys() & y.keys()
        # No columns from S2 or combinations of patient-level variants leave memory.
        overlap.append({"nonempty_mutation_rows_each": [len(x),len(y)],
                        "intersection_mutation_rows": len(common),
                        "only_one_column_mutation_rows": len(x.keys()^y.keys()),
                        "same_category_of_shared_mutation_rows": sum(x[k]==y[k] for k in common)})
    assert overlap[0]["only_one_column_mutation_rows"] == 70 and overlap[1]["only_one_column_mutation_rows"] == 103
    cross_ids = set(col) & set(keys)
    assert len(cross_ids) == 196
    shifted = [col[k] for k in cross_ids]
    naive = [i-1 for i in shifted]
    cross_counts = {g:(sum(pos(row[j]) for j in shifted),sum(pos(row[j]) for j in naive))
                    for g,row in by_gene.items()}
    return {"table_S2": {"gene_rows": len(rows), "observed_columns_including_gene": len(header),
                         "case_header_positions": "A1:GQ1", "gene_data_positions": "A2:A3001",
                         "case_data_positions": "B2:GR3001", "unheaded_data_column": "GR", "unheaded_data_column_numeric_zeros": 3000,
                         "case_keys": len(col), "distinct_case_keys_shared_S2_S3": len(set(keys)&set(col)),
                         "TP53_mutation_count_offset_reader": td, "TP53_mutation_count_literal_reader": 175,
                         "figure2f_offset_reader": fixed, "figure2f_literal_reader": literal},
            "DNA_cell_occupancy_for_S3_pairs_in_same_order": overlap}, cross_counts


def subtype_positive_control(p, cross_counts):
    table = read_rows(p)
    rows = table[1:]
    assert len(rows) == 3000 and set(r[1] for r in rows) == set(cross_counts)
    ref = rows[0]
    counts = tuple(int(ref[i]) for i in (6,9,12))
    assert counts == (63,53,80)
    ncheck = fcheck = 0
    pg = []
    deltas_offset, deltas_literal = Counter(), Counter()
    for row in rows:
        n = [int(row[j]) for j in (6,9,12)]
        y = [int(row[j]) for j in (5,8,11)]
        assert tuple(n) == counts
        fixed, literal = cross_counts[row[1]]
        deltas_offset[fixed-sum(y)] += 1
        deltas_literal[literal-sum(y)] += 1
        pg.append(tuple(float(v) for v in row[2:5]))
        for i in range(3):
            a, b, c, d = y[i], n[i]-y[i], sum(y)-y[i], sum(n)-n[i]-(sum(y)-y[i])
            p = fisher(a,b,c,d)[0]
            ncheck += abs(p-row[2+i]) < 5e-12
            fcheck += abs(y[i]/n[i] - row[(7,10,13)[i]]) < 5e-12
    assert ncheck == fcheck == 9000
    assert deltas_offset == {0:3000} and deltas_literal == {-1:3,0:125,1:2757,2:115}
    n_small = sum(any(v < .05 for v in p) for p in pg[:100])
    assert n_small == 7
    return {"gene_rows": len(rows), "gene_set_equals_S2": True, "fixed_case_counts_by_subtype": list(counts),
            "S2_mutation_counts_minus_S4_total_among_196_shared_case_keys": {
                "offset_reader_delta_histogram": dict(sorted(deltas_offset.items())),
                "literal_reader_delta_histogram": dict(sorted(deltas_literal.items()))},
            "ordinary_fisher_two_sided_cells_reproduced": ncheck, "mutation_frequency_cells_reproduced": fcheck,
            "among_first_100_rows_genes_with_one_nominal_p_below_0_05": n_small}


def validate_publication(p):
    root = ET.parse(p)
    assert "10.1038/s41392-025-02306-8" in {x.text for x in root.iter("article-id")}
    text = whitespace(" ".join("".join(x.itertext()) for x in root.iter("p")))
    for phrase in ("co-mutation analysis focusing on the top 20 most frequently mutated genes",
                   "(average FPKM > 1)", "somaticInteractions",
                   "analyzed, only NOTCH1 and OBSCN", "203 pairs of treatment-naïve ESCC tumor",
                   "independent cohort of 160 treatment-naïve ESCC patients"):
        assert phrase in text, phrase
    return {"stated_cohort_1_patients": 203, "stated_cohort_2_patients": 160,
            "case_level_sequences_audited": False}


def cohort_keys(p, cfg, nDNA, nRNA, common):
    published = cfg["figure_S1a_transcription"]
    with ZipFile(p) as z:
        assert sha256(z.read(published["embedded_image"])).hexdigest() == published["image_sha256"]
    assert nDNA == published["WGS_tumor"] and nRNA == published["RNA_tumor"]
    minimum_overlap = nDNA+nRNA-published["cohort_1"]
    assert minimum_overlap == 197 and common == 196
    return {"FigS1a_cohort_1": published["cohort_1"], "FigS1a_WGS_tumor": nDNA,
            "FigS1a_RNA_tumor": nRNA, "observed_E_key_intersection": common,
            "observed_E_key_union": nDNA+nRNA-common, "minimum_overlap_on_same_203_stable_keys": minimum_overlap,
            "observed_S2_only_keys": nDNA-common, "observed_S3_only_keys": nRNA-common}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--cache", type=Path, default=HERE/"cache")
    p.add_argument("--offline", action="store_true")
    a = p.parse_args()
    cfg = json.loads((HERE/"sources.json").read_text())
    files = acquire(cfg, a.cache, a.offline)
    exp, keys, du, genes, select = expression(files["table_S3"])
    ge, sg = genotype(files["table_S2"], cfg, keys, du, genes, select)
    ce = ge["table_S2"]
    denominators = cohort_keys(files["supplementary_figures"], cfg, ce["case_keys"], exp["unique_case_keys"],
                               ce["distinct_case_keys_shared_S2_S3"])
    out = {"article": validate_publication(files["article_xml"]), "published_expression": exp,
           "public_case_key_denominators": denominators,
           "published_mutation_table_and_figure_controls": ge,
           "independent_subtype_summary_control": subtype_positive_control(files["table_S4"], sg)}
    print(json.dumps(out, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
