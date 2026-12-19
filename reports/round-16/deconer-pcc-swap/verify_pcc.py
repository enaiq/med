#!/usr/bin/env python3
"""Compare S3's published PCC against vector point coordinates in S7/S8."""
import argparse
import csv
from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction
import hashlib
import io
import json
from math import isfinite
from pathlib import Path
import urllib.request
import warnings
import zipfile
import xml.etree.ElementTree as ET

import fitz
import numpy as np
import openpyxl
from scipy.stats import ConstantInputWarning, pearsonr, spearmanr

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12221868.1/"
SUPPLEMENT = "qzaf009_supplementary_data.zip"
SOURCES = {
    SUPPLEMENT: "8c4930cc6cd54ebc4d8b5eb2ef922f6b943d8160279631d595d46c7138b539af",
    "Figure S7.pdf": "3b74809d2ef2d0139fad2b346c6f5876c1f70f9b254675c123e4129a7e9644d6",
    "Figure S8.pdf": "646d46d7ffcd7fd72ea8543b747941276ce893efaabd3a4c6fef17e1b8f9a539",
    "Table S3.xlsx": "6e97b1321ba63b62b17f851d6fd1d7afc8a362be3f61d289362d45482f18a051",
    "File S1.docx": "660ef9daad81b2300de12211455b30131d8188a8c54d72bffe1f721873c9eaf9",
    "supplementary material captions.docx": "365c471eeb4c0fa72c5725e79b05a9cca6aa7598adb4a40f6f097a9f38adb437",
}
RANGES = {"S3A": (6, 13), "S3B": (18, 31), "S3C": (36, 42), "S3D": (47, 59)}
FIGURES = {
    "S7": ("S3B", [0, 145, 278, 412], [0, 134, 268], [
        ["ARIC", "CIBERSORT", "DeconRNASeq"], ["dtangle", "EPIC", "FARDEEP"]]),
    "S8": ("S3D", [0, 145, 278, 412], [0, 133.5, 267, 401, 545.8], [
        ["ARIC", "Bisque", "CIBERSORTx"], ["DWLS", "MOMF", "MuSiC"],
        ["SCDC", "Scaden", "TAPE"], ["HiDecon", "EnsDeconv"]]),
}
TOL = 0.001  # Chosen for approximate printed vector coordinates, not spreadsheet precision.
SIZES = [45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55]


def checked(data, name):
    h = hashlib.sha256(data).hexdigest()
    if h != SOURCES[name]:
        raise ValueError(f"{name}: SHA-256 {h} != {SOURCES[name]}")
    return data


def read_source(path):
    if path:
        data = path.read_bytes()
    else:
        with urllib.request.urlopen(BASE + SUPPLEMENT, timeout=45) as f:
            data = f.read()
    z = zipfile.ZipFile(io.BytesIO(checked(data, SUPPLEMENT)))
    return {k: checked(z.read(k), k) for k in SOURCES if k != SUPPLEMENT}


def columns(sheet, range_name):
    first, _ = RANGES[range_name]
    return {c.value: c.column for c in sheet[first - 1][1:] if c.value is not None}


def decimals(value):
    """Recover ordinary General-format decimals from the parsed IEEE value."""
    v = Decimal(str(value))
    return Fraction(v), Fraction(10) ** min(0, v.as_tuple().exponent) / 2


def lattice(value, n):
    """Spearman for n ranks with no ties: 1 - 12k/[n(n*n-1)], integer k."""
    v, half = decimals(value)
    scale = Fraction(n * (n*n - 1), 12)
    index = round((1 - v) * scale)
    return abs(v - (1 - index / scale)) <= half


def lattice_summary(sheet):
    ans = {}
    for name, (start, end) in RANGES.items():
        ans[name] = {
            "test_counts_by_method": {},
            "total_numerical": 0,
            "grid_size_compatibility": dict.fromkeys(SIZES, 0),
        }
        for method, j in columns(sheet, name).items():
            found = [sheet.cell(i, j) for i in range(start, end + 1)]
            nums = [c for c in found if isinstance(c.value, (int, float))]
            matches = [c.coordinate for c in nums if lattice(c.value, 50)]
            ans[name]["total_numerical"] += len(nums)
            for n in SIZES:
                ans[name]["grid_size_compatibility"][n] += sum(lattice(c.value, n) for c in nums)
            ans[name]["test_counts_by_method"][method] = {
                "numerical": len(nums), "matches_at_n50": matches,
            }
    # Pearson and Spearman controls with small no-tie ranks, including parity.
    assert lattice(float(Fraction(1) - Fraction(12, 124950)), 50)
    assert not lattice(float(Fraction(1) - Fraction(6, 124950)), 50)
    return ans


def get_strokes(page):
    groups = defaultdict(list)
    for d in page.get_drawings():
        c = d["color"]
        if not c or max(c) - min(c) < .10 or d["type"] != "s" or len(d["items"]) > 5:
            continue
        r = d["rect"]
        if r.width > 7 or r.height > 7:
            continue
        key = tuple(round(x, 3) for x in c)
        groups[key].append(((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2, d["seqno"]))
    legend = []
    for color, points in groups.items():
        lg = [s for s in points if s[0] > 415]
        assert lg, color
        legend.append((color, len(lg), sum(s[1] for s in lg) / len(lg)))
    legend.sort(key=lambda r: r[2])
    return groups, legend


def extract(sheet, archive):
    data, pairs, meta = [], {}, {}
    for fig, (tab, xx, yy, methods) in FIGURES.items():
        first, last = RANGES[tab]
        with fitz.open(stream=archive[f"Figure {fig}.pdf"], filetype="pdf") as document:
            assert len(document) == 1
            p = document[0]
            assert not p.get_images(), "Expected vector graphics"
            groups, legend = get_strokes(p)
        cells = [sheet.cell(i, 1).value for i in range(first, last + 1)]
        assert len(cells) == len(legend)
        meta[fig] = {
            "xlsx_section": tab,
            "panel_x_endpoints": xx, "panel_y_endpoints": yy,
            "color_legend_order": [
                {"cell_type": c, "rgb": rgb, "strokes_per_marker": k, "legend_y": round(y, 3)}
                for c, (rgb, k, y) in zip(cells, legend)
            ],
        }
        for ri, ms in enumerate(methods):
            for ci, method in enumerate(ms):
                for (key, parts, _), label, i in zip(legend, cells, range(first, last + 1)):
                    g = [s for s in groups[key] if xx[ci] < s[0] < xx[ci + 1] and yy[ri] < s[1] < yy[ri + 1]]
                    assert len(g) == 50 * parts, (fig, method, label, len(g))
                    for k in range(0, len(g), parts):
                        fragment = g[k:k + parts]
                        assert max(a[0] for a in fragment) - min(a[0] for a in fragment) < 1.2
                        assert max(a[1] for a in fragment) - min(a[1] for a in fragment) < 1.3
                    xy = g[::parts]
                    # Fixed offsets from symbol shape or chart origin disappear from correlation.
                    # Flip the PDF downward coordinate so that expression increases upward.
                    x = np.array([round(s[0], 3) for s in xy])
                    y = np.array([-round(s[1], 3) for s in xy])
                    pairs[(fig, method, label)] = (x, y)
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore", ConstantInputWarning)
                        p = float(pearsonr(x, y).statistic)
                        s = float(spearmanr(x, y).statistic)
                    cell = sheet.cell(i, columns(sheet, tab)[method])
                    v = cell.value if isinstance(cell.value, (int, float)) else None
                    data.append({
                        "figure": fig, "table_section": tab, "xlsx_cell": cell.coordinate,
                        "method": method, "cell_type": label, "n": len(x),
                        "unique_pdf_x": len(set(x)), "unique_pdf_y": len(set(y)),
                        "published_PCC": v,
                        "pearson_pdf": p if isfinite(p) else None,
                        "spearman_pdf": s if isfinite(s) else None,
                        "abs_error_pearson": abs(p - v) if v is not None and isfinite(p) else None,
                        "abs_error_spearman": abs(s - v) if v is not None and isfinite(s) else None,
                    })
    # Confirm same x order across algorithm panels for every on-figure sample;
    # per-panel point origin and affine x scale differ, hence standardize first.
    for fig in FIGURES:
        deviations = []
        names = {r["cell_type"] for r in data if r["figure"] == fig}
        for c in names:
            vectors = [x for (f, m, k), (x, _) in pairs.items() if f == fig and k == c]
            standardized = [(x - x.mean()) / x.std() for x in vectors]
            deviations.extend(float(r) for r in np.ptp(standardized, axis=0))
        max_res = max(deviations)
        assert max_res < .003, (fig, max_res)
        meta[fig]["max_cross_panel_same_draw_order_standardized_X_disagreement"] = round(max_res, 7)
    return data, meta


def compare(data, tol):
    p = lambda x: x["abs_error_pearson"] is not None and x["abs_error_pearson"] < tol
    s = lambda x: x["abs_error_spearman"] is not None and x["abs_error_spearman"] < tol
    out = {}
    for fig in FIGURES:
        d = [r for r in data if r["figure"] == fig and r["published_PCC"] is not None]
        out[fig] = {
            "joint_method_cell_comparisons": len(d),
            "pearson_matches": sum(map(p, d)), "spearman_matches": sum(map(s, d)),
            "both_match": sum(p(r) and s(r) for r in d),
            "pearson_only": sum(p(r) and not s(r) for r in d),
            "spearman_only": sum(s(r) and not p(r) for r in d),
            "neither": sum(not p(r) and not s(r) for r in d),
            "by_method": {
                m: {"n": len(q), "pearson": sum(map(p, q)), "spearman": sum(map(s, q))}
                for m in sorted({r["method"] for r in d})
                for q in [[r for r in d if r["method"] == m]]
            }
        }
    return out


def rankings(data):
    by = defaultdict(list)
    for r in data:
        if r["figure"] == "S8" and r["published_PCC"] is not None and r["pearson_pdf"] is not None:
            by[r["cell_type"]].append(r)
    result = {}
    for k, rs in by.items():
        by_pub = sorted(rs, key=lambda r: (-r["published_PCC"], r["method"]))
        by_p = sorted(rs, key=lambda r: (-r["pearson_pdf"], r["method"]))
        rev = sum(
            (a["published_PCC"] - b["published_PCC"]) * (a["pearson_pdf"] - b["pearson_pdf"]) < 0
            for j, a in enumerate(rs) for b in rs[j+1:]
        )
        result[k] = {
            "published_winner": by_pub[0]["method"], "pearson_winner": by_p[0]["method"],
            "published_rank": [r["method"] for r in by_pub], "pearson_pdf_rank": [r["method"] for r in by_p],
            "strict_rank_pair_reversals": rev, "n_pairwise_comparisons": len(rs) * (len(rs) - 1) // 2,
        }
    return result


def rounded(obj):
    if isinstance(obj, float):
        return round(obj, 10)
    if isinstance(obj, dict):
        return {k: rounded(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [rounded(v) for v in obj]
    return obj


def main():
    a = argparse.ArgumentParser()
    a.add_argument("--supplement", type=Path, help="Path to publisher supplement zip; fetch official source by default")
    a.add_argument("--comparisons", type=Path, help="Write 227 paired per-cell comparison records to CSV")
    args = a.parse_args()
    source = read_source(args.supplement)
    wb = openpyxl.load_workbook(io.BytesIO(source["Table S3.xlsx"]), data_only=True)
    sheet = wb.active
    assert "PCC" in sheet["A1"].value and "Pearson correlation coefficient" in sheet["A2"].value
    cap = zipfile.ZipFile(io.BytesIO(source["supplementary material captions.docx"]))
    cap_root = ET.fromstring(cap.read("word/document.xml"))
    cap_text = "\n".join(" ".join("".join(row.itertext()).split()) for row in cap_root.findall(".//{*}p"))
    for fig, next_fig, data_name in [("S7", "S8", "fine_bulk"), ("S8", "S9", "human_PBMC")]:
        part = cap_text.split("Figure " + fig, 1)[1].split("Figure " + next_fig, 1)[0]
        assert data_name in part and "PCC for each cell type can be found in Table S3" in part
    data, meta = extract(sheet, source)
    metric = compare(data, TOL)
    assert metric["S7"]["joint_method_cell_comparisons"] == 83, metric["S7"]
    assert metric["S7"]["pearson_matches"] == 83, metric["S7"]
    assert metric["S8"]["joint_method_cell_comparisons"] == 135, metric["S8"]
    assert metric["S8"]["spearman_matches"] > 120 and metric["S8"]["pearson_matches"] < 10, metric["S8"]
    lat = lattice_summary(sheet)
    assert lat["S3A"]["grid_size_compatibility"][50] == lat["S3B"]["grid_size_compatibility"][50] == 0
    if args.comparisons:
        with args.comparisons.open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(data[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rounded(data))
    print(json.dumps(rounded({
        "source_sha256": SOURCES,
        "archive_url": BASE + SUPPLEMENT,
        "figures": meta,
        "total_rows": len(data),
        "grid_check_rounded_to_table_precision": lat,
        "figure_metric_matching_primary_absolute_tolerance": TOL,
        "figure_metric_matches": metric,
        "figure_metric_matches_tolerance_sensitivity": {
            str(v): compare(data, v) for v in [0.0001, 0.0005, 0.002, 0.005, 0.01]},
        "S8_approximate_Pearson_rank_changes": rankings(data),
    }), ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
