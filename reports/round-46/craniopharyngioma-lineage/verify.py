#!/usr/bin/env python3
"""Reconstruct publication counts from authoritative public files; aggregate outputs only."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from math import comb, sqrt
import argparse
import csv
import gzip
import hashlib
import json
import subprocess

import numpy as np
from PIL import Image
from openpyxl import load_workbook
from scipy.signal import find_peaks
from scipy.stats import t

BASE = Path(__file__).resolve().parent

def digest(path, unzip=False):
    h = hashlib.sha256()
    with (gzip.open if unzip else open)(path, "rb") as handle:
        while chunk := handle.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()

def fetch(path, url, offline):
    if path.is_file():
        return
    if offline:
        raise FileNotFoundError(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".part")
    subprocess.run(["curl", "-fLsS", "--retry", "3", "--retry-delay", "1",
                    "--max-time", "100", url.replace("ftp:", "https:", 1), "-o", str(temporary)], check=True)
    temporary.replace(path)

def read_matrix(path):
    data = {}
    keys = {"!Sample_geo_accession", "!Sample_source_name_ch1", "!Sample_supplementary_file"}
    with gzip.open(path, "rt", newline="") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if row and row[0] in keys:
                data[row[0]] = row[1:]
            if row and row[0] == "!series_matrix_table_begin":
                break
    return list(zip(data["!Sample_geo_accession"], data["!Sample_source_name_ch1"],
                    data["!Sample_supplementary_file"], strict=True))

def geo_group(source):
    lab = source.casefold().strip()
    if lab.startswith("normal"):
        return "normal"
    if "craniopharyngioma" in lab:
        return "ACP"
    return "other"

def compare_archives(cache, offline):
    a, b = [read_matrix(cache / f"{g}.matrix.gz") for g in ("GSE68015", "GSE94349")]
    def key(u):
        return u.rsplit("/", 1)[-1].split("_", 1)[-1].casefold()
    def selected(matrix):
        return [(gsm, geo_group(source), u) for gsm, source, u in matrix if geo_group(source) != "other"]
    aa, bb = selected(a), selected(b)
    left = {key(u): (g, c, u) for g, c, u in aa}
    right = {key(u): (g, c, u) for g, c, u in bb}
    assert len(aa) == len(left) and len(bb) == len(right)
    assert not {g for g, _, _ in aa} & {g for g, _, _ in bb}
    common = sorted(left.keys() & right.keys())
    pairs = [(left[k], right[k]) for k in common]
    assert all(l[1] == r[1] for l, r in pairs)
    def raw(u):
        p = cache / "cel" / u.rsplit("/", 1)[-1]
        fetch(p, u, offline)
        return digest(p, unzip=True)
    with ThreadPoolExecutor(15) as pool:
        h = list(pool.map(raw, [r[2] for pair in pairs for r in pair]))
    counts = Counter(l[1] for (l, _), x, y in zip(pairs, h[::2], h[1::2]) if x == y)
    # Compare each earlier input against each other later payload, not only the named match.
    cross = sum(x == y for i, x in enumerate(h[::2]) for j, y in enumerate(h[1::2]) if i != j)
    assert counts == {"normal": 16, "ACP": 15} and cross == 0
    return {"GSE68015_records": len(a), "GSE94349_records": len(b),
            "GSE68015_selected_groups": Counter(c for _, c, _ in aa),
            "GSE94349_selected_groups": Counter(c for _, c, _ in bb),
            "GSM_intersection": 0, "same_basename_pairs": len(pairs),
            "equal_uncompressed_CEL_by_group": counts,
            "different_basename_negative_control_equal": cross,
            "different_basename_pairs": len(pairs) * (len(pairs)-1),
            "Wu_Normals_Minimum_Intersection_if_17_from_current_27": 17 + counts["normal"] - sum(c == "normal" for _, c, _ in bb)}

def ranges(mask):
    ids = np.flatnonzero(mask)
    chunks = np.split(ids, np.where(np.diff(ids) > 1)[0] + 1)
    return [(int(c[0]), int(c[-1])) for c in chunks if len(c)]

def published_plot_geometry(cache):
    raw = {}
    with TemporaryDirectory() as temp:
        for page in (6, 9):
            out = Path(temp) / f"f{page}"
            subprocess.run(["pdfimages", "-f", str(page), "-l", str(page), "-j",
                            str(cache / "wu.pdf"), str(out)], check=True)
            image = Path(str(out) + "-000.jpg")
            p = Image.open(image)
            a = np.asarray(Image.fromarray(255-np.asarray(p), "CMYK").convert("RGB")).astype(np.int16)
            raw[page] = (a, digest(image), list(p.size))
    a, a_sha, a_size = raw[6]
    b, b_sha, b_size = raw[9]
    # Coordinates are zero-based in the PDF's native embedded CMYK, 8-bit.
    blue_border, _ = find_peaks(a[24:32,124:394,1].mean(axis=0), prominence=3, distance=7)
    normal = int(blue_border.size)
    tumor = int(len(ranges(a[24,:650,0] - a[24,:650,2] > 100)))
    variants = []
    for y1, y2 in ((230,500), (240,500), (270,500), (275,503), (290,503)):
        for cut in (160,200,215):
            leaf, _ = find_peaks((b[y1:y2,137:860,0] < cut).sum(axis=0), prominence=9, distance=9)
            x = leaf + 137
            variants.append([int(sum(x < 519)), int(sum(x >= 519))])
    ctrl_span = [r for r in ranges(b[550,:,0]-b[550,:,2]>100) if r[1]-r[0]>200]
    case_span = [r for r in ranges(b[630,:,0]-b[630,:,2]>100) if r[1]-r[0]>200]
    assert [normal,tumor]==[27,24] and all(v == [27,24] for v in variants)
    def p(n,r):
        return float(2*t.sf(abs(r)*sqrt((n-2)/(1-r*r)), n-2))
    return {"Fig2A_normal_ACP": [normal,tumor], "Fig2_native_CMYK": {"sha256": a_sha, "size": a_size},
            "Fig6A_Con_Treat": variants[0], "Fig6A_same_counts_sensitivity_settings": len(variants),
            "Fig6A_Con_span_x_inclusive_y550": ctrl_span, "Fig6A_Treat_span_x_inclusive_y630": case_span,
            "Fig6_native_CMYK": {"sha256": b_sha, "size": b_size},
            "Fig6D_P_if_n26_r_at_upper_rounding_bound": p(26, .955),
            "Fig6D_P_if_n51_r_rounding_range": [p(51,.955),p(51,.945)],
            "Fig6D_n_matching_r_and_P_display_rounding": [n for n in range(4,101) if p(n,.955)<=7.05e-27 and p(n,.945)>=6.95e-27]}

def wang_tables(cache):
    s4 = load_workbook(cache / "cmj-s5.xlsx",read_only=True,data_only=True)["Table S4"]
    mat = [list(row) for row in s4.iter_rows(min_row=4,max_row=7,min_col=3,max_col=6,values_only=True)]
    def ri(m):
        n = sum(map(sum,m)); t = comb(n,2)
        agree_same = sum(comb(x,2) for row in m for x in row)
        row_same = sum(comb(sum(row),2) for row in m)
        col_same = sum(comb(sum(col),2) for col in zip(*m))
        agree_diff = t-row_same-col_same+agree_same
        e = row_same*col_same/t
        return {"items":n,"same_in_both_pairs":agree_same,"different_in_both_pairs":agree_diff,
                "all_pairs":t,"rand":(agree_same+agree_diff)/t,
                "adjusted_rand":(agree_same-e)/(.5*(row_same+col_same)-e)}
    wb = load_workbook(cache / "cmj-s7.xlsx",read_only=True,data_only=True)
    rows = wb["Table S11"].iter_rows(min_row=3,max_row=74,min_col=5,max_col=7,values_only=True)
    by_grp=Counter(); positives=Counter()
    for group, _, yes in rows:
        label = str(group) if group in ("WNT","ImA","ImB") else "other_or_missing_subgroup"
        by_grp[label] += 1
        positives[label] += str(yes).strip().casefold() == "yes"
    # A separate workbook tab has the subtype contingency block. Locate it textually.
    t_rows = list(wb["Contigency Table"].iter_rows(values_only=True))
    quoted = {}
    for rr in t_rows[8:]:
        if rr[0] in ("WNT","ImA","ImB"):
            quoted[rr[0]] = [x for x in rr[1:] if isinstance(x,int)]
    assert positives == {"WNT":1,"ImA":2,"ImB":6,"other_or_missing_subgroup":0}
    sheet = load_workbook(cache / "cmj-s2.xlsx",read_only=True,data_only=True)["Sheet2"]
    status = Counter()
    for rr in sheet.iter_rows(min_row=3,max_col=13,values_only=True):
        if rr[2] != "ACP":
            continue
        a = rr[12]
        k = "explicit_variant" if isinstance(a,str) and a.strip().startswith("chr3:") else ("False" if a is False else str(a))
        status[k] += 1
    assert status == {"explicit_variant":104, "False":18, "NA":1}
    assert quoted == {"WNT":[1],"ImA":[2],"ImB":[6]}
    return {"supp_table4_label_order":["WNT","ImA","ImB","PCP"], "supp_table4":mat,
            "supp_table4_Rand_all":ri(mat), "supp_table4_Rand_ACP_only":ri([r[:3] for r in mat[:3]]),
            "supp_table11_records_by_group":by_grp, "supp_table11_giant_cells_yes":positives,
            "supp_table11_independent_contingency_tab_numeric_rows":quoted,
            "supp_table1_ACP_CTNNB1_status":status}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--cache", type=Path, default=Path("cache"))
    p.add_argument("--out", type=Path, default=Path("results.json"))
    p.add_argument("--offline", action="store_true")
    args=p.parse_args()
    spec=json.loads((BASE / "sources.json").read_text())["files"]
    def get(item):
        n,e=item
        dest = args.cache / n
        fetch(dest,e["url"],args.offline)
        assert digest(dest) == e["sha256"], f"Source mismatch: {n}"
    with ThreadPoolExecutor(9) as pool:
        list(pool.map(get,[(k,v) for k,v in spec.items() if v["role"]=="analysis"]))
    result = {"archived_CEL":compare_archives(args.cache,args.offline),
              "Wu_figures":published_plot_geometry(args.cache), "Wang_supplements":wang_tables(args.cache)}
    args.out.write_text(json.dumps(result,indent=2,sort_keys=True,ensure_ascii=False)+"\n")

if __name__=="__main__":
    main()
