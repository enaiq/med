#!/usr/bin/env python3
"""Reproduce GIST figure- and table-level aggregates. Python 3.10+, numpy/scipy/Pillow/lxml/PyMuPDF."""
import argparse
import hashlib
import io
import json
import math
import re
from itertools import groupby, product
from pathlib import Path
from urllib.request import Request, urlopen
from zipfile import ZipFile

import fitz
import numpy as np
from lxml import etree, html
from PIL import Image
from scipy.stats import chi2, chi2_contingency, fisher_exact

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--cache", type=Path, default=Path("gist-cache"))
ap.add_argument("--out", type=Path, default=Path("results.json"))
ap.add_argument("--offline", action="store_true")
ap.add_argument("--review-dir", type=Path, help="Optionally render Gu PDF text proof pages locally.")
args = ap.parse_args()
src = json.loads(Path(__file__).with_name("sources.json").read_text())
args.cache.mkdir(parents=True, exist_ok=True)


def digest(a):
    return hashlib.sha256(a).hexdigest()


def acquire(row):
    p = args.cache / row["local_name"]
    if not p.exists():
        if args.offline:
            raise FileNotFoundError(p)
        with urlopen(Request(row["url"], headers={"User-Agent": "Mozilla/5.0"}), timeout=35) as rr:
            p.write_bytes(rr.read())
    b = p.read_bytes()
    if digest(b) != row["sha256"] and not row.get("allow_html_snapshot_change"):
        raise ValueError(f"Source changed: {row['local_name']}; review original and hashes.")
    return b


raw = {r["local_name"]: acquire(r) for r in src["sources"]}
zipname = "cmj-supp.dat"
z = ZipFile(io.BytesIO(raw[zipname]))
for mem in next(x["members"] for x in src["sources"] if x["local_name"] == zipname):
    assert digest(z.read(mem["path"])) == mem["sha256"]
doc = etree.fromstring(z.read("word/document.xml"))
ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
xml = etree.fromstring(raw["PMC11556965.xml"])


def plain(el):
    return " ".join("".join(el.itertext()).split())


def make_values(row):
    return ["".join(c.xpath(".//w:t/text()", namespaces=ns)).strip()
            for c in row.xpath("./w:tc", namespaces=ns)]


tbl = doc.xpath("//w:body/w:tbl", namespaces=ns)[0]
rows = list(map(make_values, tbl.xpath("./w:tr", namespaces=ns)))
paragraphs = doc.xpath("//w:body/w:p", namespaces=ns)
paragraphs = ["".join(p.xpath(".//w:t/text()", namespaces=ns)).strip() for p in paragraphs]
assert any(s.startswith("A total of 142 Chinese GIST patients") for s in paragraphs)
assert any("Pearson Chi-squared test and continuity-correction" in s for s in paragraphs)
assert any(s.startswith("Supplementary Figure 2:") and "waterfall" in s for s in paragraphs)
assert any(s.startswith("Supplementary Figure 4:") and "waterfall" in s for s in paragraphs)
art = plain(xml.find("body"))
for phrase in ["(35/142)", "(107/142)", "4/15", "10/35", "6.20% vs. 2.73%", "5.00% vs. 12.27%", "1.67% vs. 18.94%"]:
    assert phrase in art, phrase


def rowset(label, n):
    i = next(i for i, r in enumerate(rows) if r[0] == label)
    return rows[i + 1:i + 1 + n]


def tabcounts(label, n):
    return [[int(re.match(r"\d+", c).group()) for c in r[1:4]] for r in rowset(label, n)]


ki = tabcounts("Ki67 expression", 4)
stage = tabcounts("Stage", 5)
pdl = tabcounts("PD-L1 status", 3)
dog = tabcounts("DOG1 expression status", 3)
assert ki == [[15, 7, 22], [15, 2, 17], [30, 4, 34], [47, 22, 66]]
assert stage == [[24, 6, 30], [18, 3, 21], [25, 7, 32], [23, 10, 33], [17, 9, 26]]
assert rowset("Stage", 5)[3][2] == "10 (25.71)"
table = {
    "stage_iv_mutant_wt_total": stage[3],
    "wt_stage_iv_pct_printed": 25.71, "wt_stage_iv_pct_recomputed": 100*stage[3][1]/35,
    "stage_iv_count_equivalent_to_printed_wt_pct": 9,
    "ki67_table_columns_mutant_wt_total": ki,
    "ki67_known_from_group_cells_mutant_wt": np.sum(ki[:3], axis=0).tolist()[:2],
    "ki67_known_from_body_mutant_wt": [60, 15],
    "ki67_wt_high_pct_using_three_printed_bins": 100*ki[2][1]/sum(q[1] for q in ki[:3]),
    "ki67_wt_high_pct_using_body": 100*4/15,
    "ki67_unknown_sum_of_groups_vs_printed_total": [sum(ki[-1][:2]), ki[-1][-1]],
    "ki67_sum_of_printed_total_columns": sum(q[2] for q in ki),
}
for label, v in [("pdl1", pdl), ("dog1", dog)]:
    t = np.array(v[:2]).T[:2]
    table[label+"_known_group_positive_negative"] = t.tolist()
    table[label+"_known_yates_p"] = float(chi2_contingency(t, correction=True).pvalue)


def RGB(b):
    return np.asarray(Image.open(io.BytesIO(b)).convert("RGB"), dtype=np.int16)


def waterfall(i, x0, x1, y0, y1, group_y, anchors, labels):
    a = RGB(z.read(f"word/media/image{i}.jpeg"))
    signal = a[y0:y1, x0:x1].mean(axis=(0, 2))
    spec = np.abs(np.fft.rfft(signal - signal.mean()))
    n = int(np.argmax(spec[1:])+1)
    x = np.rint(x0 + (np.arange(n)+0.5)*(x1-x0)/n).astype(int)
    proto = a[group_y, anchors].astype(float)

    def groups(dx, dy):
        c = a[group_y+dy, x+dx].astype(float)
        return ((c[:, None, :] - proto[None, :, :])**2).sum(axis=2).argmin(axis=1)

    g = groups(0, 0)
    for dx, dy in product((-1, 0, 1), (-2, 0, 2)):
        assert np.array_equal(groups(dx,dy), g)
    counts = dict(zip(labels, np.bincount(g, minlength=len(anchors)).tolist()))
    return a, x, g, {
        "size_px": list(a.shape[:2][::-1]), "spectral_crop_xyxy": [x0,y0,x1,y1],
        "number_of_columns_from_max_non_DC_frequency": n,
        "colors_y_and_x_proto": [group_y, anchors], "sample_type_counts": counts,
        "sampling_coordinate_perturbations_checked": 9,
    }


full, x2, g2, f2 = waterfall(2, 72, 744, 290, 975, 230, [100,560,573,620],
                            ["only_KIT", "only_PDGFRA", "both", "WT"])
part, x4, g4, f4 = waterfall(4, 78, 863, 170, 1090, 154, [84,200,601,700],
                            ["both", "only_KIT", "only_PDGFRA", "WT"])
assert f2["sample_type_counts"] == dict(only_KIT=95,only_PDGFRA=10,both=2,WT=35)
assert f4["sample_type_counts"] == dict(both=2,only_KIT=39,only_PDGFRA=3,WT=20)


def get_cells(dx, dy, threshold):
    span = np.ptp(part[:, x4+dx], axis=2)
    bands = [v for k,q in groupby(range(170,1091),lambda y:(span[y]>threshold).any())
             if (v:=list(q)) and k]
    y = np.array([(q[0]+q[-1])//2 for q in bands])
    return span[y+dy] > threshold, y


mat,y = get_cells(0,0,66)
assert mat.shape == (33,64)
for dx,dy,threshold in product((-1,0,1),(-2,0,2),(55,66,75)):
    assert np.array_equal(get_cells(dx,dy,threshold)[0], mat)
out_n = int(mat.any(axis=0).sum())
assert out_n == 64
f4.update({"colored_rows_band_centers_y": y.tolist(), "rgb_range_threshold": 66,
           "stability_variants":27, "columns_with_any_marked_cell":out_n})
printed_row_percents = [16,1,1] + [10,3,3,3,3,3,2,2] + [1]*17 + [16,3,1,1,1]
row_hits = mat.sum(axis=1)
f4["row_percent_labels_transcribed_count"] = len(printed_row_percents)
f4["row_labels_equal_rounded_142_denominator"] = int(np.sum(np.rint(100*row_hits/142)==printed_row_percents))
f4["row_labels_equal_rounded_64_denominator"] = int(np.sum(np.rint(100*row_hits/64)==printed_row_percents))
assert f4["row_labels_equal_rounded_142_denominator"] == 33


def exact_columns(weights, wt):
    # All 64 choose 20 allocations of WT labels to plotted columns, via a DP on weighted subsets.
    k_w = int(wt.sum()); n = int(len(weights)); obs = int(weights[wt].sum())
    total = int(weights.sum()); dp = {(0,0):1}
    for w in weights:
        ndp = dp.copy()
        for (k,s),c in dp.items():
            if k < k_w:
                key = (k+1, s+int(w))
                ndp[key] = ndp.get(key,0)+c
        dp = ndp
    divisor = math.comb(n,k_w)
    assert sum(c for (k,s),c in dp.items() if k==k_w)==divisor
    tail = sum(c for (k,s),c in dp.items() if k==k_w and abs(n*s-k_w*total)>=abs(n*obs-k_w*total))
    return {"two_sided_p":tail/divisor,"extreme_label_allocations":tail,"all_label_allocations":divisor}


series = {}
wt = g4 == 3
for key,index,lo,hi in [("positive",0,3,28),("negative",1,28,33),("HPD",2,0,3)]:
    start = [i for i,q in enumerate(rows) if q[0].startswith("Mutation frequency of")][index]
    pp = [float(c.strip("%")) for c in rows[start+1][1:4]]
    p_orig = float(rows[start][-1])
    nrows = hi-lo
    bb = mat[lo:hi]
    w = bb.sum(axis=0)
    cellhits = [int(w[~wt].sum()),int(w[wt].sum())]
    cellsizes = [int((~wt).sum())*nrows,int(wt.sum())*nrows]
    rates = [100*a/b for a,b in zip(cellhits,cellsizes)] + [100*sum(cellhits)/sum(cellsizes)]
    assert [round(a,2) for a in rates] == pp
    t = [[a,b-a] for a,b in zip(cellhits,cellsizes)]
    p = float(chi2_contingency(t,correction=False).pvalue)
    assert round(p,3) == p_orig
    unions = [int((w[~wt]>0).sum()),int((w[wt]>0).sum())]
    ng = [int((~wt).sum()),int(wt.sum())]
    series[key] = {
        "plotted_rows":nrows, "cell_hits_mutant_wt":cellhits, "cell_denominator_mutant_wt":cellsizes,
        "all_cell_hits_denominator":[sum(cellhits),sum(cellsizes)],
        "printed_percent_mutant_wt_all":pp, "recomputed_percent_mutant_wt_all":rates,
        "uncorrected_cell_pearson_p":p, "printed_p":p_orig,
        "any_mark_column_hits_mutant_wt":unions, "column_denominator_mutant_wt":ng,
        "column_two_sided_fisher_p":float(fisher_exact([[a,b-a] for a,b in zip(unions,ng)]).pvalue),
        "column_weights_exact_label_permutation":exact_columns(w,wt),
    }


guh = html.fromstring(raw["gu-abs.html"]).text_content()
for phrase in ["6例为外显子11和17双突变","2例为外显子11和13双突变","1例为外显子9和13双突变"]:
    assert phrase in guh
gu_pdf = fitz.open(stream=raw["gu-1.pdf"],filetype="pdf")
assert len(gu_pdf)==8
if args.review_dir:
    args.review_dir.mkdir(parents=True, exist_ok=True)
    for page in [4,5,6]:
        gu_pdf[page-1].get_pixmap(matrix=fitz.Matrix(2,2)).save(args.review_dir/f"gu-pdf-{page}.png")
gfig4 = RGB(raw["gu-fig4.png"])
assert gfig4.shape[:2]==(333,721)
# Centers of visually identified step lines on the published grid, including two multi-event drops.
coords = [[203,224,310,313,352,368,417,424,468],
          [177,188,245,245,266,274,274,309,399],[193,213,269]]
rr,gg,bb = gfig4.transpose(2,0,1)
masks = [(rr-gg>55)&(rr-bb>60),gfig4.max(axis=2)<58,(bb-rr>45)&(gg-rr>20)]
for vv,mm in zip(coords, masks):
    span = [int(mm[24:262,x-1:x+2].any(axis=1).sum()) for x in vv]
    assert min(span)>=19


def logrank(a,b):
    O=V=0.0
    for t in sorted(set(a+b)):
        n1=sum(x>=t for x in a)
        n2=sum(x>=t for x in b)
        n=n1+n2
        d1=a.count(t)
        d=d1+b.count(t)
        O+=d1-d*n1/n
        if n>1:
            V+=n1*n2*d*(n-d)/(n*n*(n-1))
    return float(chi2.sf(O*O/V,1))


a,b,c=coords
a_tie=a.copy()
a_tie[2]=b[-2]
presented=[0.0299,0.0111,0.2322]
recovered=[logrank(a_tie,b),logrank(a_tie,c),logrank(b,c)]
assert [round(t,4) for t in recovered]==presented
gu = {"double_exon_pair_order":[[11,17],[11,13],[9,13]],
      "results_and_web_abstract_hand_transcription":[6,2,1],
      "discussion_printed_group_hand_transcription":[6,3,0],
      "manual_pdf_pages_printed":[260,262],
      "fig3_pathology_boxes_xyxy":[[24,25,340,221],[24,223,340,420]],
      "fig3_pathology_labels_printed":["2011 primary, HE x100","2017 recurrence, HE x100"],
      "fig4_n_step_multiplicity":[len(a),len(b),len(c)],
      "fig4_curve_step_approx_pixel_x_colors_red_black_blue":coords,
      "pair_logrank_p_tie_at_adjacent_pixel_steps":recovered,
      "contrast_without_tie_red_vs_black_p":logrank(a,b),
      "pair_logrank_p_printed":presented}
liu = fitz.open(stream=raw["liu.pdf"],filetype="pdf")
lt = re.sub(r"\s+"," "," ".join(p.get_text() for p in liu[:5]))
assert all(lit in lt for lit in ["2,570 consecutive", "2,168 resected", "1,441 had",
                                  "1,129 (43.9%) patients", "1,441 (66.5%)"])
res = {"li_supplement_fig2":f2,"li_supplement_fig4":f4,"li_supplement_fig4_vs_table1":series,
       "li_clinicopathology":table,"gu":gu,
       "liu_independent_cohort_comparison":{"consecutive":2570,"resected":2168,
                 "complete_followup":1441,"complete_pct_over_all":100*1441/2570,
                 "complete_pct_over_resected":100*1441/2168}}
args.out.write_text(json.dumps(res,ensure_ascii=False,sort_keys=True,indent=2)+"\n")
