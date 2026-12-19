#!/usr/bin/env python3
"""Reproduce source-cohort counts, Cox table checks, and published figure geometry."""
import argparse
from collections import Counter
import hashlib
import io
import json
import math
from pathlib import Path
import re
from statistics import NormalDist
import subprocess
import urllib.request
from xml.etree import ElementTree

import fitz
import numpy as np
from openpyxl import load_workbook
from scipy.ndimage import find_objects, label
from scipy.stats import mannwhitneyu


HERE = Path(__file__).resolve().parent
Z975 = NormalDist().inv_cdf(.975)


def retrieve(spec, source_dir):
    if source_dir:
        data = (source_dir / spec["filename"]).read_bytes()
    else:
        if spec["url"].startswith("https://ars.els-cdn.com/"):
            data = subprocess.check_output(["curl", "--fail", "--silent", "--show-error", "--location", "--max-time", "100", spec["url"]])
        else:
            with urllib.request.urlopen(spec["url"], timeout=100) as response:
                data = response.read()
    assert hashlib.sha256(data).hexdigest() == spec["sha256"], spec["filename"]
    return data


def book(data):
    return load_workbook(io.BytesIO(data), read_only=True, data_only=True)


def narrow_text(root):
    return " ".join(" ".join("".join(p.itertext()).split()) for p in root.findall(".//p"))


def ci_values(s):
    return re.fullmatch(r"\s*([\d.]+) \(([\d.]+) to ([\d.]+)\)\s*", s).groups()


def rounding(s):
    v = float(s)
    digits = len(s.split(".")[1]) if "." in s else 0
    # Two decimals is the table's usual format. Retain extra conservatism when
    # decimal precision is printed lower, except HR=1 which has explicit CI decimals.
    gap = .5 * 10**(-digits if digits else -2)
    return (v - gap, v + gap)


def wald_audit(s, p):
    hs, ls, us = ci_values(s)
    h, lo, hi = map(float, (hs, ls, us))
    hr_r, lo_r, hi_r = map(rounding, (hs, ls, us))
    p_decimals = len(str(p).split(".")[-1])
    p_rad = .5 * 10**(-p_decimals)
    se = math.log(hi / lo) / (2 * Z975)
    p0 = math.erfc(abs(math.log(h)) / (math.sqrt(2) * se))
    min_abs = 0 if hr_r[0] <= 1 <= hr_r[1] else min(abs(math.log(t)) for t in hr_r)
    max_abs = max(abs(math.log(t)) for t in hr_r)
    max_se = math.log(hi_r[1] / lo_r[0]) / (2 * Z975)
    min_se = math.log(hi_r[0] / lo_r[1]) / (2 * Z975)
    p_min = math.erfc(max_abs / (math.sqrt(2) * min_se)) if min_se > 0 else 0.0
    p_max = math.erfc(min_abs / (math.sqrt(2) * max_se))
    return {
        "printed_hr": h, "printed_ci": [lo, hi], "printed_p": p,
        "hr_outside_ci_even_after_rounding": hr_r[0] > hi_r[1] or hr_r[1] < lo_r[0],
        "interval_contains_null": lo <= 1 <= hi,
        "p_below_0_05": p < .05,
        "interval_and_p_disagree_at_0_05": (lo <= 1 <= hi) == (p < .05),
        "wald_p_using_printed_width_and_hr": p0,
        "wald_p_range_allowing_input_rounding": [p_min, p_max],
        "published_p_in_wald_width_bound": not (p + p_rad < p_min or p - p_rad > p_max)
    }


def main_cox(data, clinical):
    s = book(data)["2."]
    rows = list(s.values)
    sections = {}
    for i, row in enumerate(rows[2:], start=3):
        name = str(row[0]).strip()
        for typ, idx in (("univariate", 2), ("multivariate", 4)):
            if not isinstance(row[idx], str) or not isinstance(row[idx+1], (float, int)):
                continue
            sections.setdefault(typ, []).append({"row": i, "variable": name, **wald_audit(row[idx], row[idx+1])})
    mv = sections["multivariate"]
    assert len(mv) == 8 and len(sections["univariate"]) == 13
    assert [r["variable"] for r in mv if r["hr_outside_ci_even_after_rounding"]] == ["Pathological_stage"]
    assert sum(r["interval_and_p_disagree_at_0_05"] for r in mv) == 6
    pr = next(r for r in sections["univariate"] if r["variable"] == "PRKDC amplification")
    assert pr["published_p_in_wald_width_bound"]
    f = book(clinical)["1. Clinical information"]
    count_stage = [f[f"D{row}"].value for row in range(27, 31)]
    assert count_stage == [8, 18, 25, 43]
    count_stage_ajcc = [f[f"D{row}"].value for row in range(41, 45)]
    assert count_stage_ajcc == [15, 36, 29, 1]
    assert "n = 81" in f["D3"].value
    assert [f[f"B{row}"].value for row in (5, 6)] == ["13 (58)", "30 (42)"]
    return {
        "table_s2_sheet_2": sections,
        "baseline_table_s1": {
            "acral_pt_rows_D27_D30": count_stage,
            "acral_pt_sum": sum(count_stage), "acral_group_header_n": 81,
            "acral_ajcc_rows_D41_D44": count_stage_ajcc,
            "acral_ajcc_sum_control": sum(count_stage_ajcc),
            "nevus_gender_rounded_count_percentages": [round(100*13/43), round(100*30/43)]
        }
    }


def pix(doc, page, xref, shape):
    assert xref in [x[0] for x in doc[page].get_images()]
    pm = fitz.Pixmap(doc, xref)
    assert (pm.height, pm.width, pm.n) == (*shape, 3)
    return np.frombuffer(pm.samples, dtype=np.uint8).reshape(pm.height, pm.width, 3)


def markers(raw):
    doc = fitz.open(stream=raw, filetype="pdf")
    f2 = pix(doc, 5, 140, (2278, 1950))
    # Fig 2f linear axis, 6 integer-reference tick strokes. Bottom is y=866.
    dark = f2[868:875,1280:1760,:].max(axis=2)<120
    active, _ = label(dark.sum(axis=0)>=4)
    axis = [float(1280+(s[0].start+s[0].stop-1)/2) for s in find_objects(active)]
    assert len(axis) == 6
    slope, start = np.polyfit(np.arange(6), axis, 1)
    f = f2[835:850,1360:1670,:].max(axis=2)
    dot = np.flatnonzero((f < 25).sum(axis=0)>=4)+1360
    assert 10 <= len(dot) <= 16
    vals = {}
    for t in (90, 120, 180):
        xx = np.flatnonzero((f2[841:844,1360:1670,:].max(axis=2)<t).any(axis=0))+1360
        assert 200 < len(xx) < 270
        vals[str(t)] = [float((min(xx)-start)/slope), float((max(xx)-start)/slope)]
    point = float((float(np.mean(dot))-start)/slope)
    assert 1.87 < point < 1.92
    assert all(.96 < v[0] < 1.02 and 3.58 < v[1] < 3.66 for v in vals.values())

    f7 = pix(doc, 20, 451, (2429, 1950))
    # Figure 7a 27 equal-width columns calibrated on the color row.
    xs = [round(255+23.91*i) for i in range(27)]
    def rgb(row, col, radius=2):
        x = f7[row-radius:row+radius+1,col-radius:col+radius+1,:].reshape(-1,3).astype(float)
        return np.median(x, axis=0)
    def swatches(row, m):
        return {tag:rgb(row, col, 1) for tag,col in m.items()}
    rows = (
        (27, {"R": 903, "NR": 1038}),
        (51, {"CR": 903,"PR": 973,"PD": 1040,"SD": 1110}),
        (173, {"AM": 903,"CM": 968,"MM": 1033,"uveal": 1098})
    )
    counts, series = [], []
    max_dist = 0.
    for y, legend in rows:
        colors = swatches(y, legend)
        labs = []
        for x in xs:
            dist = {key:float(np.linalg.norm(rgb(y,x)-p)) for key,p in colors.items()}
            v, z = sorted(dist, key=dist.get)[:2]
            assert dist[v] < 45 and dist[z]-dist[v] > 15, (y, dist)
            max_dist = max(max_dist, dist[v])
            labs.append(v)
        series.append(labs)
        counts.append(dict(Counter(labs)))
    assert counts == [{"R":15,"NR":12},{"CR":4,"PR":11,"PD":5,"SD":7},{"AM":18,"CM":6,"MM":2,"uveal":1}]
    paired = sum((a=="R")== (b in ("CR","PR")) for a,b in zip(series[0],series[1]))
    assert paired == 27
    return {
        "figure_2f_PRKDC_approx": {"x_axis_tick_columns": axis,
            "hr_point": point, "CI_x_digitized_by_gray_threshold": vals},
        "figure_7a_aggregates": {"response": counts[0], "RECIST": counts[1],
            "histology": counts[2], "response_RECIST_group_mapping_count": paired,
            "largest_rgb_distance_to_corresponding_legend": max_dist}
    }


def harel(data):
    w = book(data)
    raw_clin = {a[0]:(a[1], a[6], a[12]) for a in list(w["S1A"].values)[2:] if a[0]}
    def key(s):
        m = re.fullmatch(r"(PD1|TIL)[ _]([0-9]+)", str(s))
        return (m[1], int(m[2])) if m else None
    clin = {key(k):v for k,v in raw_clin.items()}
    assert None not in clin and len(clin) == len(raw_clin)
    counts = {(str(a),str(b)):n for (a,b),n in Counter((r[0],r[1]) for r in clin.values()).items()}
    assert len(clin) == 116
    assert {str(k):c for k,c in Counter(v[0] for v in clin.values()).items()} == {"TIL":42, "a-PD1":74}
    it = iter(w["S1B"].values)
    next(it)
    hd = next(it)
    ci = [i for i,s in enumerate(hd) if key(s) in clin]
    exact = sum(s in raw_clin for s in hd)
    assert exact == 85
    gn = [i for i,s in enumerate(hd) if str(s).strip().lower() == "t: gene names"]
    assert len(set(hd[i] for i in ci)) == 116 and len(gn) == 1
    k = gn[0]
    target = [r for r in it if "PRKDC" in str(r[k]).split(";")]
    assert len(target) == 1
    r = target[0]
    raw_values = {key(hd[i]):r[i] for i in ci}
    processing_controls = {}
    for table, therapy, expected_n in (("S1C", "TIL", 42), ("S1D", "a-PD1", 67)):
        tt = iter(w[table].values)
        next(tt)
        cols = next(tt)
        gene_ix, = (i for i,v in enumerate(cols) if "gene name" in str(v).lower())
        row, = (z for z in tt if "PRKDC" in str(z[gene_ix]).split(";"))
        indices = {key(v):i for i,v in enumerate(cols) if key(v) in clin}
        assert len(indices) == expected_n and all(clin[i][0] == therapy for i in indices)
        matches = sum(raw_values[v] == row[i] for v,i in indices.items())
        assert matches == expected_n
        processing_controls[table] = {"therapy":therapy,"linked_n":expected_n,
                                      "exact_match_to_S1B_PRKDC_value":matches}
    analyses = []
    for ss in ("all", "a-PD1", "TIL", "a-PD1 pretreatment"):
        for sd in ("nr", "exclude"):
            values = [[],[]]
            missing = 0
            for i in ci:
                arm, resp, timing = clin[key(hd[i])]
                if (ss != "all" and arm != ss.split()[0]) or (sd == "exclude" and resp == "SD") or (ss.endswith("pretreatment") and timing is not None):
                    continue
                if not isinstance(r[i],(float,int)) or not math.isfinite(r[i]):
                    missing += 1
                    continue
                assert resp in ("CR", "PR", "PD", "SD")
                values[0 if resp in ("CR","PR") else 1].append(r[i])
            u = mannwhitneyu(*values, alternative="two-sided", method="asymptotic")
            nr, nn = map(len, values)
            analyses.append({"therapy": ss,"SD_grouping":sd,"R_n":nr,"NR_n":nn,"missing":missing,
                "U_R":float(u.statistic), "wilcoxon_rank_sum_p":float(u.pvalue),
                "median_R_NR": [float(np.median(t)) for t in values]})
    return {"S1A_S1B_exact_string_matches":exact,"S1A_S1B_space_underscore_normalized_matches":len(ci),
            "table_S1A_therapy_response_counts": {f"{a}/{b}":n for (a,b),n in counts.items()},
            "S1B_PRKDC_complete_pair_rank_sum": analyses,
            "published_processed_table_value_controls": processing_controls}


def main():
    flags = argparse.ArgumentParser(description=__doc__)
    flags.add_argument("--source-dir", type=Path)
    arg = flags.parse_args()
    sources = json.loads((HERE/"sources.json").read_text())
    data = {k: retrieve(v, arg.source_dir) for k,v in sources["files"].items()}
    original = ElementTree.fromstring(data["article_jats"])
    supplement = ElementTree.fromstring(data["correction_jats"])
    assert "18 AMs, 6 CMs, 2 MMs" in narrow_text(original)
    main_fig = next(x for x in original.findall(".//fig") if x.get("id")=="Fig7")
    f7 = "".join(main_fig.find("caption").itertext())
    assert re.search(r"Harel.*116.*Beck.*185", f7)
    err = narrow_text(supplement)
    assert all(phrase in err for phrase in ["Fig. 4m","Supplementary Fig. S2h","Fig. 5k"])
    b = sources["beck_published_population_transcription"]
    nn, common, qc = map(b.get, ("assembled_samples","incorporated_harel_samples","retained_after_qc"))
    assert common == sum(b["harels_therapy_counts"].values())
    assert nn == sum(b["beck_all_therapy_counts"].values())
    output = {
        "cox_and_baseline_tables": main_cox(data["table_s2"],data["table_s1"]),
        "main_figure_native_pixel_aggregates": markers(data["article_pdf"]),
        "published_external_reference_cohort_flow": {
            "harel_and_beck_as_published_sample_overlap": common,
            "overlap_fraction_of_beck_assembly": common/nn,
            "beck_new_samples":nn-common,
            "beck_new_therapy_split": {therapy:n-b["harels_therapy_counts"].get(therapy, 0)
                for therapy,n in b["beck_all_therapy_counts"].items()},
            "beck_PD1_share_from_harel": b["harels_therapy_counts"]["anti-PD-1"]/b["beck_all_therapy_counts"]["anti-PD-1"],
            "harel_overlap_bound_if_all_qc_removals_were_harel": common-(nn-qc),
            "beck_retained_total": qc,
            "harel_116_therapy_split":b["harels_therapy_counts"],
            "beck_185_therapy_split":b["beck_all_therapy_counts"]
        },
        "harel_original_clinical_and_protein_workbook": harel(data["harels_publisher_table_s1"]),
        "documented_2025_correction_outside_audit": ["Fig. 4m", "Fig. 5k", "Fig. S2h"]
    }
    print(json.dumps(output, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
