#!/usr/bin/env python3
"""Reproduce R78 from public frozen sources, returning aggregate-only JSON.

Python 3.10+, numpy, scipy, openpyxl, Pillow, PyMuPDF.
Default downloads the three publisher originals. Use --source-dir for local copies.
Target paragraph/table values are transcribed against the rendered official PDF and
PMC HTML; the PDF text layer is unsuitable for machine extraction. Curves are
read from the frozen embedded figures rather than from that text layer.
"""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import json
import math
from pathlib import Path
import random
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

import fitz
import numpy as np
import openpyxl
from PIL import Image
from scipy.stats import chi2_contingency, fisher_exact, mannwhitneyu, norm


def sha(data):
    return hashlib.sha256(data).hexdigest()


def get_file(spec, src):
    if src is not None:
        data = (src / spec["name"]).read_bytes()
    else:
        for url in [spec["url"], spec.get("mirror")]:
            if url is None:
                continue
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
                with urllib.request.urlopen(req, timeout=65) as response:
                    data = response.read(spec["bytes"] + 1)
                if len(data) == spec["bytes"] and sha(data) == spec["sha256"]:
                    break
                err = ValueError(f"Publisher response changed: {url}")
            except OSError as exc:
                err = exc
        else:
            raise err
    assert (len(data), sha(data)) == (spec["bytes"], spec["sha256"])
    return data


def primary_aggregate(xml, zdata, spec):
    t = " ".join(" ".join(ET.fromstring(xml).itertext()).split())
    for phrase in ("397 Ta, 135 T1, 3 CIS", "for 511 patients stratified by transcriptomic class"):
        assert phrase in t, phrase
    with zipfile.ZipFile(io.BytesIO(zdata)) as zh:
        xx = zh.read(spec["member"])
    assert (len(xx), sha(xx)) == (spec["member_bytes"], spec["member_sha256"])
    wb = openpyxl.load_workbook(io.BytesIO(xx), read_only=True, data_only=True)
    try:
        sht = wb["Figure 1"]
        cols = next(sht.iter_rows(min_row=2, max_row=2, min_col=2, max_col=14, values_only=True))
        assert [cols[i] for i in [0,5,11,12]] == [
            "Tumor stage", "EORTC risk", "Recurrence (60 months FU)", "RFS months (60 months FU)"]
        rows = list(sht.iter_rows(min_row=3, max_row=537, min_col=2, max_col=14, values_only=True))
        stage = Counter(str(r[0]).strip() for r in rows)
        eortc = Counter(str(r[5]).strip() for r in rows)
        assert len(rows) == 535 and sum(stage.values()) == sum(eortc.values()) == 535
        assert sorted(stage.values()) == [3, 135, 397] and eortc == {"Low": 324, "High": 211}
        paired = [(r[11], r[12]) for r in rows]
        assert all((a == "NA" and b == "NA") or (a in (0, 1) and isinstance(b, (int, float)) and 0 <= b <= 60)
                   for a, b in paired)
        ev = Counter(str(a) for a, b in paired)
        assert ev == {"1": 339, "0": 172, "NA": 24}
    finally:
        wb.close()
    return {"rna_rows": len(rows), "stage_cells": dict(stage), "eortc_cells": dict(eortc),
            "RFS_60m_status": dict(ev), "RFS_60m_complete": ev["0"] + ev["1"],
            "largest_public_RFS_month": max(b for a, b in paired if isinstance(b, (int, float)))}


def ffx(t):
    """Exact two-sided conditional test based on table probability, 2 x k."""
    margins = [x+y for x,y in zip(*t)]
    target = sum(t[1])
    at = math.prod(math.comb(m, x) for m,x in zip(margins,t[1]))
    total = 0
    def loop(prefix, left, i, mass):
        nonlocal total
        m = margins[i]
        if i == len(margins)-1:
            if 0 <= left <= m and mass * math.comb(m, left) <= at:
                total += mass * math.comb(m, left)
            return
        for z in range(max(0,left-sum(margins[i+1:])), min(m,left)+1):
            loop(prefix+[z], left-z, i+1, mass*math.comb(m,z))
    loop([], target, 0, 1)
    return total / math.comb(sum(margins),target)


def baseline(primary):
    table = {
        "T_stage_as_printed_CIS_Ta_T1": ([[3,135,397],[1,61,23]], "<.001"),
        "T_stage_as_primary_CIS_Ta_T1": ([[3,397,135],[1,61,23]], None),
        "sex_male_female": ([[414,121],[66,19]], ".541"),
        "ordinal_grade_PUNLMP_low_high": ([[0,320,215],[11,34,40]], ".881"),
        "ordinal_EORTC_low_intermediate_high": ([[324,0,211],[54,31,0]], ".003"),
    }
    assert sorted(primary["stage_cells"].values()) == [3,135,397]
    out = {}
    for k,(t,reported_p) in table.items():
        r = chi2_contingency(t, correction=False)
        d = {"counts": t, "printed_P": reported_p, "Pearson_Chi2": float(r.statistic),
             "Pearson_P": float(r.pvalue), "minimum_expected_cell": float(r.expected_freq.min())}
        if k.startswith("T_stage"):
            d["exact_conditional_two_sided_P"] = ffx(t)
        if k.startswith("sex"):
            d.update(Yates_P=float(chi2_contingency(t, correction=True).pvalue),
                     Fisher_two_sided_P=float(fisher_exact(t).pvalue))
        if k.startswith("ordinal"):
            arrays = [np.repeat(np.arange(len(v)),v) for v in t]
            d.update(Mann_Whitney_asymptotic_continuity_P=float(
                         mannwhitneyu(*arrays, method="asymptotic", use_continuity=True).pvalue),
                     Mann_Whitney_asymptotic_no_continuity_P=float(
                         mannwhitneyu(*arrays, method="asymptotic", use_continuity=False).pvalue))
        out[k] = d
    return out


def cox_envelope(n, events, hr, lo, hi):
    z = float(norm.ppf(0.975))
    pad = .005  # each displayed field has two decimal places; independent generous rounding
    widest = math.log((hi+pad)/(lo-pad))
    se_max = widest/(2*z)
    shortest_possible_side_best = min(math.log((hr+pad)/(lo-pad)),math.log((hi+pad)/(hr-pad)))
    def bounds(d):
        lower = 2 / math.sqrt(d)
        return {"D": d, "max_information": d/4, "min_model_based_SE": lower,
                "min_profile_half_log_distance": z*lower,
                "Wald_narrowest_at_printed_HR": [hr*math.exp(-z*lower), hr*math.exp(z*lower)],
                "rounded_print_fits_information_bound_Wald": se_max >= lower,
                "rounded_print_fits_information_bound_profile": shortest_possible_side_best >= z*lower}
    return {"n":n,"events":events, "HR":hr,"CI":[lo,hi],
            "Wald_SE_from_printed_CI_width": math.log(hi/lo)/(2*z),
            "Wald_SE_max_from_rounding": se_max,
            "min_D_for_rounded_CI_Wald": math.ceil(4/se_max**2),
            "profile_max_allowable_half_distances_with_rounding":
                [math.log((hr+pad)/(lo-pad)), math.log((hi+pad)/(hr-pad))],
            "min_D_for_rounded_CI_profile_conservative": math.ceil((2*z/shortest_possible_side_best)**2),
            "with_reported_events":bounds(events), "with_every_participant_an_event":bounds(n)}


def synthetic():
    """Illustrative unrelated synthetic continuous measurements and event ranks."""
    rng = random.Random(7801)
    n, dim, k, rep = 80, 256, 10, 64
    totals = [[],[]]
    for _ in range(rep):
        features = [[rng.random() for i in range(n)] for j in range(dim)]
        time = list(range(n))
        rng.shuffle(time)
        def choose(ii):
            avg = math.fsum(time[i] for i in ii)/len(ii)
            covariance = [math.fsum(x[i]*(avg-time[i]) for i in ii) for x in features]
            j = max(range(dim), key=lambda j: abs(covariance[j]))
            return (j, 1 if covariance[j] >= 0 else -1)
        def cvalue(js, ii):
            x,sgn = features[js[0]],js[1]
            return math.fsum((time[i]-time[j])*(x[i]-x[j])*sgn < 0
                             for a,i in enumerate(ii) for j in ii[a+1:]) / math.comb(len(ii),2)
        fixed = choose(tuple(range(n)))
        fv = [[],[]]
        for kk in range(k):
            train = tuple(i for i in range(n) if i%k != kk)
            test = tuple(i for i in range(n) if i%k == kk)
            fv[0].append(cvalue(fixed,test))
            fv[1].append(cvalue(choose(train),test))
        for a,b in zip(totals,fv):
            a.append(math.fsum(b)/k)
    return {"seed":7801,"replicates":rep,"independent_noise_features":dim,
            "unrelated_univariate_complete_event_ranks":n,"folds":k,
            "mean_C_fixed_outcome_selected_feature":math.fsum(totals[0])/rep,
            "mean_C_fold_train_only_feature_selection":math.fsum(totals[1])/rep}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source-dir",type=Path)
    a = ap.parse_args()
    manifest = json.loads((Path(__file__).with_name("sources.json")).read_text(encoding="utf-8"))
    src = manifest["files"]
    keys = ("target-pdf", "uromol-xml","uromol-source-zip")
    with ThreadPoolExecutor(3) as ex:
        pdf, xml, wb = ex.map(lambda k:get_file(src[k],a.source_dir),keys)
    p = primary_aggregate(xml,wb,src["uromol-source-zip"])
    rv = {"source_SHA256":{k:src[k]["sha256"] for k in keys}, "UROMOL_original":p,
          "Table_1":baseline(p),
          "Cox_external":cox_envelope(85,29,3.42,2.31,5.07),
          "Cox_development_control":cox_envelope(535,348,3.68,2.85,4.76),
          "figure_RFS":figures(pdf),
          "risk_set_start_visually_transcribed":{"Dong_Fig1E":[256,255],"Dong_Fig2D":[43,42],
                                                 "Dong_Fig2D_at_month_60":[21,13],
                                                 "Dong_Fig3A":[308,203],"Dong_Fig3B":[54,31]},
          "synthetic_fold_control":synthetic()}
    print(json.dumps(rv,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False))

# Figures 1 and 2 are embedded rasters, not digitized participant data.
# Coordinates are zero-based, in native pixels, with y down. Y anchors are near
# the 1.00 and 0.00 ticks, not the plot frame (the frame has padding).
def figures(pdf):
    cfg = {
        "Dong_Fig1E_UROMOL": (257, "36e7b76b44796c93d543c670c77763a92a254b40da10b63cad3b11999332ba69",
                            (3973,2007), 3267, 1106.0, 1588.0, (1320,1395), (1505,1570), [.728,.352]),
        "Dong_Fig2D_China": (214, "1c889afd21b8bc08d3f58fc2edddda5652d7630e6f30b1b3137c12f423479c0a",
                           (3610,2740), 3146, 1499.5, 2126.5, (1575,1690), (1750,1870), [.694,.386]),
    }
    fs = {}
    with fitz.open(stream=pdf, filetype="pdf") as doc:
        assert len(doc) == 9
        for name,(xref,h,dim,x,y_1,y_0,green,red,printed) in cfg.items():
            bytes_data = doc.extract_image(xref)["image"]
            assert sha(bytes_data) == h
            im = Image.open(io.BytesIO(bytes_data)).convert("RGB")
            assert im.size == dim
            out = {"figure_image_sha256":h, "image_xref":xref,
                   "month":60, "x_month_60":x, "y_tick_0":y_0,"y_tick_1":y_1,
                   "x_windows_offsets_used":[[-24,25],[-9,10],[0,25],[-24,-5],[5,25]],
                   "extra_y_pixel_pad_for_ticks_and_trace":5}
            for i,(r,group) in enumerate([(green,"low_risk"),(red,"high_risk")]):
                seen_y = set()
                for l,u in out["x_windows_offsets_used"]:
                    R,G,B = np.asarray(im.crop((x+l,r[0],x+u,r[1])),dtype=np.int16).transpose(2,0,1)
                    dye = (G-R)+.8*(228-G) if i==0 else (R-G)+.8*(147-G)
                    score = np.median(dye,axis=1)
                    candidates = np.flatnonzero(score >= max((105.,175.)[i], .8*score.max()))+r[0]
                    assert len(candidates) >= 2
                    seen_y.update(candidates.tolist())
                y = sorted(seen_y)
                central = (y_0-np.median(y))/(y_0-y_1)
                edge = [(z0-zt)/(z0-z1) for z0 in [y_0-5,y_0+5]
                        for z1 in [y_1-5,y_1+5] for zt in [y[0]-5,y[-1]+5]]
                b = [round(float(min(edge)),6),round(float(max(edge)),6)]
                assert printed[i] < b[0] or printed[i] > b[1]
                out[group] = {"printed_prose":printed[i],"image_central_estimate":float(round(central,6)),
                              "image_envelope":b,"candidate_dark_trace_y_extrema":[y[0],y[-1]],
                              "search_window_y":list(r)}
            fs[name] = out
    return fs



if __name__ == "__main__":
    main()
