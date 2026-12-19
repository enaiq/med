#!/usr/bin/env python3
"""Published aggregates and the Fig. 4 native raster. No individual data."""
import argparse
import hashlib
import io
import itertools
import json
import math
import urllib.request
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import stats

# Table 1 and Table 2, independently transcribed from the journal.
COHORTS = {"train": {"positive": 78, "negative": 247},
           "validation": {"positive": 21, "negative": 60}}
MODELS = {
    "train": {"HRT2": ["77.50", "77.08", .792, .733, .851],
              "SRT2": ["87.80", "88.45", .897, .852, .943]},
    "validation": {"HRT2": ["68.18", "80.67", .759, .649, .870],
                   "SRT2": ["86.40", "89.20", .899, .819, .980]},
}
DELONG_P = {"train": .006, "validation": .045}
# Negative group's n/mean/SD, positive group's n/mean/SD, printed statistic
CONTINUOUS = {
    "train_CA125": ((247,35.71,27.65),(78,88.86,26.13),14.990),
    "validation_CA125": ((60,36.21,21.89),(21,92.35,30.87),14.920),
    "validation_age": ((60,54.88,10.01),(21,56.21,6.24),.708),
}
CATEGORIES = {
    "train_grade": ([[230,17],[51,27]],38.950),
    "validation_grade": ([[51,9],[13,8]],5.000),
    "train_deep_myometrial_invasion": ([[210,37],[22,56]],93.680),
    "validation_deep_myometrial_invasion": ([[48,12],[6,15]],18.510),
}
# x at FPR 0,1; y at TPR 0,1; exclude lower-right legend rectangle.
PANELS = {"train": (101,411,333,41,252,230),
          "validation": (581,899,333,34,759,242)}

def read_source(rec, root):
    if root:
        data = (root / rec["name"]).read_bytes()
    else:
        req = urllib.request.Request(rec["url"], headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=45) as reply:
            data = reply.read()
    actual = hashlib.sha256(data).hexdigest()
    if len(data) != rec["bytes"] or actual != rec["sha256"]:
        raise SystemExit(f"{rec['id']} source differs: {len(data)} {actual}")
    return data

def rounding_target(txt, digits):
    target=Decimal(txt).quantize(Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP)
    return Fraction(target), Fraction(1,2*10**digits)

def numerators(n, txt, digits):
    t, err = rounding_target(txt,digits)
    # Include ties at both ends (conservative, even if one tie rule would discard).
    lo, hi = max(0,math.ceil((t-err)*n/100)), min(n,math.floor((t+err)*n/100))
    return list(range(lo,hi+1))

def first_candidate(txt,digits,max_n):
    for n in range(1,max_n+1):
        vals=numerators(n,txt,digits)
        if vals:
            return [n,vals[0]]
    raise ValueError((txt,digits,max_n))

def pair_check(split, model, digits):
    p, q = COHORTS[split].values()
    se, sp = MODELS[split][model][:2]
    have_se = first_candidate(se,digits,1000)
    have_sp = first_candidate(sp,digits,1000)
    inverse_eligible = [n for n in range(1,p+q) if numerators(n,se,digits) and numerators(p+q-n,sp,digits)]
    return {"printed_percent_sensitivity_specificity": [se,sp],
            "known_positive_negative_denominator": [p,q],
            "known_positive_numerators": numerators(p,se,digits),
            "known_negative_numerators": numerators(q,sp,digits),
            "min_positive_n_and_hits": have_se,
            "min_negative_n_and_hits": have_sp,
            "min_total_denominator_for_any_split": have_se[0]+have_sp[0],
            "positive_n_candidates_at_fixed_total": inverse_eligible,
            "nearest_fraction_at_known_n": [round(100*round(float(se)*p/100)/p,6),
                                            round(100*round(float(sp)*q/100)/q,6)],
           }

def candidate_t(n0,m0,s0,n1,m1,s1):
    d = abs(m0-m1)
    sp = math.sqrt(((n0-1)*s0*s0+(n1-1)*s1*s1)/(n0+n1-2))
    return (d/(sp*math.sqrt(1/n0+1/n1)), d/math.sqrt(s0*s0/n0+s1*s1/n1))

def summarize_continuous(cell):
    (n0,m0,s0),(n1,m1,s1),printed=cell
    corners=[candidate_t(n0,m0+a,s0+b,n1,m1+c,s1+d)
             for a,b,c,d in itertools.product((-.005,.005),repeat=4)]
    t = candidate_t(n0,m0,s0,n1,m1,s1)
    bounds = [[min(x[j] for x in corners),max(x[j] for x in corners)] for j in (0,1)]
    return {"negative_n_mean_sd": [n0,m0,s0], "positive_n_mean_sd": [n1,m1,s1],
            "printed_statistic": printed,
            "t_pooled_welch": t,
            "t_bounds_from_printing_mean_and_sd": bounds,
            "mann_whitney_standardized_z_upper_bound": math.sqrt(n0+n1-1),
            "distance_from_raw_mann_whitney_half_step": abs(printed-round(2*printed)/2)}

def chisq(tab, printed):
    test = stats.chi2_contingency(tab, correction=False)
    return {"counts": tab, "printed_stat": printed, "pearson": float(test.statistic), "p": float(test.pvalue)}

def xy_indices(rgb, panel, color):
    x0,x1,y0,y1,lx,ly=panel
    R,G,B=rgb.transpose(2,0,1)
    if color=="blue":
        mask=(B-R>=16)&(B-G>=8)&(R<130)&(B<195)
    else:
        mask=(G-R>=12)&(G-B>=12)&(R<160)&(G<195)
    Y,X=np.ogrid[:rgb.shape[0],:rgb.shape[1]]
    mask&=(X>=x0-1)&(X<=x1+1)&(Y>=y1-2)&(Y<=y0+2)&~((X>=lx)&(Y>=ly))
    return np.where(mask)

def norm_intervals(points, at_zero, at_one, d):
    # The same tolerance is allowed independently at the colored pixel and
    # each axis end; extrema over corners cover this interval under monotonicity.
    z = np.array([((points+p)-(at_zero+a))/((at_one+b)-(at_zero+a))
                  for p,a,b in itertools.product((-d,d),repeat=3)])
    return np.column_stack([np.clip(z.min(axis=0),0,1),np.clip(z.max(axis=0),0,1)])

def exact_auc_bounds(rgb, panel, color, d):
    x0,x1,y0,y1,_,_ = panel
    y,x=xy_indices(rgb,panel,color)
    xx=norm_intervals(x,x0,x1,d)
    yy=norm_intervals(y,y0,y1,d)
    # Between adjacent breakpoints, both constraints are constant.
    cuts=np.unique(np.r_[0.,1.,xx[:,0],xx[:,1]])
    los,his=[],[]
    for g in (cuts[1:]+cuts[:-1])/2:
        lo=np.max(yy[xx[:,1]<=g,0],initial=0)
        hi=np.min(yy[xx[:,0]>=g,1],initial=1)
        if lo > hi + 1e-12:
            raise ValueError(f"Infeasible raster envelope: {color}, d={d}, x={g}")
        los.append(lo); his.append(hi)
    low=float(np.dot(np.diff(cuts),los))
    high=float(np.dot(np.diff(cuts),his))
    return {"color_pixels": len(x), "lower": low, "upper":high, "midpoint":(low+high)/2}

def plateau_control(rgb):
    p = PANELS["validation"]
    y,x=xy_indices(rgb,p,"blue")
    # Five visually horizontal windows spaced along the native curve.
    rows=[]
    for a,b,y_guess in [(645,665,129),(678,698,115.5),(724,754,88.5),
                        (768,788,74.5),(800,835,47.5)]:
        ys=y[(x>=a)&(x<=b)&(abs(y-y_guess)<=4)]
        y_mid=float(np.median(ys))
        assert len(ys) > 10
        # Preserve the entire native stripe rather than only its centroid.
        m=norm_intervals(np.array([ys.min(),ys.max()]),p[2],p[3],2)
        lo,hi=float(m[:,0].min()),float(m[:,1].max())
        possible=[k for k in range(22+1) if lo<=k/22<=hi]
        rows.append({"x_range": [a,b], "rows_min_max": [int(ys.min()),int(ys.max())],
                     "median_y": y_mid,"tpr_bounds": [lo,hi],"k_over_22":possible,
                     "k_over_21":[k for k in range(21+1) if lo<=k/21<=hi]})
    return {"plateaus": rows,
            "candidate_positive_denominators_one_to_81": [
                 n for n in range(1,82) if all(any(r["tpr_bounds"][0]<=k/n<=r["tpr_bounds"][1]
                                                    for k in range(n+1)) for r in rows)
             ]}

def check_pdf(data):
    import fitz
    with fitz.open(stream=data,filetype="pdf") as doc:
        text=" ".join(doc[3].get_text().replace("\xa0"," ").split())
        terms = ["14.990","14.920","0.708","0.759","0.899","68.18%","80.67%",
                 "86.40%","89.20%","0.045","0.006","Tab. 1","Tab. 2"]
        hits = {s:s in text for s in terms}
        assert all(hits.values()),hits
        return {"n_pages":len(doc),"tab1_tab2_fig4_pdf_index":3,"journal_page":86,"printed_value_locators":hits}

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--source-dir",type=Path)
    args=parser.parse_args()
    manifest=json.loads(Path(__file__).with_name("sources.json").read_text(encoding="utf-8"))
    raw={}
    for rec in manifest["files"]:
        if rec["id"]=="html":
            continue
        raw[rec["id"]]=read_source(rec,args.source_dir)
        if "dimensions" in rec:
            assert list(Image.open(io.BytesIO(raw[rec["id"]])).size)==rec["dimensions"]
    rgb=np.asarray(Image.open(io.BytesIO(raw["fig4"])).convert("RGB"),dtype=np.int16)
    areas={p:{k:{str(d):exact_auc_bounds(rgb,c,k,d) for d in (1,2,3,4)}
              for k in ("blue","green")} for p,c in PANELS.items()}
    mapping={}
    for p in PANELS:
        for k,lab in (("blue","SRT2"),("green","HRT2")):
            b=areas[p][k]["2"]
            mapping[p+"_"+k]={"legend":lab,
                "tables_auc_with_display_precision_inside_envelope":[
                m for m, (_,_,a,_,_) in MODELS[p].items() if b["lower"]-.0005 <= a <= b["upper"]+.0005]}
    checks={p:{str(d):{m:pair_check(p,m,d) for m in MODELS[p]} for d in (2,1)} for p in COHORTS}
    z0=stats.norm.ppf(.975)
    zero_cov={}
    for p,ms in MODELS.items():
        h,s=ms["HRT2"],ms["SRT2"]
        sd=[(v[4]-v[3])/(2*z0) for v in (h,s)]
        zero_cov[p]={"conditional_two_sided_p": float(2*stats.norm.sf(abs(h[2]-s[2])/math.hypot(*sd))),
                     "printed_p": DELONG_P[p], "ci_width_implied_se": sd}
    result={"source_integrity":{"sha256_verified":list(raw),"printed_pdf_checks":check_pdf(raw["pdf"])},
            "cohorts":COHORTS,"model_summary_se_sp_pct_auc_ci":MODELS,
            "raster":areas,"raster_to_table_at_two_pixel_tolerance":mapping,
            "validation_blue_plateau_grid":plateau_control(rgb),
            "rate_integer_checks_by_split_and_decimal_digits":checks,
            "table1_continuous":{k:summarize_continuous(v) for k,v in CONTINUOUS.items()},
            "table1_categorical_pearson_controls":{k:chisq(*v) for k,v in CATEGORIES.items()},
            "deLong_zero_covariance_sensitivity_only":zero_cov,
            "pca_centered_rank_condition": {"training_patient_rows":325,"training_rank_upper_bound":324,
                                             "combined_patient_rows":406,"combined_rank_upper_bound":405,
                                             "reported_output_dimensions":512,"min_rows_for_512_nonzero_centered_directions":513}}
    print(json.dumps(result,ensure_ascii=False,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
