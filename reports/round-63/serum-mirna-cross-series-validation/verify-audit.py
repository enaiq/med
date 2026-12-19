#!/usr/bin/env python3
"""Verify public array identity, assay provenance and case-level ROC denominators."""
import argparse
import collections
import csv
from fractions import Fraction
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import re
import subprocess

import numpy as np
from PIL import Image

IDS = (113486, 112264, 106817, 113740, 164174)
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series"
SPR = "https://media.springernature.com/full/springer-static/image/art%3A10.1007%2Fs10620-021-07031-0/MediaObjects/10620_2021_7031_Fig7_HTML.png"
SOURCES = {f"{i}.gz": f"{GEO}/GSE{i//1000}nnn/GSE{i}/matrix/GSE{i}_series_matrix.txt.gz" for i in IDS}
SOURCES["yu-fig7.png"] = SPR
FOCAL = {"sarcoma", "HCC", "NC", "gastric_cancer"}
KEY = re.compile(r"\[([a-z]+[0-9]+)\]|^([a-z]+[0-9]+)\s|\s([a-z]+[0-9]+)$")
LABELS = (
    ("sarcoma", r"\bsarcoma\b"), ("HCC", r"\bhepatocellular carcinoma\b|\bhcc\b"),
    ("NC", r"\bnon[- ]cancer\b|\bnon[- ]cvd control\b"),
    ("gastric_cancer", r"\bgastric cancer\b"), ("esophageal_cancer", r"\besophageal cancer\b"),
    ("colorectal_cancer", r"\bcolorectal cancer\b"), ("pancreatic_cancer", r"\bpancreatic cancer\b"),
    ("bladder_cancer", r"\bbladder cancer\b"), ("breast_cancer", r"\bbreast cancer\b"),
    ("biliary_tract_cancer", r"\bbiliary tract cancer\b"), ("glioma", r"\bglioma\b"),
    ("lung_cancer", r"\blung cancer\b"), ("ovarian_cancer", r"\bovarian cancer\b"),
    ("prostate_cancer", r"\bprostate cancer\b"), ("negative_prostate_biopsy", r"\bnegative prostate biopsy\b"),
    ("chronic_hepatitis", r"\bchronic hepatitis\b"), ("liver_cirrhosis", r"\bliver cirrhosis\b"),
)


def nf(x):
    return float(f"{x:.10g}")


def three(x):
    return [nf(z) for z in np.quantile(x, [0, .5, 1])] if len(x) else []


def dig(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(2**20), b""):
            h.update(b)
    return h.hexdigest()


def inputs(cache, fetch):
    cache.mkdir(parents=True, exist_ok=True)
    out = {}
    for fn, url in SOURCES.items():
        p = cache/fn
        if not p.exists():
            if not fetch:
                raise FileNotFoundError(f"{p}; supply public cache or --fetch")
            tmp = p.with_suffix(p.suffix+".part")
            subprocess.run(["curl","-fLsS","--retry","2","--max-time","150",url,"-o",str(tmp)],check=True)
            tmp.replace(p)
        out[fn] = {"url": url, "sha256": dig(p), "bytes": p.stat().st_size}
    return out


def label(title, chars):
    # Priority of explicit title can separate ovarian cancer from benign/borderline cohorts.
    for kind, pat in LABELS:
        if re.search(pat, title):
            return kind
    for field in chars:
        if field.startswith(("disease state:", "disease status:")):
            for kind, pat in LABELS:
                if re.search(pat, field):
                    return kind
    return "other"


def load(p):
    h = collections.defaultdict(list)
    with gzip.open(p, "rt") as f:
        for row in csv.reader(f, delimiter="\t"):
            if row and row[0]=="!series_matrix_table_begin":
                break
            if row and row[0].startswith("!Sample_"):
                h[row[0]].append(row[1:])
        cols = next(csv.reader(f, delimiter="\t"))[1:]
        values = {}
        for line in f:
            if line.startswith("!series_matrix_table_end"):
                break
            key, rest = line.strip().split("\t",1)
            xx = np.fromstring(rest,sep="\t",dtype=np.float64)
            assert len(xx)==len(cols)
            key = key.strip('"')
            assert key not in values
            values[key]=xx
    assert cols==h["!Sample_geo_accession"][0] and len(cols)==len(set(cols))
    assert set(h["!Sample_platform_id"][0])=={"GPL21263"}
    keymap, groups = {}, []
    for j,title in enumerate(h["!Sample_title"][0]):
        text = title.lower().strip()
        m = KEY.search(text)
        if m:
            k = next(x for x in m.groups() if x is not None)
            assert k not in keymap, "ambiguous archive key; narrow the matching rule"
            keymap[k] = j
        groups.append(label(text,[xs[j].lower() for xs in h["!Sample_characteristics_ch1"]]))
    features = sorted(values)
    X = np.ascontiguousarray(np.stack([values[k] for k in features],axis=1))
    assert np.isfinite(X).all()
    # The only identifier-like values retained here stay in memory and never reach JSON.
    return dict(ids=cols, keymap=keymap, groups=groups, features=features, x=X)


def norm(X):
    X=X-X.mean(axis=1)[:,None]
    return X/np.linalg.norm(X,axis=1)[:,None]


def pairgroups(pairs,A,B):
    return dict(sorted(collections.Counter(f"{A['groups'][i]}|{B['groups'][j]}" for i,j in pairs).items()))


def repeats(X,Y):
    def index(M):
        H=collections.defaultdict(list)
        for j,r in enumerate(M):
            H[hashlib.sha256(r.tobytes()).digest()].append(j)
        return H
    left,right=index(X),index(Y)
    return [(i,j) for z in left.keys()&right.keys() for i in left[z] for j in right[z] if np.array_equal(X[i],Y[j])]


def match(A,B,measure_reo):
    assert A["features"]==B["features"] and len(A["features"])==2565
    X,Y=A["x"],B["x"]
    # GEO same accession (one posted assay).
    ad={v:i for i,v in enumerate(A["ids"])};bd={v:i for i,v in enumerate(B["ids"])}
    same=[(ad[v],bd[v]) for v in sorted(ad.keys()&bd.keys())]
    equal_same=[(i,j) for i,j in same if np.array_equal(X[i],Y[j])]
    bkey=A["keymap"]; ckey=B["keymap"]
    candidate=[(bkey[k],ckey[k]) for k in sorted(bkey.keys()&ckey.keys())]
    xn,yn=norm(X),norm(Y)

    def corr(i,j):
        return float(np.clip(xn[i]@yn[j],-1,1))

    matched=[(i,j) for i,j in candidate if corr(i,j) >= .999]
    exact_all=repeats(X,Y)
    alias=[(i,j) for i,j in exact_all if A["ids"][i]!=B["ids"][j]]
    distinct_samekey=[(i,j) for i,j in matched if A["ids"][i]!=B["ids"][j]]
    merged=set(equal_same)|set(exact_all)|set(matched)
    counts={}
    for g in sorted(FOCAL):
        z=[(i,j) for i,j in distinct_samekey if A["groups"][i]==B["groups"][j]==g]
        if not z:
            continue
        xa=np.array([i for i,j in z]); yb=np.array([j for i,j in z])
        vals=np.array([corr(i,j) for i,j in z])
        near1=xn[xa]@yn.T; near2=yn[yb]@xn.T
        w=np.arange(len(z))
        excess=(near1 > (near1[w,yb]+1.e-9)[:,None]).sum(axis=1)
        excess2=(near2 > (near2[w,xa]+1.e-9)[:,None]).sum(axis=1)
        raw_l2=np.linalg.norm(X[xa]-Y[yb],axis=1)
        centered=X[xa]-Y[yb];centered-=centered.mean(axis=1)[:,None]
        record={"pairs":len(z),"raw_Pearson_min_median_max":three(vals),
                "raw_expression_L2_min_median_max":three(raw_l2),
                "raw_expression_L2_lt_1":int(np.sum(raw_l2<1)),
                "mean_centered_difference_RMS_min_median_max":three(np.sqrt((centered**2).mean(axis=1))),
                "no_higher_correlation_counterpart_across_all_columns_left_to_right":int(np.sum(excess==0)),
                "no_higher_correlation_counterpart_across_all_columns_right_to_left":int(np.sum(excess2==0)),
                "rotated_different_code_control_Pearson_min_median_max":three([corr(int(i),int(j)) for i,j in zip(xa,np.roll(yb,1))]) if len(z)>1 else []}
        if measure_reo:
            n=X.shape[1]
            pair_count=n*(n-1)//2
            def ordered(x,y):
                # For a tie the probe's stable position is its tiebreaker: i<j means x[i]>x[j] is false.
                xy=np.argsort(x,kind="stable")
                yr=np.empty(n,dtype=np.int64)
                yr[np.argsort(y,kind="stable")]=np.arange(n)
                fen=[0]*(n+1)
                inversions=0
                for step,u in enumerate(yr[xy].tolist()):
                    t=u+1; q=t; below=0
                    while q:
                        below+=fen[q]; q-=q&-q
                    inversions+=step-below
                    while t<=n:
                        fen[t]+=1; t+=t&-t
                return (pair_count-inversions)/pair_count
            record["REO_unordered_probe_pairs_per_array"]=pair_count
            record["REO_agreement_same_code_min_median_max"]=three([ordered(X[i],Y[j]) for i,j in z])
            record["REO_agreement_rotated_no_matching_code_min_median_max"]=three([ordered(X[i],Y[j]) for i,j in zip(xa,np.roll(yb,1))]) if len(z)>1 else []
        counts[g]=record

    res={"probe_count":len(A["features"]),"same_GSM_count":len(same),
         "same_GSM_equal_all_probes":len(equal_same),"same_GSM_equal_by_class":pairgroups(equal_same,A,B),
         "same_GSM_shifted_control_equal":sum(np.array_equal(X[i],Y[same[(q+1)%len(same)][1]]) for q,(i,j) in enumerate(same)) if len(same)>1 else None,
         "unified_title_code_pairs":len(candidate),"unified_title_code_with_full_vector_Pearson_at_least_0.999":len(matched),
         "same_code_high_r_pairs_by_left_and_right_class":pairgroups(matched,A,B),
         "distinct_GSM_exact_all_processed_values":len(alias),"distinct_GSM_exact_classes":pairgroups(alias,A,B),
         "different_GSM_matching_code_controls":counts}
    return res, merged, matched


def cohort_remainders(B, union, focal):
    d={}
    for g in focal:
        seen={j for i,j in union if B["groups"][j]==g}
        total=B["groups"].count(g)
        d[g]={"all_eligible":total,"matched_to_training_source":len(seen),"after_source_exclusion":total-len(seen)}
    return d


def aucthreshold(tab):
    p=tab["sarcoma"];n=tab["NC"]
    full=p["all_eligible"]*n["all_eligible"]
    remain=p["after_source_exclusion"]*n["after_source_exclusion"]
    # Each discordant pair costs 1. A tie costs 1/2. AUC > .978 implies loss < .022 * full.
    upper=Fraction(22,1000)*2*full
    max_twice_loss=(upper.numerator-1)//upper.denominator
    return {"full_pair_count":full,"remaining_pair_count":remain,
            "max_original_pair_losses_from_strict_AUC_gt_0.978":nf(max_twice_loss/2),
            "remaining_AUC_lower_bound_given_same_original_scores_and_full_rows":nf(1-max_twice_loss/(2*remain))}


def shape_png(path):
    a=np.asarray(Image.open(path).convert("RGB"))
    assert a.shape[:2]==(1650,2030)
    red=(a[:,:,0]>190)&(a[:,:,1]<80)&(a[:,:,2]<80)
    x0,x1,y0,y1=704.5,1241.0,76.5,433.5
    # Halfway between successive integer false-positive counts in the 100-NC panel.
    def read_grid(p,n,yl=y0,yh=y1):
        h=[]
        for j in range(n):
            x=round(x0+(x1-x0)*(j+.5)/n)
            yy=np.flatnonzero(red[round(yl)-1:round(yh)+2,x])+round(yl)-1
            if len(yy):h.append(round((yh-float(np.median(yy)))/(yh-yl)*p))
        return h
    h=read_grid(40,100)
    hb=read_grid(50,41,638.5,995.5)
    # Horizontal spans of sufficient length (>=8 contiguous red pixels), excluding the top boundary.
    # The exact native-axis lines are 76–77 and 433–434; center 76.5–433.5.
    xr=red[79:432,703:1242]
    def long_run(row):
        x=np.flatnonzero(row)
        return max((len(q) for q in np.split(x,np.flatnonzero(np.diff(x)>1)+1)),default=0)
    rr=np.flatnonzero([long_run(line)>=8 for line in xr])+79
    centers=[float(np.mean(k)) for k in np.split(rr,np.flatnonzero(np.diff(rr)>1)+1) if len(k)]
    def res(d):
        return max(abs(y1-y-round((y1-y)/(y1-y0)*d)*(y1-y0)/d) for y in centers)
    admiss=[n for n in range(1,41) if res(n)<=1.65]
    out={"source_panel":"Fig. 7A; middle HCC vs NC (published AUC 0.9780)",
         "axes_xy_in_pixels":[x0,x1,y0,y1],"plateau_row_centers":[nf(x) for x in centers],
         "allowed_case_denominators_at_most_40_within_1_65_pixels":admiss,
         "max_plateau_alignment_error_px_for_40_cases":nf(res(40)),
         "archive_40_by_100_grid_red_columns_recovered":len(h),
         "grid_comparison_pair_AUC_image_estimate":nf(sum(h)/4000) if len(h)==100 else None,
         "Fig7A_pair_equivalent_positives_ranked_higher":sum(h) if len(h)==100 else None,
         "Fig7B_50_by_41_positive_control":dict(recovered_cols=len(hb),
            comparison_pair_equivalent_positives_ranked_higher=sum(hb),
            AUC=nf(sum(hb)/2050), published_rounded_AUC=.9961)}
    return out


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--cache",type=Path,default=Path("miRNA-cache"))
    ap.add_argument("--fetch",action="store_true")
    o=ap.parse_args()
    m=inputs(o.cache,o.fetch)
    d={i:load(o.cache/f"{i}.gz") for i in IDS}
    z={}; matchdata={}
    for i,j in itertools.combinations(IDS,2):
        r,u,matched=match(d[i],d[j],i==113486 and j in (112264,106817))
        z[f"GSE{i}_GSE{j}"]=r
        matchdata[(i,j)]=(u,matched)
    sar={}
    for s in (112264,106817):
        pair_set=matchdata[113486,s][1]
        t=cohort_remainders(d[s],pair_set,("sarcoma","NC"))
        sar[f"GSE{s}"]={"counts":t,"conditional_original_AUC_gt_0.978":aucthreshold(t)}
    liver={}
    for s in (113486,112264,106817):
        u,mt=matchdata[s,113740]
        d1=cohort_remainders(d[s],[(b,a) for a,b in u],("HCC","NC"))
        d2=cohort_remainders(d[s],[(b,a) for a,b in mt],("HCC","NC"))
        d3=cohort_remainders(d[s],[(b,a) for a,b in u if (a,b) not in set(mt)],("HCC","NC"))
        liver[f"GSE{s}"]={"union_same_GSM_exact_vector_or_same_code_r_ge_.999":d1,
                         "same_code_r_ge_.999":d2,"additional_exact_vector_different_code":d3}
    fig=shape_png(o.cache/"yu-fig7.png")
    bb=liver["GSE112264"]["union_same_GSM_exact_vector_or_same_code_r_ge_.999"]
    remain=bb["HCC"]["after_source_exclusion"]*bb["NC"]["after_source_exclusion"]
    assert fig["Fig7B_50_by_41_positive_control"]["comparison_pair_equivalent_positives_ranked_higher"]==2042
    liver["GSE112264"]["Fig7B_conditional_fixed_score_AUC_lower_bound_after_full_source_exclusion"]=nf(1-8/remain)
    out={"public_files":m,"series_aggregate_counts":{f"GSE{i}":{"matrix_columns":len(v["ids"]),
             "parsed_title_sample_codes":len(v["keymap"]),"disease_groups":dict(sorted(collections.Counter(v["groups"]).items()))} for i,v in d.items()},
         "pair_audits":z,"Wang_2026_named_sarcoma_test_sets":sar,
         "Yu_2022_named_HCC_test_sets":liver,"Yu_2022_original_Fig7A_raster":fig}
    print(json.dumps(out,indent=2,sort_keys=True,allow_nan=False))

if __name__=="__main__":
    main()
