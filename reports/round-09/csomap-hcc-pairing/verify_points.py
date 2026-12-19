#!/usr/bin/env python3
"""Recompute the marked HCC pair ranks and selected zero/multiplicity sensitivities."""
import argparse
import csv
from hashlib import sha256
import io
import itertools
import json
from pathlib import Path
from urllib.request import Request, urlopen

import numpy as np
from PIL import Image
from scipy.stats import rankdata, spearmanr, t

FIG_ROOT = (
    "https://media.springernature.com/full/springer-static/image/"
    "art%3A10.1038%2Fs41422-020-0353-2/MediaObjects/"
)
FIGS = {
    "f4": ("csopub4.png", FIG_ROOT + "41422_2020_353_Fig4_HTML.png",
           "6d47df2f3af6a0c08ddb2988f32b61a5c05e61ca0a06a60efcf9646f61656855"),
    "f5": ("csopub5.png", FIG_ROOT + "41422_2020_353_Fig5_HTML.png",
           "efc5bc8eb9fc44554222d92caf461bad1226dc951c7c5ab3552fa40821773730"),
}
ZERO_PAIR = frozenset(("cDC1", "M"))
POINTS = Path(__file__).with_name("points.csv")


def load_figure(key, local):
    filename, url, digest = FIGS[key]
    if local:
        raw = (local / filename).read_bytes()
    else:
        with urlopen(Request(url, headers={"User-Agent": "Reproducibility audit/1.0"}),
                     timeout=45) as f:
            raw = f.read(8 * 1024 * 1024)
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"Publication figure hash mismatch: {key}")
    return Image.open(io.BytesIO(raw)).convert("RGB")


def value(x, y):
    stat = spearmanr(x, y)
    return dict(n=len(x), rho=float(stat.statistic), usual_t_two_sided_p=float(stat.pvalue))


def rank_variants(v, delta):
    """Conservative weak-order envelope of the input coordinate intervals.

    Enumerate interval-separated ordering constraints, allowing exact ties
    only among groups with overlapping intervals. Nominal ranks are retained.
    """
    n=len(v)
    lo,hi=v-delta,v+delta
    masks=[sum(1 << j for j in range(n) if hi[j]<lo[i]) for i in range(n)]
    ranks=[0.0]*n
    end=(1<<n)-1
    result=[]
    def walk(mask,level):
        if mask==end:
            result.append(tuple(ranks))
            return
        front=[i for i in range(n) if not ((1<<i)&mask or masks[i]&~mask)]
        for size in range(1,len(front)+1):
            for group in itertools.combinations(front,size):
                if max(lo[i] for i in group)>min(hi[i] for i in group):
                    continue
                for i in group:
                    ranks[i]=level+(size-1)/2
                walk(mask | sum(1<<i for i in group),level+size)
    walk(0,1)
    result.append(tuple(rankdata(v)))
    return np.unique(np.asarray(result),axis=0)


def expanded_indices(rows, which):
    if which == "unique":
        return list(range(len(rows)))
    if which == "6x6_symmetric_diagonal_once":
        return list(range(len(rows))) + [i for i, r in enumerate(rows) if r["type_a"] != r["type_b"]]
    if which == "uniform_duplicate_including_diagonal":
        return list(range(len(rows))) * 2
    raise ValueError(which)


def range_over_rank_variants(xr,yr,indices,displayed):
    def standardize(q):
        a = np.array([rankdata(r[indices]) for r in q])
        a = a - a.mean(axis=1, keepdims=True)
        return a / np.linalg.norm(a, axis=1, keepdims=True)
    a = standardize(xr)
    b = standardize(yr)
    extrema = [1.0, -1.0, 0.0]
    n=len(indices)
    printed_rho,printed_p=displayed
    digits=1  # one digit after the decimal on the printed mantissa
    exponent=int(np.floor(np.log10(printed_p)))
    midpoint=0.5*10**(exponent-digits)
    overlap=0
    example=None
    for chunk in range(0,len(a),256):
        z=a[chunk:chunk+256] @ b.T
        extrema[0] = min(extrema[0],float(z.min()))
        extrema[1] = max(extrema[1],float(z.max()))
        extrema[2] = max(extrema[2],float(np.abs(z).max()))
        ii,jj=np.where((z>=printed_rho-.005)&(z<printed_rho+.005))
        if len(ii):
            cand=z[ii,jj]
            pp=2*t.sf(np.abs(cand)*np.sqrt((n-2)/(1-cand*cand)),n-2)
            hits=np.flatnonzero((pp>=printed_p-midpoint)&(pp<printed_p+midpoint))
            overlap+=len(hits)
            if len(hits) and example is None:
                k=hits[0]
                example=dict(rho=float(cand[k]),p=float(pp[k]),
                             x_approximate_rank_before_weighting=xr[chunk+ii[k]].tolist(),
                             y_approximate_rank_before_weighting=yr[jj[k]].tolist())
    convert=lambda r:float(2*t.sf(abs(r)*((n-2)/(1-r*r))**.5,n-2))
    return dict(x_rank_vectors=len(a), y_rank_vectors=len(b),
                rho_range=extrema[:2], smallest_usual_t_two_sided_p=convert(extrema[2]),
                variants_rounding_to_both_printed_numbers=overlap,
                rounding_match_example=example)


def graph_compare(rows, key, zero_rule, delta):
    zero_is=[i for i,r in enumerate(rows) if frozenset((r["type_a"],r["type_b"]))==ZERO_PAIR]
    assert len(zero_is)==1
    keep_rows = rows
    if zero_rule == "omit_cDC1_M":
        keep_rows = [r for i,r in enumerate(rows) if i not in zero_is]
    x = np.array([int(r[key+"_x"]) for r in keep_rows])
    y = np.array([-int(r[key+"_y"]) for r in keep_rows]) # image y grows downward
    if zero_rule == "cDC1_M_ranked_below_all_finite":
        y[zero_is[0]] = y.min()-50
    d = np.repeat(delta,len(x))
    xr,yr=rank_variants(x,d),rank_variants(y,d)
    result={}
    for option in ("unique","6x6_symmetric_diagonal_once","uniform_duplicate_including_diagonal"):
        indices=expanded_indices(keep_rows,option)
        result[option]={**value(x[indices],y[indices]),"raster_uncertainty":range_over_rank_variants(xr,yr,indices, (.69,2.2e-6) if key=="f4" else (.54,2e-4))}
    assert abs(result["unique"]["rho"]-result["uniform_duplicate_including_diagonal"]["rho"])<1e-14
    return result


def label_permutation_comparator(rows, key, zero_rule):
    lookup = {frozenset((row["type_a"], row["type_b"])):i for i,row in enumerate(rows)}
    groups = sorted({row["type_a"] for row in rows} | {row["type_b"] for row in rows})
    x = np.array([int(r[key+"_x"]) for r in rows])
    y = np.array([-int(r[key+"_y"]) for r in rows])
    if zero_rule == "cDC1_M_ranked_below_all_finite":
        y[lookup[ZERO_PAIR]] = min(y)-50
    xr=rankdata(x); yr=rankdata(y)
    xr=(xr-xr.mean())/np.linalg.norm(xr-xr.mean())
    yr=(yr-yr.mean())/np.linalg.norm(yr-yr.mean())
    obs=xr@yr
    numbers=[]
    for order in itertools.permutations(groups):
        mapping=dict(zip(groups,order))
        indices=[lookup[frozenset((mapping[r["type_a"]], mapping[r["type_b"]]))] for r in rows]
        numbers.append(xr @ yr[indices])
    hits=int(sum(abs(a) >= abs(obs)-1e-12 for a in numbers))
    return dict(rho=float(obs), two_sided_extreme=hits, label_permutations=len(numbers),
                two_sided_fraction=hits/len(numbers),
                assumption="marginal label exchangeability as a sensitivity analysis; not the authors' method")


def sample_size_compatible_with_printed_t(rho,p):
    """Integer n compatible with both displayed roundings under the usual t conversion."""
    exponent=int(np.floor(np.log10(p)))
    offset=.5*10**(exponent-1)
    def p_at(r,n):
        return float(2*t.sf(r*np.sqrt((n-2)/(1-r*r)),n-2))
    return {"allowed_n_between_3_and_100": [n for n in range(3,101)
            if p_at(rho+.005,n)<p+offset and p_at(rho-.005,n)>p-offset],
            "p_for_n21_using_printed_rho":p_at(rho,21),
            "p_range_n21_with_rho_half_display_unit":[p_at(rho+.005,21),p_at(rho-.005,21)]}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir",type=Path)
    args=p.parse_args()
    with POINTS.open(newline="") as f:
        rows=list(csv.DictReader(f))
    groups=sorted({r["type_a"] for r in rows} | {r["type_b"] for r in rows})
    pairs = {frozenset((r["type_a"], r["type_b"])) for r in rows}
    assert len(rows)==len(pairs)==21 and len(groups)==6
    assert pairs=={frozenset(p) for p in itertools.combinations_with_replacement(groups,2)}
    for key in FIGS:
        im=load_figure(key,args.source_dir)
        for r in rows:
            x,y=(int(r[key+"_"+k]) for k in ("x","y"))
            # Positive control: each transcribed center lies within the fill of a red marker.
            rr,gg,bb=im.getpixel((x,y))
            assert rr>180 and rr-gg>90 and rr-bb>80
        # Negative control in nearby plot background.
        x,y=(1835,2167) if key=="f4" else (720,695)
        rr,gg,bb=im.getpixel((x,y))
        assert not (rr>180 and rr-gg>90 and rr-bb>80)

    result = {
        "doi":"10.1038/s41422-020-0353-2",
        "source_provenance":{k:dict(url=v[1],sha256=v[2]) for k,v in FIGS.items()},
        "digitized_pixels_sha256":sha256(POINTS.read_bytes()).hexdigest(),
        "native_plot_units":"pixel centers from publisher images; Spearman is invariant under the positive x/y affine transforms",
        "figure_reported":{"f4g":{"rho":.69,"p":2.2e-6},"f5a":{"rho":.54,"p":2.0e-4}},
        "t_approximation_effective_n_algebra": {
            "f4g":sample_size_compatible_with_printed_t(.69,2.2e-6),
            "f5a":sample_size_compatible_with_printed_t(.54,2e-4)
        },
        "figure_4g_log1p_y_axis_zero_tick":2166,
        "figure_5a_normalized_log_y_axis_zero_tick":122,
        "zero_pair": list(sorted(ZERO_PAIR)),
        "supported_cell_types":groups,
        "unordered_pairs_including_six_homotypic":len(pairs),
        "nominal_and_conservative_3_pixel_results": {
            k:{rule:graph_compare(rows,k,rule,3) for rule in rules} for k,rules in {
                "f4":("as_drawn",), "f5":("as_drawn","cDC1_M_ranked_below_all_finite","omit_cDC1_M"),
            }.items()
        },
        "exploratory_exact_cell_type_label_permutation": {
            "f4_as_drawn":label_permutation_comparator(rows,"f4","as_drawn"),
            "f5_as_drawn":label_permutation_comparator(rows,"f5","as_drawn"),
            "f5_zero_low":label_permutation_comparator(rows,"f5","cDC1_M_ranked_below_all_finite"),
        },
    }
    print(json.dumps(result,indent=2,ensure_ascii=False))

if __name__=="__main__":
    main()
