#!/usr/bin/env python3
"""Rebuild PCIF1 / ACRG Fig. S2 with open primary files. Emit aggregates only."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import tempfile
from urllib.request import Request, urlopen

import numpy as np
from scipy.optimize import minimize
from scipy.stats import beta, chi2, norm
import xlrd
from PIL import Image
from pypdf import PdfReader

PUBLISHED = {
    "S2a": {"low_n": 88, "high_n": 212, "hr": 1.655, "ci": [1.129, 2.424], "p": .009},
    "S2b": {
        "high": [1.54, 1.05, 2.26, .028],
        "age_gt60": [1.45, 1.04, 2.03, .030],
        "male": [.88, .62, 1.23, .442],
        "stage_III_IV": [3.52, 2.41, 5.13, .001],
    },
}

def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as f:
        while block := f.read(1024 * 1024):
            sha.update(block)
    return sha.hexdigest()

def data_files(source_dir, sources):
    for k, v in sources.items():
        path = source_dir / v["name"]
        if not path.is_file():
            req = Request(v["url"], headers={"User-Agent": "Python research reproducibility auditor"})
            with urlopen(req, timeout=105) as response, path.open("wb") as dst:
                while block := response.read(1024 * 1024):
                    dst.write(block)
        h = digest(path)
        assert h == v["sha256"], (k, h, v["sha256"])
        yield k, path

def read(sources):
    annotations = {}
    with gzip.open(sources["gpl570"], "rt", encoding="utf-8", errors="replace") as f:
        for row in csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            if len(row) >= 4 and "PCIF1" in row[2].split("///"):
                annotations[row[0]] = row[2]
    probes, patients = {}, None
    with gzip.open(sources["geo"], "rt", encoding="utf-8") as f:
        for line in f:
            if line.startswith("!Sample_characteristics_ch1") and '"patient:' in line:
                patients = [int(z.strip().strip('"').split(": ")[1]) for z in line.rstrip().split("\t")[1:]]
            elif line[0] in ('"', 'A'):
                probe = line.partition("\t")[0].strip('"')
                if probe in annotations:
                    probes[probe] = np.array([float(z.strip().strip('"')) for z in line.rstrip().split("\t")[1:]])
    assert patients is not None and len(set(patients)) == len(patients) == 300
    assert set(probes) == set(annotations) == {"221762_s_at", "222044_at", "222045_s_at", "89948_at"}
    book = xlrd.open_workbook(sources["acrg_xls"])
    sheet = book.sheet_by_name("FINAL")
    assert sheet.nrows == 301
    header = sheet.row_values(0)
    assert (header[0], header[4], header[5], header[20], header[46]) == ("Tumor ID", "sex", "age", "pStage", "OS\n(months)")
    assert header[42].startswith("FU status0=alive") and header[47].startswith("Mol. Subtype:")
    rows = [sheet.row_values(n) for n in range(1, sheet.nrows)]
    by_sample = {int(row[0]): row for row in rows}
    assert len(by_sample) == len(rows)
    assert set(patients) == set(by_sample)
    assert all(int(row[1]) == int(row[0]) for row in rows)
    a = [by_sample[key] for key in patients]
    # Recover recorded days by the source's uniform 30 days/month conversion; no reported identifiers.
    # Rounding prevents floating differences between identical recorded day counts.
    months = np.array([float(row[46]) for row in a])
    days = np.rint(30 * months).astype(int)
    assert np.max(np.abs(days - 30 * months)) < 1e-8
    status = np.array([int(row[42]) for row in a])
    event = np.isin(status, [2, 3, 4])
    assert set(status) == {0, 1, 2, 3, 4}
    age = np.array([float(row[5]) for row in a])
    male = np.array([row[4] == "M" for row in a])
    stage = [str(row[20]).strip().upper().removesuffix(".0") for row in a]
    assert set(stage) == {"I", "II", "III", "IV", "①II/ ②I/ ③I", "①III/ ②II"}, set(stage)
    advanced = np.array([s in {"III", "IV", "①III/ ②II"} for s in stage])
    subtype = np.array([int(row[47]) for row in a])
    return annotations, probes, days, event, age, male, advanced, subtype, status, stage

def risk_data(t, e):
    times = np.unique(t[e])
    r = (times[:, None] <= t)
    d = (times[:, None] == t) & e
    return r, d

def surv_stats(t, e, x):
    r, d = risk_data(t, e)
    n = r.sum(axis=1)
    D = d.sum(axis=1)
    m = r @ x.astype(float)
    O = d @ x.astype(float)
    V = np.sum(D * m * (n - m) / (n * n) * (n - D) / np.maximum(n - 1, 1))
    z = (O.sum() - np.dot(D / n, m)) / np.sqrt(V)
    U = float(O.sum() - np.dot(D/n, m))
    var = float(V)
    lr_b = U/var
    lr_se = 1/np.sqrt(var)
    return {"z": float(z), "p": float(chi2.sf(z*z, 1)), "logrank_linearized_hr": float(np.exp(lr_b)),
            "logrank_linearized_ci": np.exp([lr_b - norm.ppf(.975)*lr_se, lr_b + norm.ppf(.975)*lr_se]).tolist()}

def cox(t, e, x, ties="efron"):
    x = np.asarray(x, float).reshape(len(t), -1)
    r, d = risk_data(t, e)
    D = d.sum(axis=1)
    j = np.repeat(np.arange(len(D)), D)
    counts = np.cumsum(D) - D
    frac = (np.arange(len(j)) - np.repeat(counts, D)) / np.repeat(D, D)
    if ties == "breslow":
        frac[:] = 0
    w_mask = r[j].astype(float) - frac[:, None] * d[j]
    observed = (x * e[:, None]).sum(axis=0)
    def values(beta):
        w = np.exp(x @ beta)
        P = w_mask * w[None, :]
        S = P.sum(axis=1)
        P /= S[:, None]
        Ex = P @ x
        ll = np.dot(observed, beta) - np.log(S).sum()
        gr = observed - Ex.sum(axis=0)
        H = x.T @ (x * P.sum(axis=0)[:, None]) - Ex.T @ Ex
        return ll, gr, H
    opt = minimize(lambda b: -values(b)[0], np.zeros(x.shape[1]), jac=lambda b: -values(b)[1], hess=lambda b: values(b)[2], method="trust-exact", options={"gtol": 1e-8})
    ll, gr, H = values(opt.x)
    assert np.max(np.abs(gr)) < 1e-5, np.max(np.abs(gr))
    se = np.sqrt(np.diag(np.linalg.inv(H)))
    result = []
    for b, s in zip(opt.x, se):
        result.append(dict(hr=float(np.exp(b)),
                           ci=np.exp([b - norm.ppf(.975)*s, b + norm.ppf(.975)*s]).tolist(),
                           se=float(s), p=float(2*norm.sf(abs(b/s)))))
    return result, float(ll)

def splits(x, f=.25, ceiling=.75):
    order = np.argsort(x, kind="stable")
    changed = np.r_[x[order][:-1] != x[order][1:], False]
    counts = np.arange(len(x)) + 1
    ok = np.flatnonzero(changed & (counts >= np.ceil(f * len(x))) & (counts <= np.floor(ceiling * len(x))))
    return order, ok

def score_scan(t, e, x, f=.25, ceiling=.75):
    o, k = splits(x, f, ceiling)
    r, d = risk_data(t, e)
    n, D = r.sum(axis=1), d.sum(axis=1)
    m = n[:, None] - np.cumsum(r[:, o], axis=-1)[:, k]
    E = np.dot(D / n, m)
    O = e.sum() - np.cumsum(e[o])[k]
    V = np.sum((D/(n*n) * (n-D)/np.maximum(n-1,1))[:, None] * m * (n[:, None] - m), axis=0)
    return o, k, (O-E) / np.sqrt(V)

def concordance_summary(t, e, x):
    z = x > 0
    r, d = risk_data(t, e)
    tm = np.unique(t[e])
    result = {}
    for name, mask in (("low", ~z), ("high", z)):
        m = r @ mask.astype(float)
        deaths = d @ mask.astype(float)
        p = 1 - np.divide(deaths, m, out=np.zeros_like(m), where=m != 0)
        result[name] = {"n": int(mask.sum()), "deaths": int(e[mask].sum()),
                        "km_at_months_25_50_75_100": [float(np.prod(p[tm <= 30*mth])) for mth in [25,50,75,100]]}
    return result

def p_from_graph(entries):
    ci_q = norm.ppf(.975)
    out = {}
    for name, (hr, lo, hi, p) in entries.items():
        se = np.log(hi/lo)/(2*ci_q)
        # Printed HR, upper CI, lower CI all rounded to .01.
        se_max = np.log((hi+.005)/(lo-.005))/(2*ci_q)
        se_min = np.log((hi-.005)/(lo+.005))/(2*ci_q)
        extreme = [2*norm.sf(np.log((hr-.005 if hr > 1 else hr+.005))/se_max * np.sign(hr-1)),
                   2*norm.sf(np.log((hr+.005 if hr > 1 else hr-.005))/se_min * np.sign(hr-1))]
        out[name] = dict(wald_p_from_centers=float(2*norm.sf(abs(np.log(hr)/se))),
                         wald_p_rounding_identification_interval=[float(min(extreme)),float(max(extreme))],
                         covers_printed_rounding=bool(min(extreme) < p+.0005 and max(extreme) >= p-.0005))
    return out

def selection_permutation(t, e, probes, window=(.25,.75), B=4999, seed=20261219):
    # Outcome-time pairs stay intact. A common permutation holds probe dependence fixed.
    # The first row is the unpermuted identity, a deterministic replay of the scalar routine.
    rng = np.random.Generator(np.random.PCG64(seed))
    r, d = risk_data(t,e)
    n, D = r.sum(axis=1), d.sum(axis=1)
    F = D/n
    W = D*(n-D)/(n*n*np.maximum(1,n-1))
    # Signed rank-cumulative contribution to the log-rank U for the high-expression group.
    contrib = F@r - e.astype(float)
    split_list = [splits(x, *window) for x in probes.values()]
    maxima, ups, fixed = [], [], []
    for block in range(0,B+1,32):
        perm = np.array([np.arange(len(t)) if i==0 else rng.permutation(len(t))
                         for i in range(block,min(block+32,B+1))])
        zz, pos, z_one = [], [], []
        for o,k in split_list:
            slots = perm[:,o]
            mr = np.cumsum(r[:,slots], axis=-1,dtype=np.int16)[:,:,k].astype(float)
            v = W@(mr*(n[:,None,None]-mr)).reshape(len(n),-1)
            u = np.cumsum(contrib[slots],axis=-1)[:,k]
            z = u/np.sqrt(v.reshape(u.shape))
            zz.append(np.max(np.abs(z),axis=1)); pos.append(np.max(z,axis=1))
            if 87 in k:
                z_one.append(z[:,k.tolist().index(87)])
            else:
                z_one.append(np.full(len(z), np.nan))
        maxima.extend(zip(*zz)); ups.extend(zip(*pos)); fixed.extend(zip(*z_one))
    maxima, ups, fixed = map(np.asarray,(maxima,ups,fixed))
    assert np.all(np.isfinite(maxima))
    for j,x in enumerate(probes.values()):
        _,_,obs_z = score_scan(t,e,x,*window)
        assert abs(max(abs(obs_z)) - maxima[0,j]) < 1e-11
    def p_for(a,obs=None):
        obs=a[0] if obs is None else obs
        b=int(np.count_nonzero(a[1:] >= obs-1e-12))
        return {"observed_abs_or_directed_z": float(obs), "exceedances": b, "permutation_p": (b+1)/(B+1),
                "binomial_95_percent_for_tail_fraction": [float(beta.ppf(.025,b,B-b+1)) if b else 0.,
                                                       float(beta.ppf(.975,b+1,B-b)) if b<B else 1.]}
    return {"B": B, "seed_PCG64":seed, "window_inclusive_lower_rank_fraction": list(window),
            "probe_max_abs": {p:p_for(maxima[:,j]) for j,p in enumerate(probes)},
            "probe_abs_at_fixed_n_low_88": {p:p_for(abs(fixed[:,j])) for j,p in enumerate(probes) if np.isfinite(fixed[0,j])},
            "all_probe_abs_max": p_for(maxima.max(axis=1)),
            "all_probe_plus_z_max": p_for(ups.max(axis=1)),
            "all_probe_abs_max_at_S2a_feature_observed": p_for(maxima.max(axis=1),maxima[0,list(probes).index("221762_s_at")]),
            "controls": {"rank_complement_same_abs_max": bool(np.isclose(
                     max(abs(score_scan(t,e,probes["221762_s_at"],*window)[2])),
                     max(abs(score_scan(t,e,-probes["221762_s_at"],*window)[2])))),
                         "identity_permutation_matches_direct_scan": True}}
 
def model_variations(t,e,age,male,advanced,stage,group):
    labels = list(PUBLISHED["S2b"])
    X = np.column_stack([group, age>60, male, advanced])
    not_ambig = np.array([s in {"I","II","III","IV"} for s in stage])
    base_by_name = {}
    d_any = np.ones(len(t),dtype=bool)
    alternate = X.copy()
    alternate[:,3] = np.array([s in {"III","IV"} for s in stage])
    for label, mask, XX in [("index_lesion_stage",d_any,X),
                            ("drop_two_synchronous_tumor_stages",not_ambig,X),
                            ("both_synchronous_tumor_records_as_early",d_any,alternate)]:
        for ties in ["efron","breslow"]:
            te,ee,xx = t[mask],e[mask],XX[mask]
            fit,ll = cox(te,ee,xx,ties=ties)
            rank_stats = []
            for col in range(len(labels)):
                x_reduced=np.delete(xx,col,1)
                _,ll0=cox(te,ee,x_reduced,ties=ties)
                rank_stats.append(float(chi2.sf(2*(ll-ll0),1)))
            base_by_name[label+"_"+ties] = {"n": int(mask.sum()), "events":int(ee.sum()),
                        "results": dict(zip(labels,fit)), "LR_P": dict(zip(labels,rank_stats))}
    return base_by_name
 
def figure_geometry(path):
    im = list(PdfReader(path).pages[1].images)
    assert len(im) == 1
    jpg = im[0].indirect_reference.get_object()._data
    sha256 = hashlib.sha256(jpg).hexdigest()
    A = np.asarray(Image.open(io.BytesIO(jpg)).convert("RGB")).astype(int)
    assert A.shape == (451,1266,3)
    # Visually read axes and rasterize the center of the two colored curves
    # at the four shown tick locations (one column either side of each).
    xcoords, y_top, y0 = [191,279,367,455], 127, 374
    ret = {"embedded_jpeg_sha256":sha256, "xcols_at_25_50_75_100":xcoords,
           "y_0":y0,"y_100":y_top,"percentages_as_fractions":{}}
    for name in ("low", "high"):
        vals = []
        for x in xcoords:
            R,G,B = np.moveaxis(A[128:275,x-1:x+2],-1,0)
            hit = (B-R>35)&(B-G>20) if name=="low" else (R-G>35)&(R-B>30)
            yy = np.nonzero(hit)[0]+128
            assert len(yy)>0
            vals.append(float((y0-np.median(yy))/(y0-y_top)))
        ret["percentages_as_fractions"][name] = vals
    return ret

def replay(paths):
    annotations, probes, t, e, age, male, advanced, subtype, status, stage = read(paths)
    out = {"figure_transcription": PUBLISHED, "annotation": annotations, "wkb_counts": {
        "n": len(t), "FU_status": {str(i):int((status==i).sum()) for i in sorted(set(status))},
        "age_gt60": int((age>60).sum()), "male": int(male.sum()), "stage_III_IV": int(advanced.sum()),
        "source_bare_pStage": {k: stage.count(k) for k in ["I","II","III","IV"]},
        "multiple_tumor_stage_records": int(sum(s not in {"I","II","III","IV"} for s in stage)),
        "events": int(e.sum()), "days_range": [int(min(t)),int(max(t))],
        "unique_event_days": len(set(t[e])), "source_subtypes": {str(i):int((subtype==i).sum()) for i in sorted(set(subtype))},
    }, "printed_S2b_p_internal_consistency": p_from_graph(PUBLISHED["S2b"]), "probe_comparisons": {}}
    for p,x in sorted(probes.items()):
        o, k, z = score_scan(t, e, x)
        i = int(np.argmax(z*z))
        med = x > np.median(x)
        at_printed = x > x[o[87]]
        full_x = np.column_stack([at_printed, age > 60, male, advanced])
        fit, ll = cox(t, e, full_x)
        fixed = {}
        for label, q in [("figure_88_212",at_printed),("median_150_150",med),("best_25_to_75_percent",x > x[o[k[i]]])]:
            assert q.sum()
            cs,_ = cox(t,e,q)
            fixed[label] = {"low_n": int((~q).sum()), "high_n": int(q.sum()),"logrank":surv_stats(t,e,q),"cox":cs[0]}
        cs,_ = cox(t,e,(x-np.mean(x))/np.std(x))
        c_adj,_ = cox(t,e,np.column_stack([(x-np.mean(x))/np.std(x),age>60,male,advanced]))
        out["probe_comparisons"][p] = {
            "thresholds_25_to_75_percent": len(k),"groups":fixed,
            "rank_88_cut_possible_with_ties_kept": bool(np.sum(~at_printed)==88),
            "adjusted_at_88_212": dict(zip(PUBLISHED["S2b"],fit)),
            "adjusted_loglik":ll,
            "continuous_zscore": cs[0], "adjusted_continuous_zscore":c_adj[0],
            "km_at_88_212":concordance_summary(t,e,at_printed),
        }
    target = probes["221762_s_at"]
    sortall=np.sort(target)
    target_group=target > sortall[87]
    assert int(target_group.sum()) == 212 and out["probe_comparisons"]["221762_s_at"]["groups"]["best_25_to_75_percent"]["low_n"] == 88
    assert all(not v["covers_printed_rounding"] if k=="stage_III_IV" else v["covers_printed_rounding"]
               for k,v in out["printed_S2b_p_internal_consistency"].items())
    out["matched_probe_cutpoint_midpoint"] = float((sortall[87]+sortall[88])/2)
    out["matched_probe_model_variations"] = model_variations(t,e,age,male,advanced,stage,target_group)
    model=out["matched_probe_model_variations"]["both_synchronous_tumor_records_as_early_breslow"]["results"]
    printmatch={}
    for factor,vals in PUBLISHED["S2b"].items():
        got = model[factor]
        persisted = [got["hr"],*got["ci"],got["p"]]
        printmatch[factor]=[round(a,d)==b for a,b,d in zip(persisted,vals,[2,2,2,3])]
    assert sum(sum(v) for v in printmatch.values())==15 and printmatch["stage_III_IV"]==[True,True,True,False]
    out["S2b_printed_cells_matching_breslow_by_factor"] = printmatch
    out["S2a_univariate_breslow_at_taken_rank"] = cox(t,e,target_group,ties="breslow")[0][0]
    geo = figure_geometry(paths["journal_supp"])
    out["printed_KM_geometry"] = geo
    for name, stats in out["probe_comparisons"].items():
        errs = [abs(u-v) for level in ["low","high"] for u,v in zip(
                stats["km_at_88_212"][level]["km_at_months_25_50_75_100"],
                geo["percentages_as_fractions"][level])]
        stats["mean_absolute_KM_pixel_error_percentage_points"] = float(100*np.mean(errs))
        stats["max_absolute_KM_pixel_error_percentage_points"] = float(100*max(errs))
    out["selection_permutation"] = selection_permutation(t,e,dict(sorted(probes.items())))
    return out

if __name__ == "__main__":
    par=argparse.ArgumentParser(description=__doc__)
    par.add_argument("--source-dir", type=Path, help="Read primary files from this local directory; fetch missing files.")
    args=par.parse_args()
    sources=json.loads(Path(__file__).with_name("sources.json").read_text())["files"]
    with tempfile.TemporaryDirectory(prefix="pcif1-acrg-", dir=str(args.source_dir.parent) if args.source_dir else None) as tmp:
        directory = args.source_dir or Path(tmp)
        print(json.dumps(replay(dict(data_files(directory, sources))), ensure_ascii=False, indent=2))
