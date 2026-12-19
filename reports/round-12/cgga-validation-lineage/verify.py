#!/usr/bin/env python3
"""Audit CGGA cohort labels and fixed survival scores. Python 3, NumPy, SciPy.
Usage: python3 verify.py [--crosswalk matched-ids.csv] [--cache /path/to/downloads]
"""
import argparse
import csv
import hashlib
import io
import json
import math
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from pathlib import Path
import urllib.request
import zipfile

import numpy as np
from scipy.optimize import root
from scipy.stats import norm

BASE = "https://www.cgga.org.cn/download/"
CUR, OLD = "20200506", "20191128"
CLIN = {"301": "mRNA_array_301", "325": "mRNAseq_325",
        "693": "mRNAseq_693", "286": "WEseq_286"}
CLIN_SHA = {
    (CUR, "301"): "2295201732cdc1d885501f26bdb82a140b9c6f9de7980898175428f3db087335",
    (CUR, "325"): "e8c00648666bb97ab3d68132970590b0f6713951c3b849ed83f13d421037e28e",
    (CUR, "693"): "4a587a484f2560232a887def1a99f908a7067ba300bf01a21b3cc65748e40268",
    (CUR, "286"): "9177fba872c407e9b7f5f5f2bfe992a2e4d0bc06998ce48e60f20f1e20562b53",
    (OLD, "301"): "99e8868aab58ec9b85df24a4bc5ea1a765dc9972519229a681d44d8d6fcb8b5a",
    (OLD, "325"): "8e366035170665792ac6166509b5410a32e7adc23330aa55ce4a908be1683bd3",
    (OLD, "693"): "bd9ac4521cb83ba299a8732c2034d1d6e84bf35f18596dfb15e79812039fad28",
    (OLD, "286"): "680b6bc25e04fbd52caec092b61d341a2c7b3ab7d5a7819db485055ae1d38512",
}
EXPR = {
    "301": ("mRNA_array_301_gene_level", "3cebab737d1ec2a2bfb9883f0b3ad850e64be67301069a5e1e3ab09683cb6df5"),
    "325": ("mRNAseq_325.RSEM-genes", "78f1549f5d369f2381fa11501855929d4b5e493a2d129a3c81af2f522afb186b"),
}
COEF = {"MYD88": .1716, "TXN": .3235, "PIK3R3": .1258, "MAPK7": .3468,
        "MTOR": .3647, "BCL2L1": .0049, "STIM1": -.2550, "PSTPIP1": -.0695}
FIELDS = {
    "OS": "OS", "event": "Censor", "age": "Age", "sex": "Gender",
    "grade": "Grade", "prs": "PRS_type", "histology": "Histology",
    "idh": "IDH_mut", "radio": "Radio_status", "chemo": "Chemo_status",
    "mgmt": "MGMTp_methylation_status",
}


def read_file(version, name, sha, cache):
    filename = f"CGGA.{name}.{version}.txt.zip"
    url = BASE + version + "/" + filename
    target = cache / filename if cache else None
    if target and target.exists():
        body = target.read_bytes()
    else:
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=120) as f:
            body = f.read()
    actual = hashlib.sha256(body).hexdigest()
    if actual != sha:
        raise ValueError(f"{url}: SHA-256 {actual}, expected {sha}")
    if target and not target.exists():
        target.write_bytes(body)
    with zipfile.ZipFile(io.BytesIO(body)) as z:
        member, = [n for n in z.namelist() if n.endswith(".txt") and not n.startswith("__")]
        src = z.read(member).decode("utf-8-sig")
    return csv.reader(io.StringIO(src, newline=""), delimiter="\t")


def clinical(version, d, cache):
    r = read_file(version, CLIN[d] + "_clinical", CLIN_SHA[version, d], cache)
    head = next(r)
    keys = {f: next((i for i, h in enumerate(head) if h.lower().startswith(s.lower())), None)
            for f, s in FIELDS.items()}
    rows = {}
    for a in r:
        if not a:
            continue
        if len(a) != len(head) or a[0] in rows:
            raise ValueError(f"unexpected clinical row in {version} {d}")
        rows[a[0]] = {f: a[i].strip() for f, i in keys.items() if i is not None}
    assert len(rows) == int(d)
    return rows


def expression(d, cache):
    stem, sha = EXPR[d]
    r = read_file(CUR, stem, sha, cache)
    header = next(r)[1:]
    assert len(header) == len(set(header)) == int(d)
    genes = {}
    for row in r:
        if row and row[0] in set(COEF) | {"ICOS"}:
            if row[0] in genes or len(row) != len(header) + 1:
                raise ValueError(f"unexpected expression row for {row[0]}")
            genes[row[0]] = [numeric(x) for x in row[1:]]
    assert set(genes) == set(COEF) | {"ICOS"}
    return header, genes


def numeric(x):
    try:
        y = float(x)
        return y if math.isfinite(y) else np.nan
    except (TypeError, ValueError):
        return np.nan


def eligible(r, min_day=0):
    return numeric(r["OS"]) >= min_day and r["event"] in {"0", "1"}


def overlap(a, b):
    same = set(a) & set(b)
    matched = Counter()
    for k in sorted(same):
        x, y = a[k], b[k]
        for f in sorted(set(x) & set(y)):
            matched[f] += x[f] == y[f]
    return {"shared_ids": len(same), "compared_equal": dict(matched),
            "grade_IV_both": sum(a[k]["grade"] == b[k]["grade"] == "WHO IV" for k in same),
            "observed_OS_both": sum(eligible(a[k]) and eligible(b[k]) for k in same),
            "OS_ge_30_days_both": sum(eligible(a[k], 30) and eligible(b[k], 30) for k in same)}


def baseline(d):
    t = np.array([numeric(r["OS"]) for r in d.values()])
    ages = np.array([numeric(r["age"]) for r in d.values()])
    return {"records": len(d), "sex": dict(Counter(r["sex"] for r in d.values())),
            "prs": dict(Counter(r.get("prs", "") for r in d.values())),
            "grade": dict(Counter(r["grade"] for r in d.values())),
            "events_raw": dict(Counter(r["event"] for r in d.values())),
            "complete_OS_n": sum(eligible(r) for r in d.values()),
            "age_mean_sd": [float(np.nanmean(ages)), float(np.nanstd(ages, ddof=1))],
            "OS_mean_sd_median_min_max_nfinite": [float(np.nanmean(t)), float(np.nanstd(t, ddof=1)),
                    float(np.nanmedian(t)), float(np.nanmin(t)), float(np.nanmax(t)), int(np.isfinite(t).sum())]}


def logrank(t, e, hi):
    score = variance = 0.
    for day in np.unique(t[e]):
        risk, events = t >= day, (t == day) & e
        n, d, h = risk.sum(), events.sum(), (risk & hi).sum()
        score += (events & hi).sum() - d * h / n
        if n > 1:
            variance += d * (n-d) * h * (n-h) / (n*n*(n-1))
    return math.erfc(abs(score) / math.sqrt(2*variance))


def c_index(t,e,x):
    usable = e[:,None] & (t[:,None] < t)
    s = ((x[:,None] > x) & usable).sum() + .5*((x[:,None] == x) & usable).sum()
    return float(s / usable.sum())


def auc_ipcw(t, e, x, day):
    # Marginal censoring weights; G(T-) for observed cumulative cases, controls are T>day.
    g, gminus = 1., {}
    for q in np.unique(t[t <= day]):
        gminus[q] = g
        g *= 1 - ((t == q) & ~e).sum() / (t >= q).sum()
    cases, controls = (t <= day) & e, t > day
    w = np.array([1 / gminus[q] for q in t[cases]])
    cmp = x[cases,None] - x[None,controls]
    return float(w @ ((cmp > 0) + .5*(cmp == 0)).mean(axis=1) / w.sum())


def cox(t, e, x):
    # Efron event ties; standard errors from observed information.
    x = x - x.mean(axis=0)
    groups = [(x[t >= u], x[(t == u) & e]) for u in np.unique(t[e])]
    p = x.shape[1]
    def f(b):
        grad, info = np.zeros(p), np.zeros((p,p))
        for risk, events in groups:
            shift = (risk @ b).max()
            r, d = np.exp(risk @ b - shift), np.exp(events @ b - shift)
            r0, r1, r2 = r.sum(), r @ risk, risk.T @ (r[:,None]*risk)
            d0, d1, d2 = d.sum(), d @ events, events.T @ (d[:,None]*events)
            grad += events.sum(axis=0)
            for l in range(len(events)):
                u = l / len(events)
                s0 = r0-u*d0
                s1 = (r1-u*d1)/s0
                grad -= s1
                info += (r2-u*d2)/s0 - np.outer(s1,s1)
        return grad, info
    res = root(lambda b:f(b)[0], np.zeros(p), jac=lambda b:-f(b)[1], tol=1e-9)
    grad, info = f(res.x)
    assert np.max(np.abs(grad)) < 1e-7
    b = res.x[0]
    se = np.sqrt(np.linalg.inv(info)[0,0])
    ci = np.exp(np.array([b-1.959963984540054*se, b+1.959963984540054*se]))
    return {"n": len(t), "events": int(e.sum()), "HR": math.exp(b),
            "CI95": ci.tolist(), "P_Wald": float(2*norm.sf(abs(b/se)))}


def stat_arrays(ids, clinical_rows, score):
    return (np.array([float(clinical_rows[k]["OS"]) for k in ids]),
            np.array([clinical_rows[k]["event"] == "1" for k in ids]),
            np.array([score[k] for k in ids]))


def metrics(t,e,x,threshold):
    high = x > threshold
    return {"n":len(t),"events":int(e.sum()),"low_n":int((~high).sum()),"high_n":int(high.sum()),
            "low_events":int((e & ~high).sum()),"high_events":int((e & high).sum()),
            "logrank_p":logrank(t,e,high),"harrell_C_strict_time":c_index(t,e,x),
            "IPCW_AUC_1_3_5_years":[auc_ipcw(t,e,x,year*365) for year in (1,3,5)]}


def scores(expr, mode):
    ids, g = expr
    m = np.array([g[k] for k in COEF]).T
    ok = np.isfinite(m).all(axis=1)
    if mode.startswith("log2p"):
        m = np.log2(1+m)
    if mode.endswith("z"):
        m = (m - m[ok].mean(0)) / m[ok].std(0)
    r = m @ np.array(list(COEF.values()))
    return {k:float(x) for k,x,y in zip(ids,r,ok) if y}


def do_run(args):
    with ThreadPoolExecutor(max_workers=10) as pool:
        dj = {k:pool.submit(clinical, *k, args.cache) for k in CLIN_SHA}
        ej = {k:pool.submit(expression, k, args.cache) for k in EXPR}
        c = {k:f.result() for k,f in dj.items()}
        x = {k:f.result() for k,f in ej.items()}
    for d in CLIN:
        assert set(c[CUR,d]) == set(c[OLD,d])
    shared = {d: set(c[CUR,d]) & set(c[CUR, "325" if d == "301" else "301"]) for d in EXPR}
    for d in EXPR:
        assert set(c[CUR,d]) == set(x[d][0])
    if args.crosswalk:
        with args.crosswalk.open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["array_CGGA_ID","sequence_CGGA_ID","sequence_series","grade_IV_both",
                        "OS_and_event_match_raw_20200506","both_endpoint_rows_20200506"])
            a = c[CUR,"301"]
            for d in ("325","693"):
                b = c[CUR,d]
                for k in sorted(set(a)&set(b)):
                    w.writerow([k,k,d,int(a[k]["grade"]==b[k]["grade"]=="WHO IV"),
                        int((a[k]["OS"],a[k]["event"])==(b[k]["OS"],b[k]["event"])),
                        int(eligible(a[k]) and eligible(b[k]))])
    result = {"versions":{v:{d:baseline(c[v,d]) for d in CLIN} for v in (CUR,OLD)},
              "pairwise":{v:{a+"_"+b:overlap(c[v,a],c[v,b]) for a,b in combinations(CLIN,2)}
                          for v in (CUR,OLD)},
              "zheng_fixed_formula":{}, "wang_icos_array":{}}
    assert result["pairwise"][CUR]["301_325"]["shared_ids"]==84
    assert result["pairwise"][CUR]["301_693"]["shared_ids"]==14
    assert result["pairwise"][CUR]["325_693"]["shared_ids"]==0
    for v in (CUR,OLD):
        for d, modes in (("301",("native","z")),("325",("native","z","log2p","log2pz"))):
            cc=c[v,d]
            for mode in modes:
                score = scores(x[d],mode)
                ids = sorted(k for k in cc if k in score and eligible(cc[k]))
                t,e,s = stat_arrays(ids,cc,score)
                outside=np.array([k not in shared[d] for k in ids])
                threshold=float(np.median(s))
                result["zheng_fixed_formula"][v+"_"+d+"_"+mode]={
                    "shared_endpoint_n":int((~outside).sum()),"fixed_full_group_median":threshold,
                    "all":metrics(t,e,s,threshold),
                    "disjoint_ids":metrics(t[outside],e[outside],s[outside],threshold)}
        # Frozen rank-scale cutoff from the training cohort, then played into array.
        # SCC: standardize features platform-wise before scoring; diagnose scale transfer, not publisher thresholds.
        modes={"325":"log2pz","301":"z"}
        for d in modes:
            if d=="325":
                s=scores(x[d],modes[d]); train=c[v,d]
                threshold=float(np.median([s[k] for k in s if eligible(train[k])]))
            else:
                s=scores(x[d],modes[d]); array=c[v,d]
                ids=sorted(k for k in s if eligible(array[k]))
                t,e,rx=stat_arrays(ids,array,s)
                keep=np.array([k not in shared[d] for k in ids])
                result["zheng_fixed_formula"][v+"_301_z_training_median"]={
                    "shared_endpoint_n":int((~keep).sum()),"frozen_325_log2z_median":threshold,
                    "all":metrics(t,e,rx,threshold),
                    "disjoint_ids":metrics(t[keep],e[keep],rx[keep],threshold)}
        cases=c[v,"301"]
        score=dict(zip(x["301"][0], x["301"][1]["ICOS"]))
        ids=sorted(k for k in cases if eligible(cases[k],30) and np.isfinite(score[k])
                   and np.isfinite(numeric(cases[k]["age"]))
                   and cases[k]["idh"] in {"Mutant","Wildtype"}
                   and cases[k]["grade"] in {"WHO II","WHO III","WHO IV"})
        vv={}
        for label, idx in (("all",ids),("disjoint_ids",[k for k in ids if k not in shared["301"]])):
            t,e,s=stat_arrays(idx,cases,score)
            design=np.array([[r,numeric(cases[k]["age"]),cases[k]["grade"]=="WHO III",
                             cases[k]["grade"]=="WHO IV",cases[k]["idh"]=="Wildtype"] for k,r in zip(idx,s)])
            vv[label]=cox(t,e,design)
        result["wang_icos_array"][v]=vv
    print(json.dumps(result,indent=2,sort_keys=True,allow_nan=False))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",type=Path)
    p.add_argument("--crosswalk",type=Path)
    args=p.parse_args()
    if args.cache:
        args.cache.mkdir(parents=True,exist_ok=True)
    do_run(args)
