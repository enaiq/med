#!/usr/bin/env python3
"""Reproduce the audit from typeset aggregate cells. Standard library, offline."""
import argparse
from fractions import Fraction as F
from itertools import combinations
import json
import math
from pathlib import Path
import sys


def rates(q):
    tp, fp, fn, tn = q
    sens, spec = tp/(tp+fn), tn/(tn+fp)
    exp = ((tp+fp)*(tp+fn)+(tn+fn)*(tn+fp))/(sum(q)**2)
    observed = (tp+tn)/sum(q)
    return {"accuracy": observed, "sensitivity": sens, "specificity": spec,
            "PPV": tp/(tp+fp) if tp+fp else None,
            "NPV": tn/(tn+fn) if tn+fn else None,
            "J": sens+spec-1, "BA": (sens+spec)/2,
            "kappa": (observed-exp)/(1-exp)}


def good(p, target, digits, scale=1):
    return abs(F(p)*scale-F(str(target))) <= F(1, 2*10**digits)


def picks(n, printed, digits=2, scale=100):
    c = F(str(printed))*n/scale
    tol = F(n, 2*scale*10**digits)
    return list(range(max(0, math.ceil(c-tol)), min(n, math.floor(c+tol))+1))


def exact_p(n, delta):
    if n == 0:
        return 1.0
    k = (n-delta)//2
    return float(min(F(1), F(2*sum(math.comb(n, i) for i in range(k+1)), 2**n)))


def paired(n, a, b, target=None):
    delta = abs(a-b)
    max_d = min(a+b, 2*n-a-b)
    ds = list(range(delta, max_d+1, 2))
    chi = [delta**2/d if d else 0 for d in ds]
    yates = [max(0, delta-1)**2/d if d else 0 for d in ds]
    return {"n": n, "first_success": a, "second_success": b,
            "discordants_range": [ds[0], ds[-1]], "tables": len(ds),
            "exact_P_range": [exact_p(ds[0], delta), exact_p(ds[-1], delta)],
            "uncorrected_chi_square_range": [min(chi), max(chi)],
            "yates_chi_square_range": [min(yates), max(yates)],
            "minimum_uncorrected_P": math.erfc(math.sqrt(max(chi)/2)),
            "minimum_yates_P": math.erfc(math.sqrt(max(yates)/2)),
            "rounded_printed_uncorrected_matches": None if target is None else
                sum(good(x, target, 3) for x in chi),
            "rounded_printed_yates_matches": None if target is None else
                sum(good(x, target, 3) for x in yates)}


def crosstab(rows):
    t = [sum(col) for col in zip(*rows)]
    n = sum(t)
    return sum(F((n*x-sum(row)*tot)**2, n*sum(row)*tot)
               for row in rows for x, tot in zip(row, t) if tot)


def ordinal(ben, mal):
    cumulative = 0
    u2 = 0
    for b, m in zip(ben, mal):
        u2 += m*(2*cumulative+b)
        cumulative += b
    return F(u2, 2*sum(ben)*sum(mal))


def cells(ben, mal, i):
    return [sum(mal[i:]), sum(ben[i:]), sum(mal[:i]), sum(ben[:i])]


def metric_rows(q):
    tp, fp, fn, tn = q
    return {"accuracy": [tp+tn, fp+fn], "sensitivity": [tp, fn],
            "specificity": [tn, fp], "PPV": [tp, fp], "NPV": [tn, fn]}


def jun(a):
    hospital_totals = list(map(sum, zip(*a["hospitals_table_1_n_benign_malignant"])))
    systems = {}
    chosen = []
    keys = a["table_4_metric_order"][:-1]
    for g in a["systems"]:
        b, m = g["benign"], g["malignant"]
        assert [sum(b)+sum(m),sum(b),sum(m)] == hospital_totals
        auc = ordinal(b, m)
        v = []
        matched = []
        for i, label in enumerate(g["categories"]):
            q = cells(b, m, i)
            r = rates(q)
            v.append({"minimum_positive_grade": label, "cells": q, "metrics": r})
            if all(good(r[k], g["published"][j], 3) for j,k in enumerate(keys)):
                matched.append(v[-1])
        assert len(matched) == 1 and good(auc, g["published"][-1], 3)
        chosen.append(matched[0]["cells"])
        systems[g["name"]] = {
            "ordinal_auc": auc, "all_cutoffs": v, "published_threshold_match": matched[0],
            "max_youden": max(v, key=lambda x: x["metrics"]["J"])}
    printed = a["table_4_statistic_row_printed_chi_square"]
    r1, r2 = map(metric_rows, chosen)
    independent_chi = {k: crosstab([r1[k], r2[k]]) for k in keys}
    pairs = {k: paired(sum(r1[k]),r1[k][0],r2[k][0],printed[i])
             for i,k in enumerate(keys[:3])}
    assert abs(r1["accuracy"][0]-r2["accuracy"][0]) == 5
    assert pairs["accuracy"]["exact_P_range"][0] == .0625
    assert pairs["specificity"]["yates_chi_square_range"][0] > printed[2]
    return {"n_benign_malignant": hospital_totals, "systems": systems,
            "chi1_P_for_printed_statistic": [math.erfc(math.sqrt(v/2)) for v in printed],
            "normal_P_for_printed_auc_statistic": math.erfc(printed[-1]/math.sqrt(2)),
            "conditional_independent_pearson": independent_chi, "paired": pairs}


def partitions(n, size):
    if size == 1:
        yield [n]
    else:
        for k in range(n+1):
            for sub in partitions(n-k, size-1):
                yield [k]+sub


def weimin(a):
    sys = {}
    listed = []
    for g in a["systems"]:
        b, m = g["benign"], g["malignant"]
        t = g["table_5_percentages"]
        comb = [[tp, a["benign"]-tn, a["malignant"]-tp, tn]
                for tp in picks(a["malignant"], t[0]) for tn in picks(a["benign"], t[1])]
        assert len(comb) == 1
        q = comb[0]
        r = rates(q)
        assert good(r["PPV"],t[2],2,100) and good(1-r["NPV"],t[3],2,100)
        ordinary = [rates(cells(b,m,i))["J"] for i in range(len(b))]
        i = max(range(len(b)), key=lambda i: ordinary[i])
        listed.append(q)
        sys[g["name"]] = {"sum_benign_malignant":[sum(b),sum(m)],
                          "table_4_ordinal_auc":ordinal(b,m), "table_4_pearson":crosstab([b,m]),
                          "table_4_max_Youden_threshold":g["categories"][i],
                          "table_4_at_its_max_Youden_cells":cells(b,m,i),
                          "table_5_unique_cells":q, "table_5_reconstructed_metrics":r,
                          "table_5_1_minus_NPV":1-r["NPV"]}
    g = a["systems"][1]
    missing = a["benign"]-sum(g["benign"])
    i = g["categories"].index("4C")
    res=[]
    for part in partitions(missing, len(g["benign"])):
        b = [u+v for u,v in zip(g["benign"],part)]
        m = g["malignant"]
        res.append((ordinal(b,m),crosstab([b,m]),cells(b,m,i)[3]))
    assert len(res)==210
    aux = {"partitions":len(res),
           "only_add_benign_records_auc_range":[min(x[0] for x in res),max(x[0] for x in res)],
           "only_add_benign_records_pearson_range":[min(x[1] for x in res),max(x[1] for x in res)],
           "only_add_benign_records_auc_rounding_matches":
               sum(good(x[0],g["reported_classification_auc"],3) for x in res),
           "only_add_benign_records_pearson_rounding_matches":
               sum(good(x[1],g["reported_crosstab_pearson"],3) for x in res),
           "only_add_benign_records_and_match_table_5_TN_auc_rounding_matches":
               sum(good(x[0],g["reported_classification_auc"],3) and x[2]==listed[1][3] for x in res)}
    assert aux["only_add_benign_records_pearson_rounding_matches"] == 0
    independent = {k:crosstab([metric_rows(x)[k] for x in listed]) for k in a["table_5_metric_order"]}
    assert all(good(x,v,3) for x,v in zip(independent.values(),a["table_5_chi_square"]))
    return {"systems":sys,"category_add_only_sensitivity":aux,
            "table_5_independent_pearson":independent,
            "table_5_independent_P":{k:math.erfc(math.sqrt(x/2)) for k,x in independent.items()},
            "delong_z_two_sided_normal_P":[math.erfc(x/math.sqrt(2)) for x in a["delong_score_vs_grade_Z"]]}


def he(a):
    names = a["classifiers"]
    raw = a["table_4_cells"]
    ms = [rates(q) for q in raw]
    for j,x in enumerate(ms):
        assert good(x["BA"],a["table_6_auc"][j],3)
        assert good(x["kappa"],a["reported_kappa"][j],3)
    mr = [metric_rows(q) for q in raw]
    chi = {k:crosstab([x[k] for x in mr]) for k in ("sensitivity","specificity","PPV","NPV")}
    assert all(good(x,y,3) for x,y in zip(chi.values(),a["table_5_chi_square"]))
    p = [math.exp(-x/2) for x in chi.values()]
    cap = a["manual_4A_net_score"]+a["one_negative_indicator_at_most"]
    scores = []
    for k in range(cap+1,len(a["feature_counts_malignant"])+1):
        sub = max(combinations(zip(a["feature_count_order"],a["feature_counts_malignant"]),k),
                  key=lambda x:sum(n for _,n in x))
        s = sum(n for _,n in sub)
        lower = max(0,math.ceil((s-cap*a["malignant"])/(k-cap)))
        scores.append({"features":[x for x,_ in sub],"feature_count_sum":s,
                       "minimum_raw_score_above_1":lower})
    assert max(x["minimum_raw_score_above_1"] for x in scores)==50
    w = []
    for name,b,se,printed_p,upper,lower in a["table_3_regression"]:
        w.append({"variable":name,"published_P":printed_p,"published_CI_low_high":[lower,upper],
                  "ordinary_Wald_P":math.erfc(abs(b/se)/math.sqrt(2)),
                  "ordinary_Wald_CI":[b-1.959963984540054*se,b+1.959963984540054*se]})
    return {"raw_count_bounds":scores,
            "binary_metrics":dict(zip(names,ms)),
            "three_group_independent_chi_square":chi,
            "three_group_independent_P":dict(zip(chi,p)),
            "pair_bounds_joint_vs_single":{
                 nm:{k:paired(sum(mr[j][k]),mr[2][k][0],mr[j][k][0])
                     for k in ("accuracy","sensitivity","specificity")}
                 for j,nm in enumerate(names[:-1])},
            "conditional_regression_checks":w}


def mao(a):
    out=[]
    for n,t in zip(a["n_by_group"],a["published_percentages"]):
        pre, match = [], []
        for m in range(1,n):
            b = n-m
            for tp in picks(m,t[0]):
                for tn in picks(b,t[1]):
                    q=[tp,b-tn,m-tp,tn]
                    pre.append(q)
                    r=rates(q)
                    if all(r[k] is not None and good(r[k],v,2,100)
                           for k,v in zip(a["order"][2:],t[2:])):
                        match.append(q)
        assert len(match)==1
        out.append({"n":n,"SeSp_matches":pre,"all_five_metrics_match":match})
    return out


def clean(x):
    if isinstance(x,dict): return {k:clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)): return [clean(v) for v in x]
    if isinstance(x,(float,F)): return float(format(float(x),".13g"))
    return x


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stdin",action="store_true")
    args=p.parse_args()
    data=json.load(sys.stdin) if args.stdin else json.loads(
        (Path(__file__).resolve().parent/"aggregate-inputs.json").read_text(encoding="utf-8"))
    result={k:f(data[k]) for k,f in [
        ("jun_li_2023",jun),
        ("weimin_li_2025",weimin),
        ("he_2024",he),
        ("mao_2021",mao)]}
    print(json.dumps(clean(result),ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False))


if __name__=="__main__":
    main()
