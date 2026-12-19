#!/usr/bin/env python3
"""Exact grid audit for Tao et al. (2022) gait model; only published aggregates."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations_with_replacement
from fractions import Fraction
import hashlib
import json
from math import comb, lcm
from pathlib import Path
import re
import subprocess
from urllib.request import Request, urlopen

TABLES = [["table5","free","HC-aMCI","0.6235","0.6083","0.6366","0.5765"],["table5","free","HC-AD","0.8111","0.8889","0.8167","0.8889"],["table5","free","aMCI-AD","0.8615","0.8333","0.8154","0.7857"],["table5","7","HC-aMCI","0.6477","0.6286","0.6373","0.6068"],["table5","7","HC-AD","0.8389","0.9167","0.8361","0.8750"],["table5","7","aMCI-AD","0.8308","0.8125","0.7692","0.8095"],["table5","100","HC-aMCI","0.6837","0.6958","0.7170","0.7429"],["table5","100","HC-AD","0.8389","0.9000","0.7417","0.7778"],["table5","100","aMCI-AD","0.8000","0.8500","0.7538","0.8000"],["table6","free","HC-AD","0.8583","0.9000","0.8111","0.7917"],["table6","free","aMCI-AD","0.8769","0.9333","0.8461","0.8125"],["table6","7","HC-AD","0.9056","0.9444","0.9056","0.9444"],["table6","7","aMCI-AD","0.8769","0.8173","0.8308","0.8667"],["table6","100","HC-AD","0.8583","0.8750","0.8194","0.8333"],["table6","100","aMCI-AD","0.8462","0.8667","0.7692","0.7813"]]
TOTALS = {"HC-aMCI": (88, 33), "HC-AD": (43, 10), "aMCI-AD": (65, 10)}
PDF_URL = "https://docs.cn-healthcare.com/sharedoc/src_files/20221102/7caf78e3ccdad39fe011b3d6aee0cb7f.pdf"
PDF_SHA = "f17d5c166b484912908cb1ca8303cd2ddb3722e4b4751bc3843ddbde83f39e57"


def interval(q, denom):
    """Inclusive integer numerator range for nearest 4-place printing."""
    i = int(q.replace(".", ""))
    low = ((2*i - 1)*denom + 19999) // 20000
    high = ((2*i + 1)*denom + 19999) // 20000 - 1
    return low, high


def columns(group, metric):
    a, b = (3, 5) if metric == "accuracy" else (4, 6)
    return [(f"{rec[0]}_{rec[1]}_{model}", rec[j])
            for rec in TABLES if rec[2] == group
            for model, j in (("RF", a), ("GBDT", b))]


def match_acc(q, n, k, repeats=1, trunc=False):
    a, qhi = divmod(n, k)
    b, qlo = a + 1, k-qhi
    den = k*repeats*lcm(a, b) if qhi else k*repeats*a
    i = int(q.replace(".", ""))
    lo, hi = (((i*den+9999)//10000, ((i+1)*den+9999)//10000-1)
              if trunc else interval(q, den))
    aa = den // (k*repeats*a)
    bb = den // (k*repeats*b) if qhi else 1
    witness = []
    for c in range(qlo*a*repeats+1):
        dmin = max(0, (lo-aa*c+bb-1)//bb)
        dmax = min(qhi*b*repeats, (hi-aa*c)//bb)
        witness.extend((c,d,aa*c+bb*d) for d in range(dmin,dmax+1))
    return den, witness


def extend(bits, step, length):
    """Union all shifts 0, step,..., length*step; exact using binary blocks."""
    block = 1
    while length:
        more = min(block, length)
        bits |= bits << (more*step)
        length -= more
        block *= 2
    return bits


def test_interval(bits, q, denom):
    lo,hi = interval(q,denom)
    return lo <= hi and bool((bits >> lo) & ((1 << (hi-lo+1))-1))


def roc_bits(products):
    # For positive=case / negative=reference pairs, each twice-area count is attainable.
    u = [2*x for x in products]
    D0 = lcm(*u)
    bits = 1
    for v in u:
        bits = extend(bits, D0//v, v)
    return bits, len(u)*D0


def partitions(n, p, k):
    lo, hi = n//k, n//k+1
    nh, nl = n%k, k-n%k
    options = defaultdict(list)
    for a in combinations_with_replacement(range(1,hi),nh):
        if sum(a) < p:
            options[sum(a)].append(a)
    for b in combinations_with_replacement(range(1,lo),nl):
        for a in options[p-sum(b)]:
            yield b+a, (lo,)*nl+(hi,)*nh


def auc_summary(g, n, p, k):
    cols = columns(g, "auc")
    scenarios = list(partitions(n,p,k))
    passing = []
    best = 0
    stratified_matches = []
    for vp, sizes in scenarios:
        vn = tuple(s-a for s,a in zip(sizes,vp))
        bits, D = roc_bits([a*b for a,b in zip(vp,vn)])
        matches = [name for name,q in cols if test_interval(bits,q,D)]
        if len(matches)>best:
            best = len(matches)
        if len(matches)==len(cols):
            passing.append(list(vp))
        if max(vp)-min(vp)<=1 and max(vn)-min(vn)<=1:
            stratified_matches.append(dict(AD=vp,test_size=sizes,matches=len(matches),denominator=D))
    return {
        "tested_partitions_up_to_same_size_permutation": len(scenarios),
        "best_AUC_cell_count_any_one_partition": best,
        "all_AUC_compatible_AD_distributions": passing,
        "stratified": stratified_matches,
        "n_AUC_cells": len(cols)
    }


def joint_macro(p, m, errors, q):
    """Sensitivity feasibility with a fixed class division, count and mean AUC."""
    D0 = lcm(*(2*a*b for a,b in zip(p,m)))
    D = D0*len(p)
    dp = {(0,0): 1}
    for a,b in zip(p,m):
        nxt = defaultdict(int)
        step = D0//(2*a*b)
        for (before_e,before_tp), bits in dp.items():
            for fn in range(a+1):
                for fp in range(min(errors-before_e-fn,b)+1):
                    tp,tn = a-fn,b-fp
                    lo,hi = 2*tp*tn, 2*(a*b-fn*fp)
                    nxt[(before_e+fn+fp,before_tp+tp)] |= extend(bits<<(lo*step),step,hi-lo)
        dp=nxt
    return [t for (e,t),bits in sorted(dp.items()) if e==errors and test_interval(bits,q,D)]


def verify_publisher_pdf(raw):
    assert hashlib.sha256(raw).hexdigest() == PDF_SHA, "use the frozen typeset PDF"
    text = subprocess.run(["pdftotext","-layout","-","-"],input=raw,check=True,
                          stdout=subprocess.PIPE).stdout.decode()
    pages = text.split("\f")
    assert "10 倍交叉验证评估每个模型" in pages[2]
    assert "10 倍交叉验证方法得到最佳特征子" in pages[3]
    assert re.search(r"均在\s*0\.700\s*0",pages[3])
    rows = []
    anchor = r"(HC|aMCI)\s*组\s*/\s*(AD|aMCI)\s*组" + 4*r"\s+(0\.\d{3}\s*\d)"
    for p in (pages[4],pages[6]):
        for m in re.finditer(anchor,p):
            a,b = m.group(1,2)
            vals = [re.sub(r"\s+","",v) for v in m.group(3,4,5,6)]
            rows.append([a+"-"+b]+vals)
    assert rows == [r[2:] for r in TABLES], (len(rows),len(TABLES))


def audit():
    by_group = {}
    combined = {"n":0,"once_5":0,"once_10":0,"pooled":0}
    overall_unequal = {}
    just_once = {}
    for g,(n,p) in TOTALS.items():
        vals = columns(g,"accuracy")
        out = {}
        for k in [1,5,10]:
            rows = {}
            for label,q in vals:
                den, wh = match_acc(q,n,k)
                rows[label] = {"as_printed":q, "numerators":sorted(set(a[2] for a in wh))}
            out[str(k)] = {"raw_grid_denominator":den,"matching":sum(bool(i["numerators"]) for i in rows.values()),"cells":rows}
        out["n_accuracy_cells"] = len(vals)
        out["five_truncation_matches"] = sum(bool(match_acc(v,n,5,trunc=True)[1]) for _,v in vals)
        out["accuracy_match_counts_by_fold_2_through_43"] = {
            str(k):sum(bool(match_acc(v,n,k)[1]) for _,v in vals) for k in range(2,44)
        }
        just_once[g] = out["accuracy_match_counts_by_fold_2_through_43"]
        out["accuracy_match_counts_for_10_equal_repetitions_of_10_fold"] = sum(bool(match_acc(v,n,10,repeats=10)[1]) for _,v in vals)
        out["accuracy_match_counts_for_50_equal_repetitions_of_10_fold"] = sum(bool(match_acc(v,n,10,repeats=50)[1]) for _,v in vals)
        if g in ("HC-AD","aMCI-AD"):
            out["unweighted_macro_auc"] = {str(k):auc_summary(g,n,p,k) for k in (5,10)}
        by_group[g] = out
        combined["n"] += len(vals)
        for key,k in (("pooled","1"),("once_5","5"),("once_10","10")):
            combined[key]+=out[k]["matching"]
    overall_unequal = [k for k in range(2,44)
        if just_once["HC-aMCI"][str(k)]==6 and just_once["HC-AD"][str(k)]==12]
    assert combined == {"n":30,"once_5":29,"once_10":1,"pooled":12}
    assert overall_unequal == [5]
    assert by_group["HC-AD"]["unweighted_macro_auc"]["10"]["best_AUC_cell_count_any_one_partition"]==7
    assert by_group["aMCI-AD"]["unweighted_macro_auc"]["10"]["best_AUC_cell_count_any_one_partition"]==6
    assert by_group["aMCI-AD"]["unweighted_macro_auc"]["5"]["all_AUC_compatible_AD_distributions"]==[[1,1,1,2,5]]
    # In the 5-equal-fold aMCI/AD scenario, maximum printed accuracy fixes 57 correct out of 65.
    assert match_acc("0.8769",65,5)[1] == [(57,0,57)]
    assert match_acc("0.8461",65,5)[1] == []
    assert match_acc("0.8461",65,5,trunc=True)[1] == [(55,0,55)]
    V=(1,1,1,2,5)
    M=tuple(13-v for v in V)
    t3 = joint_macro(V,M,8,"0.9333")
    t7 = joint_macro(V,M,8,"0.8173")
    assert t3==list(range(2,11)) and t7==list(range(2,10))
    # Positive control: one positive and one negative have exactly all half-pair AUCs.
    q,d=roc_bits([1])
    assert [test_interval(q,s,d) for s in ("0.0000","0.5000","1.0000","0.5001")] == [True,True,True,False]
    # Small equal folds: with two blocks of size 2, conventional 2-fold ACC has quarter increments.
    assert [bool(match_acc(s,4,2)[1]) for s in ("0.7500","0.7501")] == [True,False]
    return {
        "diagnostic_group":by_group,
        "one_pass_accuracy_cells":combined,
        "fold_counts_2_through_43_matching_all_18_unequal_size_group_cells":overall_unequal,
        "balanced_5_fold_headline_aMCI_vs_AD": {
            "published_RF_accuracy": "0.8769",
            "total_correct_N": [57,65],
            "always_aMCI_correct_N": [55,65],
            "AD_true_positive_range_using_acc_only": [2,10],
            "AD_true_positive_eligible_with_all_aMCI_AD_AUC_implied_5_fold_topology":{
                "free_AUC_0.9333":t3, "dual_7_AUC_0.8173":t7},
        },
        "HC_aMCI_text_ceiling_and_table5_GBDT_backwards_100": {
            "body_claim_both_below":"0.7000","table_accuracy":"0.7170","table_AUC":"0.7429"}
    }


def main():
    p=ArgumentParser(description=__doc__)
    group=p.add_mutually_exclusive_group()
    group.add_argument("--publisher-pdf",type=Path,help="validate table inputs against frozen local typeset PDF")
    group.add_argument("--verify-online-pdf",action="store_true",help="download and verify the archived typeset PDF")
    a=p.parse_args()
    if a.publisher_pdf:
        verify_publisher_pdf(a.publisher_pdf.read_bytes())
    if a.verify_online_pdf:
        with urlopen(Request(PDF_URL,headers={"User-Agent":"Mozilla/5.0"}),timeout=30) as f:
            verify_publisher_pdf(f.read())
    print(json.dumps(audit(),indent=2,ensure_ascii=False,sort_keys=True))


if __name__=="__main__":
    main()
