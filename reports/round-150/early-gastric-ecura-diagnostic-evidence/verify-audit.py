#!/usr/bin/env python3
"""Recalculate aggregate publication comparisons; no network or personal rows."""

import json
import sys
from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb, erfc, exp, log, sqrt, prod
from pathlib import Path

if "--stdin" in sys.argv:
    data = json.load(sys.stdin)
else:
    data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))


def rend(x, p):
    step = 0.5 * 10 ** (-p)
    return x - step, x + step


def overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def possible_count(n, pct, decimals=1):
    lo, hi = rend(pct, decimals)
    return [k for k in range(n + 1) if lo <= 100 * k / n < hi]


@lru_cache(maxsize=None)
def parts(k, n):
    if n == 1:
        return [(k,)]
    return [(i,) + js for i in range(k + 1) for js in parts(k - i, n - 1)]


def conditional_table(n, x):
    e = sum(x)
    N = sum(n)
    den = comb(N, e)
    obs = prod(comb(a, b) for a, b in zip(n, x))
    pn = sum(prod(comb(a, b) for a, b in zip(n, ys))
             for ys in parts(e, len(n))
             if all(a >= b for a, b in zip(n, ys))
             and prod(comb(a, b) for a, b in zip(n, ys)) <= obs)
    expected = [a * e / N for a in n]
    chi = sum((i - p) ** 2 * (1 / p + 1 / (a - p))
              for a, p, i in zip(n, expected, x))
    p_chi = exp(-chi / 2) if len(n) == 3 else erfc(sqrt(chi / 2))
    return {"rate": [b / a for a, b in zip(n, x)], "pearson_stat": chi, "pearson_p": p_chi,
            "fisher_probability_ordered_p": pn / den, "expected_events": expected}


def classify(r, z):
    # Finite textual examples: one score-free branch contrast, otherwise standard features.
    h, d, a = z["hist"], z["depth"], z["size_cm"]
    if d == "T1a":
        base = ((not z["ul"] and (h == "differentiated" or a <= 2))
                or (z["ul"] and h == "differentiated" and a <= r["ulcerated_differentiated_pT1a_max_cm"]))
        tag = "A"
    elif d == "SM1":
        base = h == r["sm1_dominant"] and a <= r["sm1_upto_cm"]
        if r["explicit_sm1_undiff_component_exception"] and z.get("undiff_in_sm", False):
            base = False
        tag = "B"
    else:
        base, tag = False, "C2"
    if base and not z.get("hm") and not z.get("vm"):
        return tag
    if base and h == "differentiated" and (z.get("hm") or z.get("vm")):
        if z.get("vm"):
            return "C1" if r["c1_explicit_single_vm_positive_subsection"] and not z.get("hm") else "C2"
        return "C1"
    return "C2"


def exact_cp(k, n, alpha=.05):
    def bracket(low):
        a, b = 0., 1.
        indices = range(k, n+1) if low else range(k+1)
        for _ in range(68):
            p = (a+b)/2
            t = sum(comb(n,j) * p**j * (1-p)**(n-j) for j in indices)
            if (t < alpha/2) == low:
                a = p
            else:
                b = p
        return (a+b)/2
    return [bracket(True) if k else 0., bracket(False) if k < n else 1.]


def logits(odds, lo, hi):
    a, l, h = rend(odds, 2), rend(lo, 2), rend(hi, 2)
    sh = [a[0] ** 2 / l[1], a[1] ** 2 / l[0]]
    se = (log(odds) - log(lo)) / 1.96
    return {"wald_implied_or_from_ends": sqrt(lo * hi), "upper_given_or_lower": odds**2/lo,
            "upper_range_from_print_rounding": sh,
            "upper_matches_as_printed": overlap(sh, h),
            "upper_matches_if_times_ten": overlap(sh, [10 * q for q in h]),
            "p_from_lower_and_or_under_wald": erfc(abs(log(odds)/se)/sqrt(2))}


def wald(b, s, chi, p, odds, lo, hi):
    br, sr, cr = rend(b, 3), rend(s, 3), rend(chi, 3)
    b0, b1 = sorted(map(abs, br))
    wr = [(b0/sr[1])**2, (b1/sr[0])**2]
    parr = [erfc(sqrt(wr[1]/2)), erfc(sqrt(wr[0]/2))]
    return {"direct_chi": (b/s)**2, "chi_possible_interval": wr,
            "chi_rounding_compatible": overlap(wr, cr),
            "direct_p": erfc(abs(b/s)/sqrt(2)),
            "p_range_from_b_se_rounding": parr,
            "p_from_printed_chi": erfc(sqrt(chi/2)),
            "rounded_exp_b_range": [exp(br[0]), exp(br[1])],
            "ordinary_central_ci": [exp(b-1.96*s), exp(b+1.96*s)],
            "se_implied_by_ci": log(hi/lo)/(2*1.96)}


def age_f(n, m, sd, target):
    N = sum(n)
    pairs = [(i, j) for i in range(len(n)) for j in range(i)]
    df1, df2 = len(n)-1, N-len(n)
    assert df1 == 2
    b = sum(n[i]*n[j]*(m[i]-m[j])**2/N for i,j in pairs)
    b_lo = sum(n[i]*n[j]*max(0., abs(m[i]-m[j])-.01)**2/N for i,j in pairs)
    b_hi = sum(n[i]*n[j]*(abs(m[i]-m[j])+.01)**2/N for i,j in pairs)
    term = lambda shift: sum((a-1)*(s+shift)**2 for a,s in zip(n,sd))
    ratio = lambda num,den: num/df1/(den/df2)
    f = ratio(b,term(0))
    fb = [ratio(b_lo,term(.005)),ratio(b_hi,term(-.005))]
    ftail = lambda t: (df2/(df2+2*t))**(df2/2)
    return {"F": f, "p": ftail(f), "F_range_full_rounding_bound": fb,
            "p_range_full_rounding_bound": [ftail(fb[1]),ftail(fb[0])],
            "printed_F_implies_p": ftail(target),
            "SD_low_implied_if_keep_other_displayed_fields": sqrt((b*df2/(df1*target) -
                           sum((a-1)*s*s for a,s in zip(n[1:],sd[1:])))/(n[0]-1))}


def or_rr(n0, e0, n1, e1):
    odds = e1*(n0-e0)/(e0*(n1-e1))
    rr = (e1/n1)/(e0/n0)
    se = sqrt(sum(1/k for k in (e1,n1-e1,e0,n0-e0)))
    return {"odds_ratio": odds, "risk_ratio": rr, "odds_to_risk_ratio_multiplier": odds/rr,
            "OR_wald_CI": [exp(log(odds)-1.96*se),exp(log(odds)+1.96*se)],
            "OR_wald_p": erfc(abs(log(odds)/se)/sqrt(2))}


def auc_from_margins(a,b):
    return sum(v*(2*sum(b[:i])+b[i]) for i,v in enumerate(a))/(2*sum(a)*sum(b))


@lru_cache(maxsize=None)
def exact_auc_rank(m, u2obs, z):
    N = sum(m); W = z*(N-z)
    step = 0
    dp = [Counter() for _ in range(z+1)]; dp[0][0] = 1
    for siz in m:
        if siz == 0:
            continue
        rank2 = 2*step+siz+1
        dd = [Counter() for _ in range(z+1)]
        for j in range(z+1):
            for x in range(min(siz,z-j)+1):
                ways = comb(siz,x)
                for k,w in dp[j].items():
                    dd[j+x][k+x*rank2] += w*ways
        dp = dd
        step += siz
    denom = comb(N,z)
    assert sum(dp[z].values()) == denom
    return sum(w for R,w in dp[z].items() if abs(R-z*(z+1)-W) >= abs(u2obs-W))/denom


def fu_score_sensitivity(f):
    ds = f["metastasis_in_surgery"]
    base = f["surgery_n"]
    ns = [a-b for a,b in zip(base,ds)]
    bins = [[0,1],[2,3,4],[5,6,7]]
    alln = f["cohort_n"]
    ws = [1,1,1,1,3]
    sums = [sum(x*y for x,y in zip(m,ws)) for m in f["five_score_feature_margins_size_sm2_vm_venous_lymph"]]
    # Necessary cohort-level constraints only, using sum of score points and lymphatic minima.
    # Keep every surgical score histogram satisfying these bounds; no claim all are patient realizable.
    possible_cohort = []
    for i,g in enumerate(bins):
        lymph = f["five_score_feature_margins_size_sm2_vm_venous_lymph"][i][-1]
        gs = [x for x in parts(alln[i],len(g))
              if sum(a*b for a,b in zip(g,x)) == sums[i]
              and sum(b for a,b in zip(g,x) if a >= 3) >= lymph
              and (i != 1 or x[-1]>=f["mid_lymph_and_venous_positive"])]
        assert gs
        possible_cohort.append(gs)
    nd, nn = sum(ds), sum(ns)
    targettp, targetfp = round(f["roc_sens"]*nd), round((1-f["roc_spec"])*nn)
    uvals = [x for x in range(2*nd*nn+1) if round(x/(2*nd*nn),3)==f["auc_printed"]]
    assert len(uvals) == 1
    u2 = uvals[0]
    auc = u2/(2*nd*nn)
    ans = {}
    for cut in (3,4):
        exacts, wz = [],[]
        for at in product(*[parts(k,len(c)) for k,c in zip(ds,bins)]):
            a = sum(at,())
            if sum(a[cut:]) != targettp: continue
            for bt in product(*[parts(k,len(c)) for k,c in zip(ns,bins)]):
                b = sum(bt,())
                if sum(b[cut:]) != targetfp: continue
                if any(sum(a[t:])*nn - sum(b[t:])*nd > targettp*nn-targetfp*nd for t in range(len(a)+1)):
                    continue
                ax = [2*sum(b[:i])+b[i] for i in range(len(a))]
                if sum(x*y for x,y in zip(a,ax)) != u2: continue
                if any(not any(all(ax+bx<=u for ax,bx,u in zip(aa,bb,m)) for m in v)
                       for aa,bb,v in zip(at,bt,possible_cohort)):
                    continue
                bx = [2*sum(a[i+1:])+a[i] for i in range(len(a))]
                v = (sum(w*(x/(2*nn)-auc)**2 for w,x in zip(a,ax))/((nd-1)*nd)
                     +sum(w*(x/(2*nd)-auc)**2 for w,x in zip(b,bx))/((nn-1)*nn))
                wz.append(erfc((auc-.5)/sqrt(v)/sqrt(2)))
                exacts.append(exact_auc_rank(tuple(x+y for x,y in zip(a,b)),u2,nd))
        ans["score_ge_"+str(cut)] = {"compatible_histogram_count": len(exacts),
                            "rank_permutation_p_range": [min(exacts),max(exacts)],
                            "normal_DeLong_placement_p_range": [min(wz),max(wz)],
                            "normal_DeLong_placement_p_matches_published": sum(round(p,3)==f["auc_p_printed"] for p in wz)}
    xu = [alln[i]-base[i] for i in range(3)]
    possibilities = []
    for u in product(*[range(x+1) for x in xu]):
        pos = [y+z for y,z in zip(ds,u)]
        neg = [x-y for x,y in zip(alln,pos)]
        possibilities.append(auc_from_margins(pos,neg))
    exact_ci = exact_cp(round(auc*(nd+nn)),nd+nn)
    return {"u_twice": u2,"empirical_full_score_auc_at_rounding": auc,
            "three_risk_auc_on_pathology_subgroup": auc_from_margins(ds,ns),
            "cohort_aggregate_histogram_candidates_by_tier": [len(a) for a in possible_cohort],
            "cohort_three_tier_auc_range_if_all_unknown_labels_allowed":
                 [min(possibilities),max(possibilities)],
            "cohort_risk_intervals_missing_pathology": [[y/n,(y+u)/n] for y,u,n in zip(ds,xu,alln)],
            "threshold_tp_fp_fn_tn": [targettp,targetfp,nd-targettp,nn-targetfp],
            "ci_fingerprint_cp_30_of_35": exact_ci,
            "ci_accuracy_cp_31_of_35": exact_cp(targettp+nn-targetfp,nd+nn),
            "by_threshold": ans}


a = data["guideline_rules"]
norm = a["JGCA_edition_6"]
cn = a["china_consensus_2024"]
ci = data["two_margin_citations"]
no, hy = ci["noh"], ci["hayasaka"]
st = data["hatta_development"]
f = data["fu"]
j = data["jin"]
z = data["zhou"]
logistic = {k: [logits(o,l,h) for o,l,h,p in j["logistic_or_lower_upper_p_"+k]]
            for k in ("univariable","multivariable")}
rows = [conditional_table(j["surgery_n"] if i<2 else j["followup_n"], j[name])
        for i,name in enumerate(("metastasis","residue","recurrence","cancer_mortality"))]
for i,v in enumerate(rows): v["published_p"]=j["p_printed"][i]
risk_sets = [[sum(s[0] for s in st["groups"][x:y]),sum(s[1] for s in st["groups"][x:y])]
             for x,y in [(0,2),(2,5),(5,8)]]
whole_sub = [sum(a) for a in zip(z["curative_pathology"],z["noncurative_pathology"])]
result={
 "guideline_examples": {x["id"]: [classify(cn,x),classify(norm,x)] for x in a["hypothetical_rule_examples"]},
 "margin_citations": {"Noh": {"direct_counts_matching": [possible_count(n,p) for n,p in zip(no["n"],no["pct_printed"])],
                             "swapped_percent_counts_matching": [possible_count(n,p) for n,p in zip(no["n"],no["pct_printed"][::-1])]},
                      "Hayasaka_95pct_cp_upper_percent": [100*exact_cp(e,n)[1] for e,n in zip(hy["zero_events"],hy["lesions"])]},
 "Hatta_development": {"counts_n_events": risk_sets,"rates": [y/x for x,y in risk_sets],
                    "development_n": sum(s[0] for s in risk_sets),"development_events":sum(s[1] for s in risk_sets),
                    "internal_css_n": st["untreated_internal_css_n"],
                    "longterm_n": st["long_term_surgery_n"]+st["long_term_simple_followup_n"],
                    "longterm_surgery_LNM_rate": st["long_term_surgery_lnm"]/st["long_term_surgery_n"]},
 "Fu": {"age":age_f(f["cohort_n"],f["age_mean"],f["age_sd"],f["age_printed_anova_f"]),
         "surgery_rates":[a/b for a,b in zip(f["surgery_n"],f["cohort_n"])],
         "metastasis_rates_in_surgery":[a/b for a,b in zip(f["metastasis_in_surgery"],f["surgery_n"])],
         "middle_and_high_vs_low":[or_rr(f["surgery_n"][0],f["metastasis_in_surgery"][0],
                                f["surgery_n"][i],f["metastasis_in_surgery"][i]) for i in (1,2)],
         "ROC":fu_score_sensitivity(f)},
 "Jin": {"four_risk_contingency_tests":rows, "logistic":logistic,
            "surgery_three_risk_auc": auc_from_margins(j["metastasis"],[a-b for a,b in zip(j["surgery_n"],j["metastasis"])])},
 "Zhou":{"pathology_table5_sum":whole_sub,"table5_minus_table3":[a-b for a,b in zip(whole_sub,z["total_pathology"])],
           "matched_pathology_n":sum(whole_sub),"OR_table6":[wald(*row) for row in z["logistic_rows"]],
           "curable_noncurable_n":[sum(z["curability_counts"][:2]),sum(z["curability_counts"][2:])],
           "c2_and_risk_totals":[z["curability_counts"][-1],sum(z["risk_counts_c2"])]}
}
assert result["guideline_examples"] == {"ulcerated_2p5cm":["C2","A"],"sm1_diff":["C2","B"],"sm1_undiff":["B","C2"],
    "otherwise_A_only_vm_positive":["C1","C2"],"otherwise_A_only_hm_positive_control":["C1","C1"],"ulcerated_1p5cm_control":["A","A"]}
assert [round(x["pearson_p"],3) for x in rows]==j["p_printed"]
assert rows[0]["fisher_probability_ordered_p"] > .05 > rows[2]["fisher_probability_ordered_p"]
assert all(not x["upper_matches_as_printed"] and x["upper_matches_if_times_ten"] for x in logistic["multivariable"])
assert all(x["upper_matches_as_printed"] for x in logistic["univariable"])
assert result["Zhou"]["table5_minus_table3"] == [0,0,0,2,-2]
assert [x["chi_rounding_compatible"] for x in result["Zhou"]["OR_table6"]] == [True,False,True]
assert result["margin_citations"]["Noh"]=={"direct_counts_matching":[[],[]],"swapped_percent_counts_matching":[[3],[3]]}
assert result["Fu"]["ROC"]["threshold_tp_fp_fn_tn"] == [4,3,1,27]
assert [round(x,3) for x in result["Fu"]["ROC"]["ci_fingerprint_cp_30_of_35"]] == f["auc_ci_printed"]
assert round(result["Fu"]["age"]["printed_F_implies_p"],3) == f["age_printed_anova_p"]

def clean(v):
    if isinstance(v,float):
        return float(format(v,".13g"))
    if isinstance(v,list): return [clean(x) for x in v]
    if isinstance(v,dict): return {k:clean(x) for k,x in v.items()}
    return v

print(json.dumps(clean(result),indent=2,sort_keys=True,ensure_ascii=False))
