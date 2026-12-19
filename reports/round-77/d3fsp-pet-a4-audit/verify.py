#!/usr/bin/env python3
"""Recompute printed aggregate statistics in the 2024 Liang GHABS study."""
import json
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

data = json.loads(Path(__file__).with_name("inputs.json").read_text())
n = [data["groups"][k] for k in ("CU","MCI","AD")]


def q(value):
    return Q(str(value))


def printed_interval(value, half_last):
    c = q(value)
    return c-half_last, c+half_last


def image(n, m, s, half_last, f):
    """Outer bound on textbook unweighted one-way ANOVA respecting every printed cell."""
    pairs = list(combinations(range(3),2))
    diff = [(abs(q(m[i])-q(m[j])),Q(n[i]*n[j],sum(n))) for i,j in pairs]
    lo_b = sum(w*max(0,a-2*half_last)**2 for a,w in diff)
    mid_b = sum(w*a*a for a,w in diff)
    hi_b = sum(w*(a+2*half_last)**2 for a,w in diff)
    lo_w, mid_w, hi_w = (
        sum((ni-1)*max(0,q(si)+mult*half_last)**2 for ni,si in zip(n,s))
        for mult in (-1,0,1))
    fac = Q(sum(n)-3,2)
    lo,hi = fac*lo_b/hi_w,fac*hi_b/lo_w
    reported_lo,reported_hi = printed_interval(f,Q(1,200))
    return {"n":n,"F_printed":f,"F_from_printed_cells":float(fac*mid_b/mid_w),
            "outer_interval":[float(lo),float(hi)],
            "interval_overlaps_reported":lo <= reported_hi and hi >= reported_lo}


def percent_round(count, denom):
    # positive percentages, to one decimal; ties half up.
    scaled = Q(1000*count,denom)+Q(1,2)
    return float(Q(scaled.numerator//scaled.denominator,10))


def cohens_kappa(n,a,b,both):
    expected = Q(a*b+(n-a)*(n-b),n*n)
    observed = Q(n-a-b+2*both,n)
    return (observed-expected)/(1-expected)


def moments(k,m,s,ddof):
    """Necessary integer-score moment condition, with both rounding edges included."""
    lm,hm = printed_interval(m,Q(1,200))
    ls,hs = printed_interval(s,Q(1,200))
    cases=[]
    for total in range(30*k+1):
        mean=Q(total,k)
        if not lm <= mean <= hm:
            continue
        center=Q(total*total,k)
        a,b=center+(k-ddof)*ls*ls,center+(k-ddof)*hs*hs
        possible=[u for u in range(int(a),int(b)+1) if a <= u <= b and (u-total)%2 == 0]
        cases.append({"n":k,"sum":total,"sum_squared_interval":[float(a),float(b)],
                      "integer_square_sums_passing_parity":possible})
    return cases


out={}
out["anova_table2"]={r["region"]:image(n,r["means"],r["sds"],Q(1,200),r["F"])
                     for r in data["table2_means_sds_f"]}
assert [k for k,v in out["anova_table2"].items() if not v["interval_overlaps_reported"]] == ["右侧额叶","左侧额叶"]
r2={r["region"]:r for r in data["table2_means_sds_f"]}
assert all(r2[s+"额叶"]["means"][2]==r2[s+"楔前叶"]["means"][2] and
           r2[s+"额叶"]["sds"][2]==r2[s+"楔前叶"]["sds"][2] for s in ("右侧","左侧"))
out["anova_table1"]={}
for r in data["table1_anova"]:
    a=r["means"],r["sds"],q(r["half_last"]),r["F"]
    out["anova_table1"][r["name"]]=image(n,*a)
    if "n_from_footnote_if_excluding_217_only" in r:
        out["anova_table1"][r["name"]]["reported_p_tau_217_exclusions"]=image(r["n_from_footnote_if_excluding_217_only"],*a)
out["integer_score_mmse"]={}
for r in data["table1_integer_mmse"]:
    g,k,m,s=r["group"],r["n"],r["mean"],r["sd"]
    out["integer_score_mmse"][g]={"printed_n":k,"printed_mean_sd":[m,s],"registered_n_possible_moments":moments(k,m,s,1)}
    if g=="AD":
        out["integer_score_mmse"][g].update({
            "all_mean_candidates_up_to_n_sample_SD":[x for j in range(2,k+1) for x in moments(j,m,s,1)],
            "all_mean_candidates_up_to_n_population_SD":[x for j in range(2,k+1) for x in moments(j,m,s,0)]})
assert out["integer_score_mmse"]["AD"]["all_mean_candidates_up_to_n_sample_SD"][0]["n"] == 11
assert not out["integer_score_mmse"]["AD"]["all_mean_candidates_up_to_n_sample_SD"][0]["integer_square_sums_passing_parity"]
out["table3_accuracy"]=[]
out["threshold_monotonicity"]={}
for row in data["table3"]["rows"]:
    r1,r2=row["CU-AD"],row["MCI-AD"]
    assert r1[0]<r2[0]
    out["threshold_monotonicity"][row["region"]]={
        "printed_cutoffs":[r1[0],r2[0]],"printed_AD_positives":[r1[2],r2[2]],
        "minimum_absolute_TP_count_edits_if_same_score_and_cases":max(0,r2[2]-r1[2])}
    for col,cn in (("CU-AD",48),("MCI-AD",15)):
        th,auc,tp,tn,sp,printed_right,printed_accuracy=row[col]
        row_n = cn+16
        acc = percent_round(tp+tn,row_n)
        spec = percent_round(tn,cn)
        out["table3_accuracy"].append({"region":row["region"],"column":col,"threshold":th,"auc_printed":auc,
                                      "confusion_counts":[tp,16-tp,tn,cn-tn],
                                      "specificity_printed_pct":sp,"specificity_computed_pct":spec,
                                      "accuracy_printed_pct":printed_accuracy,"accuracy_computed_pct":acc,
                                      "correct_n_fixes":[tp+tn,printed_right],"pop_n":row_n,
                                      "specificity_mismatch":sp is not None and sp!=spec,"accuracy_mismatch":acc!=printed_accuracy})
assert sum(sum(row[k] for k in ("accuracy_mismatch","specificity_mismatch")) for row in out["table3_accuracy"]) == 3
assert [k for k,v in out["threshold_monotonicity"].items()
        if v["minimum_absolute_TP_count_edits_if_same_score_and_cases"]] == ["前扣带回","楔前叶"]
out["visual_semiquant_kappa"]={}
for x in data["visual_vs_suvr"]:
    g,n1,a,b,k=x["group"],x["n"],x["semiquant_positive"],x["visual_positive"],x["kappa"]
    candidates=[(j,cohens_kappa(n1,a,b,j)) for j in range(max(0,a+b-n1),min(a,b)+1)]
    lo,hi=printed_interval(k,Q(1,2000))
    possible=[(j,z) for j,z in candidates if lo<=z<=hi]
    assert len(possible)==1
    j,z=possible[0]
    out["visual_semiquant_kappa"][g]={"marginals":[n1,a,b],"kappa_printed":k,"kappa_exact":str(z),
                                   "only_compatible_2by2":[j,a-j,b-j,n1-a-b+j]}
p_all=[sum(v["only_compatible_2by2"][j] for v in out["visual_semiquant_kappa"].values()) for j in range(4)]
out["visual_semiquant_total_implied"]={"paired_counts_both_Aonly_Bonly_neither":p_all,
                                      "overall_kappa_if_combined":float(cohens_kappa(sum(p_all),p_all[0]+p_all[1],p_all[0]+p_all[2],p_all[0]))}
print(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False))
