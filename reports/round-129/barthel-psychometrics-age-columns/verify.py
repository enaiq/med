#!/usr/bin/env python3
"""Recompute the published Barthel aggregates without network or subject-level data."""
from fractions import Fraction as F
import itertools
import json
import math
from pathlib import Path

d = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
Z=d["zhang_hainan_2022"]
pad=F(str(Z["deletion_and_itc_rounding_pad"]))


def q(x):
    return F(str(x))


def hp(x):
    return F(1,2*10**len(str(x).partition(".")[2]))


def rn(x):
    return float(f"{float(x):.12g}")


def rounding_matches(value, printed):
    return abs(float(value)-float(printed)) <= float(hp(printed)) + 1e-12


def all_alpha_bounds(values, pad):
    k=len(values)
    # a=S/V, b_i=1-alpha_minus_i*(k-2)/(k-1)
    # sum_i w_i/b_i=(k-2+a)/((k-1)*a), 0<=w_i<=1/(k-1), sum_i w_i=1.
    # The extremal linear objective selects exactly k-1 endpoints.
    def b(a):
        return 1-a*F(k-2,k-1)
    def full(t):
        a=(k-2)/((k-1)*t-1)
        return F(k,k-1)*(1-a)
    jlo=sorted(1/b(q(z)-pad) for z in values)
    jhi=sorted(1/b(q(z)+pad) for z in values)
    narrow=[full(sum(jlo[:-1])/(k-1)),full(sum(jhi[1:])/(k-1))]
    wide=[full(jlo[0]),full(jhi[-1])]
    return narrow,wide


g=Z["table2"]; a,b=g["old"],g["cent"]
assert a["n"]+b["n"]==g["total"]["n"]==Z["n"]
rows=len(Z["items"])
pairs={key:list(zip(g[key]["alpha_item"],g[key]["itc"])) for key in g}
r1=sum(u==v for u,v in zip(a["alpha_item"],b["alpha_item"]))
r2=sum(u==v for u,v in zip(a["itc"],b["itc"]))
r3=sum(u==v for k in ("l1","l2") for u,v in zip(a[k],b[k]))
mismatch=sum(pairs["old"][i]==pairs["cent"][j] for i in range(rows) for j in range(rows) if i!=j)
assert (r1,r2,r3,mismatch)==(10,10,0,0)

groups={}
for k,u in g.items():
    tight,loose=all_alpha_bounds(u["alpha_item"],pad)
    pub=q(u["alpha"])
    overlaps=tight[0]<=pub+pad and tight[1]>=pub-pad
    ic=sum(q(v) for v in u["itc"])/rows
    ip=q(u["itc_mean_print"])
    overlaps_itc=ic-pad<=ip+pad and ic+pad>=ip-pad
    groups[k]={"total_alpha_print":float(pub),"full_alpha_tight_outer_interval":[rn(x) for x in tight],
      "full_alpha_looser_outer_interval":[rn(x) for x in loose],"reported_total_alpha_compatible":overlaps,
      "itc_range_at_printed_values":[min(u["itc"]),max(u["itc"])],
      "itc_mean_from_printed_items":rn(ic),"itc_arithmetic_mean_outer_interval":[rn(ic-pad),rn(ic+pad)],
      "itc_mean_print":u["itc_mean_print"],"printed_itc_arithmetic_mean_compatible":overlaps_itc}
assert groups["total"]["reported_total_alpha_compatible"] and groups["old"]["reported_total_alpha_compatible"]
assert not groups["cent"]["reported_total_alpha_compatible"]
assert groups["old"]["printed_itc_arithmetic_mean_compatible"] and not groups["cent"]["printed_itc_arithmetic_mean_compatible"]

cfa={}
for row in Z["table3"]:
    key,n,df=row["key"],row["items"],row["df"]
    chi=q(row["chi2"])
    ratio=chi/df
    ratio_lo=(chi-hp(row["chi2"]))/df
    ratio_hi=(chi+hp(row["chi2"]))/df
    printed_ratio=q(row["ratio"])
    valid_ratio=ratio_lo<=printed_ratio+hp(row["ratio"]) and ratio_hi>=printed_ratio-hp(row["ratio"])
    k=n*(n+1)//2-df
    aic=chi+2*k
    bic=float(chi)+k*math.log(Z["n"])
    aic_ok=abs(float(aic)-float(row["aic"]))<=float(hp(row["chi2"])+hp(row["aic"]))+1e-12
    bic_ok=abs(bic-float(row["bic"]))<=float(hp(row["chi2"])+hp(row["bic"]))+1e-12
    cfa[key]={"published_ratio":float(row["ratio"]),"recomputed_ratio":rn(ratio),
              "ratio_box_compatible":valid_ratio,"covariance_model_k":k,
              "published_aic_bic":[float(row["aic"]),float(row["bic"])],
              "same_convention_aic_bic":[rn(aic),rn(bic)],"aic_box_compatible":aic_ok,"bic_box_compatible":bic_ok}
assert [k for k in cfa if not cfa[k]["ratio_box_compatible"]]==["B","D"]
assert [k for k in cfa if not cfa[k]["aic_box_compatible"] or not cfa[k]["bic_box_compatible"]]==["B"]

l=d["liang_nursing_home_2024"]
no=l["unanalyzed_due_no_eval"]; mm=l["unanalyzed_due_missing"]; E=l["enrolled"]; N=l["analysis_n"]
assert (E-no-mm)==sum(l["both_split_n"])==N
assert sum(l["bi_counts"])==sum(l["comorbidity_counts"])==l["n_dementia"]+l["n_non_dementia"]==N
def source_n_for_rounded_pct(num, pct):
    return {n for n in range(num,E+1) if abs(F(100*num,n)-q(pct))<=hp(pct)}
cnt_a=source_n_for_rounded_pct(no,l["non_eval_pct"])
cnt_b=source_n_for_rounded_pct(mm,l["missing_pct"])
common_n=sorted(cnt_a&cnt_b)
assert common_n==list(range(1491,1498))
one_or_more=sum(l["comorbidity_counts"][1:])
assert rounding_matches(F(100*one_or_more,N),l["text_multiple_comorbidity_pct"])
assert not rounding_matches(F(100*l["comorbidity_counts"][2],N),l["text_multiple_comorbidity_pct"])
li={"with_reported_sample_flow":[E,no,mm,N],"limitations_anchor_minus_exclusions":l["limitations_pre_exclusion_n"]-l["excluded"],
    "both_percentages_common_integer_denominators":common_n,"reported_rates_pct":[float(l["non_eval_pct"]),float(l["missing_pct"])],
    "using_enrolled_n_rates_pct":[rn(F(100*u,E)) for u in (no,mm)],
    "using_sequential_missing_denominator_pct":rn(F(100*mm,E-no)),
    "group_sums":{"random_halves":sum(l["both_split_n"]),"by_dementia":l["n_dementia"]+l["n_non_dementia"],"by_bi":sum(l["bi_counts"])},
    "at_least_one_comorbidity_pct":rn(F(100*one_or_more,N)),"at_least_two_comorbidities_pct":rn(F(100*l["comorbidity_counts"][2],N))}
S=d["sichuan_2024"]
assert [sum(x) for x in S["tab1_bi_ordinal_counts"]]==[S["non_oral_frailty_n"],S["oral_frailty_n"]]
sc={}
for row in S["bi_coefficients"]:
    b=q(row["beta"]); s=q(row["se"])
    bounds=[(i/j)**2 for i in (b-hp(row["beta"]),b+hp(row["beta"])) for j in (s-hp(row["se"]),s+hp(row["se"]))]
    w=q(row["wald"])
    overlap=min(bounds)<=w+hp(row["wald"]) and max(bounds)>=w-hp(row["wald"])
    pp=math.erfc(math.sqrt(float(w)/2))
    OR=math.exp(float(b))
    sc[row["key"]]={"wald_recomputed":rn((b/s)**2),"wald_from_printed_moments_bounds":[rn(min(bounds)),rn(max(bounds))],
       "wald_published":float(w),"same_wald_compatible":overlap,
       "p_from_published_wald":rn(pp),"published_p":float(row["p"]),
       "wald_and_p_compatible":rounding_matches(pp,row["p"]),
       "exp_beta":rn(OR),"published_or":float(row["or"]),"exp_beta_matches_or":rounding_matches(OR,row["or"])}
assert all(not a["same_wald_compatible"] and a["wald_and_p_compatible"] and a["exp_beta_matches_or"] for a in sc.values())

out={"zhang_hainan_2022":{
      "cross_age_corresponding_matches":{"alpha_if_deleted":r1,"item_total_correlation":r2,"factor_loadings":r3},
      "wrong_item_pair_exact_matches":mismatch,"wrong_item_pair_total":rows*(rows-1),
      "alpha_and_itc":groups,"cfa":cfa},
     "liang_nursing_home_2024":li,
     "sichuan_2024":{"regression":sc,"total_adl_group_counts":list(map(sum,zip(*S["tab1_bi_ordinal_counts"])))}}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
