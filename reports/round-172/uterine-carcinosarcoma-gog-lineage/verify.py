#!/usr/bin/env python3
"""Verify published aggregate counts, ratios and explicitly conditional Wald checks."""
from json import loads, dumps
from fractions import Fraction
from math import ceil, erf, erfc, exp, log, sqrt
from pathlib import Path
from statistics import NormalDist

DATA = loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))

def pct(a,b): return round(100*a/b, 8)
def fits(k,n,p):
    return Fraction(2*p-1,2) <= Fraction(100*k,n) < Fraction(2*p+1,2)
def invert(n,p):
    return [i for i in range(n+1) if fits(i,n,p)]
def rnd(v): return round(v, 10)

d=DATA["study_gog0232b"]
nn=[d["evaluable"],d["enrolled"]]
counts=[[invert(n,p) for p in d["response_pcts"]] for n in nn]
assert d["enrolled"]-d["excluded"]==nn[0] and counts[0]==[[6],[19],[25]] and not counts[1][2]
a=DATA["study_gog0261"]
assert sum(a["enrolled_UCS_OCS"])==637 and sum(a["eligible_UCS_OCS"])==539
assert sum(a["eligible_UCS_by_arm"])==a["eligible_UCS_OCS"][0]==449
flow={"phase_II_counts_n46":counts[0], "phase_II_counts_n55":counts[1],
      "phase_II_pct_25_over_46":pct(25,46),
      "phase_III_enrolled_total":sum(a["enrolled_UCS_OCS"]),
      "phase_III_eligible_total":sum(a["eligible_UCS_OCS"]),
      "phase_III_UCS_started_by_arm":[x-y for x,y in zip(a["eligible_UCS_by_arm"],a["not_treated_UCS_by_arm"])],
      "phase_III_UCS_noninferiority":a["noninferiority_label"],
      "phase_III_UCS_OS_one_sided_superiority_print":a["superiority_one_sided_p"]}
b=DATA["study_gog0161"]
assert sum(b["eligible_by_arm"])==b["eligible"]
flow["gog0161_ineligible"]=b["enrolled"]-b["eligible"]
flow["gog0161_published_OS_longer_first"]=b["OS_median_by_arm"][::-1]
flow["gog0161_Chinese_public_OS_larger_first"]=DATA["china_2020"]["gog161_os_larger_first"]

o=DATA["duska"]
nums=[o["first_line_cr_n"],o["first_line_pr_n"],o["first_line_cr_n"]+o["first_line_pr_n"]]
first=o["ovary_first_line_platinum"]; total=o["ovary_platinum_total"]
assert total-first==o["ovary_second_line_PC"]==2
assert not any(fits(nums[0],n,o["original_CR_pct"]) for n in range(nums[0],total+1))
assert not any(fits(nums[2],n,o["original_ORR_pct"]) for n in range(nums[2],o["broad_MMMT"]+1))
ovary={"roles":[first,total], "first_line_pcts":[pct(k,first) for k in nums],
       "if_all_28_pcts":[pct(k,total) for k in nums],
       "compatible_denominators_le_28_for_cr_at_55pct":[n for n in range(nums[0],total+1) if fits(nums[0],n,55)],
       "compatible_denominators_le_55_for_22_orr_at_72pct":[n for n in range(nums[2],o["broad_MMMT"]+1) if fits(nums[2],n,72)]}

def tail(w): return erfc(sqrt(w/2))
rows=[]
for r in DATA["dalian"]["records"]:
    assert r["df"]==1
    w=r["wald"]; h=0.0005; c=r["coef"]; s=r["se"]
    val=(c/s)**2
    plo,phi=tail(w+h),tail(w-h)
    check=(plo<=r["p"]+h and phi>=r["p"]-h)
    assert abs(val-w)<=h+1e-12 and abs(exp(c)-r["measure"])<=h
    rows.append({"variable":r["name"],"W_from_beta_SE":rnd(val),"exp_beta":rnd(exp(c)),
                 "usual_Wald_1df_P":rnd(tail(w)),"P_range_with_W_rounding":[rnd(plo),rnd(phi)],
                 "P_print":r["p"],"same_Wald_P_rounding_overlap":check})
total_disjoint=sum(not z["same_Wald_P_rounding_overlap"] for z in rows)
assert total_disjoint==4
dalian={"table3_rows":rows,"p_mismatches":total_disjoint,
        "mixed_population":DATA["dalian"]["mixed_population"],
        "carcinosarcoma_cases":DATA["dalian"]["carcinosarcoma_in_mixed"]}

L,U=a["UCS_os_ci"]; hL,hU=(0.5*10**(-n) for n in a["rounding_places"])
w_max=log((U+hU)/(L-hL))
w_min=log((U-hU)/(L+hL))
point=a["UCS_os_hr"]; d_min=abs(log(point+0.005)); d_max=abs(log(point-0.005))
ci=[]
for level in a["ci_labels_abstract_and_caption"]:
    z=NormalDist().inv_cdf((1+level)/2)
    semax=w_max/(2*z); semin=w_min/(2*z)
    ci.append({"label":level,"ordinary_log_Wald_max_SE":rnd(semax),
               "binary_model_minimum_first_events":ceil(4/semax**2),
               "conditional_one_sided_superiority_P_from_width_only":[rnd(erfc((d_max/semin)/sqrt(2))/2),rnd(erfc((d_min/semax)/sqrt(2))/2)]})
assert ci[0]["binary_model_minimum_first_events"]<=a["deaths_UCS_OCS"][0]
assert ci[1]["binary_model_minimum_first_events"]>a["eligible_UCS_OCS"][0]

print(dumps({"trial_flow":flow,"ovarian_earlier_citation":ovary,"dalian":dalian,
             "gog0261_CI_labels":{"rows":ci,"recorded_UCS_deaths":a["deaths_UCS_OCS"][0]}},ensure_ascii=False,indent=2))
