#!/usr/bin/env python3
"""Recompute published aggregate rates, denominator fingerprints and two-sided exact checks."""
import json, math
from decimal import Decimal as D
from fractions import Fraction
from pathlib import Path
V=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
def f9(x):return round(float(x),9)
def pct(k,n):return f9(Fraction(100*k,n))
def solutions(n,s):
    d=D(s)
    quantum=D(1).scaleb(d.as_tuple().exponent)/2
    lo,hi=Fraction(d-quantum),Fraction(d+quantum)
    return [k for k in range(n+1) if lo<=Fraction(k*100,n)<hi]
def two_by_two(x,n,y,m):
    k=x+y; w={i:math.comb(n,i)*math.comb(m,k-i) for i in range(max(0,k-m),min(n,k)+1)}
    p=Fraction(sum(t for t in w.values() if t<=w[x]),math.comb(n+m,k))
    OR=x*(m-y)/(y*(n-x))
    se=math.sqrt(1/x+1/(n-x)+1/y+1/(m-y))
    z=1.959963984540054
    central=min(Fraction(1),2*Fraction(min(sum(v for i,v in w.items() if i<=x),sum(v for i,v in w.items() if i>=x)),math.comb(n+m,k)))
    return {"crude_OR":f9(OR),"double_tail_exact":f9(p),"central_two_tail_exact":f9(central),
            "ordinary_log_wald_ci":[f9(math.exp(math.log(OR)+d*z*se)) for d in (-1,1)]}
r={}
det=V["determination"]; out=[]
for z in det["trial_order"]:
    num,dom,pr=z["dom_print_fractions"]
    ht=z["high_risk_cytogenetic_evaluable"]; tot=z["randomized"]
    out.append({"arm":z["arm"],"actual_itt":tot,
      "domestic_displayed_itt":dom,"domestic_displayed_pct":pr,
      "domestic_count_based_pct":pct(num,dom),
      "any_integer_under_domestic_displayed_denominator":solutions(dom,str(pr)),
      "any_integer_under_actual_evaluable_denominator":solutions(ht,str(pr)),
      "actually_evaluable":ht,"unknown_cytogenetic_from_itt_totals":tot-ht,
      "actual_evaluable_high_risk_pct":pct(num,ht),"actual_itt_high_risk_known_pct":pct(num,tot),
      "mrd_at_start_of_maintenance_evaluable":z["mrd_evaluable_at_maintenance_start"],
      "mrd_at_start_of_maintenance_pct":pct(z["mrd_negative"],z["mrd_evaluable_at_maintenance_start"]),
      "subgroup_mPFS":z["high_risk_pfs_months"],"all_mPFS":z["whole_randomized_pfs_months"]})
r["determination"]={"ordered_rows":out,
  "purely_unstratified_mrd_RVd_vs_ASCT":two_by_two(43,108,49,90),
  "NEJM_quoted_estimator_OR_and_CI":det["unadjusted_quoted_or_RVd_over_ASCT"]}
assert all(not z["any_integer_under_domestic_displayed_denominator"] and z["any_integer_under_actual_evaluable_denominator"]==[66] for z in out)
r["concept"]={"interim_population_sum":V["concept"]["interim_eligible"]+V["concept"]["ineligible_first_cohort"],"reported_initial_cohort_sum":V["concept"]["eligible_first_cohort"]+V["concept"]["ineligible_first_cohort"],
  "endpoints":[{"label":q["label"],"percent_recalc":pct(q["k"],q["n"]),"printed":q["printed"],"matching_count":solutions(q["n"],str(q["printed"]))} for q in V["concept"]["values"]]}
m=V["master"]
r["master"]={"evaluable_mrd_n":sum(q["mrd_n"] for q in m["rates"]),"evaluable_mrd_negative":sum(q["mrd_negative"] for q in m["rates"]),"mrd":[{**q,"calc_pct":pct(q["mrd_negative"],q["mrd_n"])} for q in m["rates"]],"enrolled_high_risk_percent":pct(m["hrca_1plus_n_consensus"],m["enrolled_n"])}
h=V["hd7"]
r["hd7"]={"same_published_n_ordinary_rate":[pct(k,n) for n,k in zip(h["highrisk_n"],h["p930_mrd_negative"])],
 "integer_numerators_for_Cn_pct":[solutions(n,str(pr)) for n,pr in zip(h["highrisk_n"],h["china_printed_pct"])],
 "integer_numerators_for_P930_pct":[solutions(n,str(pr)) for n,pr in zip(h["highrisk_n"],h["p930_pct"])],
 "common_subgroup_unstratified_effect":two_by_two(63,125,52,139),
 "whole_induction_pct":[pct(k,n) for n,k in zip(h["analyzed_itt"],h["whole_first_lock_mrd"])],
 "whole_after_ASCT_pct_at_later_lock":[pct(k,n) for n,k in zip(h["analyzed_itt"],h["whole_later_post_ASCT_mrd"])]}
assert r["hd7"]["integer_numerators_for_Cn_pct"]==[[63],[]]
assert r["hd7"]["integer_numerators_for_P930_pct"]==[[63],[52]]
p=V["perseus_control"]
r["perseus_positive_integer_controls"]=[solutions(n,str(pr)) for n,pr in zip(p["high_risk_n"],p["mrd_rate_anytime"])]
assert r["perseus_positive_integer_controls"]==[[52],[37]]
print(json.dumps(r,indent=2,ensure_ascii=False))
