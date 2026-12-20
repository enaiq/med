#!/usr/bin/env python3
"""Offline arithmetic and exact binomial compatibility for public aggregates."""
import json
import math
from fractions import Fraction as F
from pathlib import Path

d = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
g,a,p = d["db09"], d["asia88"], d["phila"]
def pct(k,n):
    return F(100*k,n)

def digits(s):
    return len(s.partition(".")[2])

def match(x,s):
    m = F(s)
    h = F(1,2*10**digits(s))
    return float(m-h) <= float(x) < float(m+h)

def candidates(n,s):
    v = F(s)
    h = F(1,2*10**digits(s))
    return [k for k in range(n+1) if v-h <= pct(k,n) < v+h]

def single(n,s):
    k, = candidates(n,s)
    return k

def cp_lower(k,n):
    if k == 0:
        return 0.
    coeff = [math.log(math.comb(n,i)) for i in range(k,n+1)]
    lo,hi=0.,1.
    for _ in range(56):
        mid=(lo+hi)/2
        p1,p0=math.log(mid),math.log1p(-mid)
        tail=math.fsum(math.exp(c+i*p1+(n-i)*p0) for i,c in enumerate(coeff,k))
        if tail < .025:
            lo=mid
        else:
            hi=mid
        if lo==hi or (lo+hi)/2 in (lo,hi):
            break
    return (lo+hi)/2

def cp(k,n):
    return (100*cp_lower(k,n),100*(1-cp_lower(n-k,n)))

def cp_options(n,point,ci):
    return [k for k in candidates(n,point) if all(match(x,s) for x,s in zip(cp(k,n),ci))]

def fmt(x):
    return round(float(x),9)

itt=g["published_arms_itt_n"]
actual=sum(itt)+g["still_blinded_monotherapy_itt_n"]
assert (actual,g["direct_actual_enrollment"],g["tbcr_enrollment_text"],g["medlive_enrollment_text"]) == (1157,1157,1160,1160)
assert g["thp_bicr_ci_tbc"][1] is not None and g["thp_bicr_ci_asco_fda"][1] is None
f = g["fda_measurable"]
i = g["confirm_itt"]
total=[c+r for c,r in zip(i["cr"],i["pr"])]
assert total==[326,304]
globalcp = [cp(k,n) for k,n in zip(total,itt)]
assert [cp_options(n,r,ci) for n,r,ci in zip(itt,i["orr_pct"],i["orr_ci"])]==[[326],[304]]
assert i["orr_ci"][0][1] == g["press_global_orr_display"]
press_num = single(itt[0],g["press_global_orr_display"])
label_cp = [cp_options(n,r,ci) for n,r,ci in zip(f["n"],f["orr_pct"],f["orr_ci"])]
assert label_cp == [[324,325,326],[301,302]]
# Conditional check: FDA measurable set is nested in ITT with the same response
# classification, so its CR and PR counts can be no higher than ITT counts.
label_subsets=[]
for arm,n in enumerate(f["n"]):
    opts=[]
    for cr in candidates(n,f["cr_pct"][arm]):
        for pr in candidates(n,f["pr_pct"][arm]):
            if cr+pr in label_cp[arm] and cr<=i["cr"][arm] and pr<=i["pr"][arm]:
                if total[arm]-(cr+pr)<=itt[arm]-n:
                    opts.append([cr,pr,cr+pr])
    label_subsets.append(opts)
assert [sorted({x[2] for x in arr}) for arr in label_subsets]==[[324,325],[301,302]]
assert pct(total[1],f["n"][1]) > F("81.5")
asian_n=sum(a["n"])
assert g["cutoff"] == a["cutoff"]
assert a["table_pfs_bicr_months"]==a["oral_pfs_bicr_months"]!=a["abstract_pfs_bicr_months"]
assert p["tbcr_reported_follow_up"]==p["interim"]["median_fu"] and p["tbcr_pfs_inv"]==p["final"]["median_pfs"] and p["tbcr_inv_hr"]==p["final"]["pfs_hr"]
assert p["tbcr_pfs_inv"]!=p["interim"]["median_pfs"] and p["tbcr_inv_hr"]!=p["interim"]["pfs_hr"]
sa=g["safety"]
all_stop=sa["treated_disposition"][0]-sa["still_any_treatment_at_cutoff"][0]
assert all_stop==single(sa["treated_disposition"][0],sa["combo_stopped_all_print_pct"])
combo_stop_t_dxd=single(sa["treated_disposition"][0],sa["combo_stopped_t_dxd_print_pct"])
assert [single(n,s) for n,s in zip(sa["safety_population"],sa["printed_teae_pct"])]==sa["teae_stop_any_component"]
out={
 "DB09":{"actual_three_arm_n":actual, "published_interim_two_arms_n":sum(itt),"chinese_text_excess":g["tbcr_enrollment_text"]-actual,
     "already_had_endocrine_therapy_for_advanced_disease_n":sum(g["baseline_prior_endocrine_for_advanced_n"]),
     "thp_bicr_ci_lower_month_shift":fmt(F(g["thp_bicr_ci_tbc"][0])-F(g["thp_bicr_ci_asco_fda"][0])),
     "thp_bicr_vs_investigator_median_month_gap":fmt(F(g["thp_median_bicr_months"])-F(g["thp_inv_median"])),
     "response_count_itt":total,"response_pct_itt":[fmt(pct(k,n)) for k,n in zip(total,itt)],
     "cp_ci_itt":[list(map(fmt,z)) for z in globalcp],"printed_88_5_pct_as_point_needs":press_num,
     "printed_88_5_pct_excess_responders":press_num-total[0],
     "fda_measurable_n":f["n"],"fda_orrcp_compatible_counts":label_cp,
     "fda_orrcp_compatible_cr_pr_total_if_nested":label_subsets,
     "all_itt_responders_divided_by_measurable_n_pct":[fmt(pct(k,n)) for k,n in zip(total,f["n"])],
     "thp_cp_if_all_itt_responders_divided_by_measurable_n":list(map(fmt,cp(total[1],f["n"][1]))),
     "source_pct_china_combo_response_conditional_numerators":[single(g["cn_reported_itt_two_arm"][0],k) for k in (g["cn_combo_orr_pct"],g["cn_combo_cr_pct"])],
     "pfs_observed_events_as_pct_of_itt":fmt(pct(sum(g["nf_pfs"]),sum(itt))),
     "os_observed_events_as_pct_of_itt":fmt(pct(g["overall_deaths"],sum(itt)))},
 "Asia88MO":{"analyzed_n":asian_n,"n_pct_of_two_arm_global":fmt(pct(asian_n,sum(itt))),
   "different_geographic_asia_itt_total":sum(g["asco_geographical_asia_itt"]),
   "control_abstract_table_median_month_gap":fmt(F(a["table_pfs_bicr_months"][1])-F(a["abstract_pfs_bicr_months"][1])),
   "confirmed_response_counts_compatible":[single(n,s) for n,s in zip(a["n"],a["confirmed_orr_pct"])]},
 "PHILA":{"total_n":sum(p["n"]),
   "interim_median_difference_months":fmt(F(p["interim"]["median_pfs"][0])-F(p["interim"]["median_pfs"][1])),
   "final_median_difference_months":fmt(F(p["final"]["median_pfs"][0])-F(p["final"]["median_pfs"][1]))},
 "Treatment_disposition":{"combo_all_stop_n":all_stop,"combo_all_stop_pct":fmt(pct(all_stop,sa["treated_disposition"][0])),
    "combo_t_dxd_stop_n":combo_stop_t_dxd,"combo_t_dxd_stop_pct":fmt(pct(combo_stop_t_dxd,sa["treated_disposition"][0])),
    "teae_any_stop_pct":[fmt(pct(k,n)) for k,n in zip(sa["teae_stop_any_component"],sa["safety_population"])],
    "combo_switched_to_trastuzumab_pct":fmt(pct(sa["combo_switched_to_trastuzumab"],sa["treated_disposition"][0]))}
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
