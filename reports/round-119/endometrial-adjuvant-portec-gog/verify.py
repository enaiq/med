#!/usr/bin/env python3
"""PORTEC–3 and GOG–258 aggregate-source checks, offline and standard library only."""
import json
from math import comb, erfc, log, sqrt
from pathlib import Path
from statistics import NormalDist

root=Path(__file__).resolve().parent
d=json.loads((root/"source-values.json").read_text(encoding="utf-8"))
p=d["portec"]
g=d["gog"]
c=d["caca"]

def fisher_exact_2s(a,b,c,d):
    total=a+b+c+d
    n=a+b
    heads=a+c
    lo,hi=max(0,heads-c-d),min(n,heads)
    def mass_numerator(k):
        return comb(n,k)*comb(c+d,heads-k)
    observed=mass_numerator(a)
    return sum(mass_numerator(k) for k in range(lo,hi+1) if mass_numerator(k)<=observed)/comb(total,heads)

a=p["lvsi_tables"]
assert a["2018"]==a["2019"]
assert a["2018"][:2]==a["2025"][:2][::-1] and a["2018"][2:]==a["2025"][2:]
assert all([v[0]+v[1],v[2]+v[3]]==p["n"] for v in a.values())
assert all(sum(x)==330 for rows in p["baseline_controls"].values() for x in rows)
assert p["prior_os_forest_2018_denominators"]==[a["2018"][:2],a["2018"][2:]]
assert sum(map(sum,p["prior_os_forest_2018_deaths"]))==136
r=p["p25"]
def pooled(v):
    return [v[0]+v[2],v[1]+v[3]]
assert r["appendix_full_n_lvsi_present_absent_os"]==r["appendix_full_n_lvsi_present_absent_rfs"]==pooled(a["2018"])==[389,271]
assert pooled(a["2025"])==[325,335]
assert sum(r["main_table2_lvsi_present_absent_biomarker_subset"])==sum(p["years_and_arms"]["2025_prespecified_long_term"]["molecular_subgroup_n"])==411

def pp(x,n):
    return 100*x/n

lvsi={y:{"pos_pct":[pp(v[0],330),pp(v[2],330)],"pooled_positive_negative":pooled(v),"difference_percentage_points":pp(v[0]-v[2],330),"fisher_two_sided":fisher_exact_2s(*v)} for y,v in a.items()}
assert lvsi["2018"]["fisher_two_sided"]>.75 and lvsi["2025"]["fisher_two_sided"]<.00000601
row=r["recurrences_by_arm_text"]
assert [sum(z) for z in r["first_recurrences_by_site"]]==row
assert sum(r["recurrences_by_timing"])==sum(row)==198
assert r["total_recurrences_text"]-sum(row)==1
ci=r["er_positive_nsmp_10y_rfs"]
assert ci["crt"]["ci"][0]<ci["crt"]["point"]<ci["crt"]["ci"][1]
assert ci["rt"]["ci"][1]<ci["rt"]["ci"][0]<ci["rt"]["point"]

def log_wald(v,lower=.005):
    L,U=v["ci"]; H=v["point"]
    center=[sqrt((L-lower)*(U-lower)),sqrt((L+lower)*(U+lower))]
    Hband=[H-lower,H+lower]
    sd=log(U/L)/(2*NormalDist().inv_cdf(.975))
    fromhr=erfc(abs(log(H))/(sqrt(2)*sd))
    return {"center_range_from_ci_rounding":center,"printed_hr_range_from_rounding":Hband,"implied_point_wald_p_with_reported_half_width":fromhr,"common_log_wald_rounding":max(center[0],Hband[0])<=min(center[1],Hband[1])}
lo=log_wald(r["cox_lvsi_os"])
go=log_wald(r["cox_lvsi_rfs"])
assert not lo["common_log_wald_rounding"] and go["common_log_wald_rounding"]

n0=g["enrollment"]; n1=sum(g["rfs_eligible_by_randomized_arm"]); n2=sum(g["received_assigned_by_arm"])
assert n0-g["disqualified"]==n1==736 and n2==707
assert [positive-negative for positive,negative in zip(g["rfs_eligible_by_randomized_arm"],g["received_assigned_by_arm"])]==[24,5]
t=g["ancillary"]
assert t["results_says_enrolled_and_randomized_by_arm"]==g["received_assigned_by_arm"]
assert sum(t["samples"])==t["successful_p53"]==sum(t["final_molecular_class_counts"])==416
assert t["samples_total_printed"]-sum(t["samples"])==10 and t["successful_mmr"]==420
a3=t["p_rfs_global_interaction"]; a4=t["p_rfs_interaction_alpha"]
q=t["p53wt_pairwise_conference_p"]
assert a3>a4 and q<.05
assert g["cog_chapters_as_printed"]["version_2024"]["rfs60m"]==g["initial"]["rfs60m"]
assert g["cog_chapters_as_printed"]["version_2024"]["long_os_hr"]==g["long"]["hr"]
assert g["cog_chapters_as_printed"]["version_2024"]["p53wt_rfs_rates"]==t["p53wt_rfs_rates"]
assert c["radiation_as_randomized_arm"] is False and c["online"]<c["first_suspension"]<c["final_closed"]

z={
 "portec_lvsi":lvsi,
 "portec_appendix_biomarker_subset":411,
 "portec_recurrence": {"first_site_sums":row,"early_and_late_total":sum(r["recurrences_by_timing"]),"printed_total":r["total_recurrences_text"]},
 "portec_erpos_CI": {"rt_point_minus_printed_upper":ci["rt"]["point"]-ci["rt"]["ci"][1],"rt_printed_lower_minus_upper":ci["rt"]["ci"][0]-ci["rt"]["ci"][1]},
 "portec_lvsi_wald_conditional":{"os":lo,"rfs_positive_control":go},
 "gog_eligible_roles":{"enrolled":n0,"eligible_primary_rfs":n1,"actual_assigned_treatment_and_safety":n2,"eligible_minus_treated":n1-n2,"overall_minus_treated":n0-n2,"acute_ge3_pct_by_treated_arm":[pp(x,y) for x,y in zip(g["acute_grade_ge3_counts"],g["received_assigned_by_arm"])],"molecular_426_pct_by_nominal_denominator":[pp(t["samples_total_printed"],x) for x in (n0,n1,n2)],"molecular_declared_total_minus_arm_counts":t["samples_total_printed"]-sum(t["samples"]),"molecular_arm_counts_sum":sum(t["samples"]),"molecular_two_marker_class_sum":sum(t["final_molecular_class_counts"])},
 "gog_molecular_tests":{"rfs_interaction_p":a3,"specified_alpha_gate":a4,"exploratory_within_p53wt_p":q,"absolute_rfs_difference_points":round(t["p53wt_rfs_rates"][0]-t["p53wt_rfs_rates"][1],3),"p53wt_os_hr":t["p53wt_os_hr"],"p53wt_os_CI_includes_one":t["p53wt_os_ci95"][0]<=1<=t["p53wt_os_ci95"][1]},
 "caca_trial_identity":{"gy026_arms":c["n_randomized_arms"],"radiotherapy_factor":c["radiation_as_randomized_arm"],"citations_checked":len(c["cited_references"])}
}
print(json.dumps(z,ensure_ascii=False,sort_keys=True,indent=2))
