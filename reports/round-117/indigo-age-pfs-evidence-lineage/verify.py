#!/usr/bin/env python3
"""Aggregate-only reproduction: treatment chronology, cutoff provenance, and public KM chart geometry."""
from itertools import product
from pathlib import Path
from datetime import date
from fractions import Fraction
import json,operator

def rd(v):
    return round(v,6)

p=Path(__file__).resolve().parent
S=json.loads((p/"source-values.json").read_text(encoding="utf8"))
i=S["indigo"]; early=i["first_report"]; late=i["extension_blind"]
dom=S["domestic"]; ch=dom["CN_consensus_2025"]; f=S["FDA_curves"]; reg=S["independent_regulator"]; a=S["asian_bridge"]
ages=[min(row[0] for row in i["baseline_age_range_by_arm"]),max(row[1] for row in i["baseline_age_range_by_arm"])]
assert ages==[16,71] and ages!=dom["PKU_publication_reported_age_range_of_331"]
assert sum(i["n"])==sum(i["histology_oligo_astro"])==331
assert i["reported_under_18_by_arm"]==[0,1]
assert early["BIRC_pfs_median_months"]==dom["BJ_health_report_average_labeled_pfs"]
assert late["BIRC_pfs_median_months"]==ch["BIRC_pfs_medians_months"] and late["BIRC_pfs_hr_ci95"][0]==ch["BIRC_pfs_hr"]
assert late["TTNI_median_months"]==ch["TTNI_medians_months"] and late["TTNI_hr_ci95"][0]==ch["TTNI_hr"]
assert early["INV_pfs_hr_ci95"][0]==late["BIRC_pfs_hr_ci95"][0] and early["INV_pfs_hr_ci95"]!=late["BIRC_pfs_hr_ci95"]
assert [x+y for x,y in zip(early["pfs_events"],early["pfs_censored"])]==[x+y for x,y in zip(late["pfs_events"],late["pfs_censored"])]==i["n"]
assert ch["printed_domains"]=={"NCCN":reg["organization_domains"]["CACA"],"CACA":reg["organization_domains"]["NCCN"]}
ops={">":operator.gt,"<":operator.lt,">=":operator.ge}
def bound(x,rule):
    return sorted(k.split("_")[0] for k in ("upper_comparator","lower_comparator") if ops[rule[k]](x,rule["boundary_kg"]))
assert bound(40,ch["weight_branches"])==[] and bound(40,reg["FDA_weight_branches"])==["upper"]
assert bound(39.999,ch["weight_branches"])==["lower"] and bound(40.001,ch["weight_branches"])==["upper"]

unc=f["axis_and_trace_pixel_uncertainty"]
def yvalue(y,spec):
    u,v=spec["axes_y_pixel_one_zero"]
    return (v-y)/(v-u)
def level_bounds(y,spec):
    u,v=spec["axes_y_pixel_one_zero"]
    vals=[(v+dv-y-dy)/(v+dv-u-du) for dv,dy,du in product((-unc,unc),repeat=3)]
    return [min(vals),max(vals)]
def ratio_bounds(ybefore,yafter,spec):
    v=spec["axes_y_pixel_one_zero"][1]
    vals=[(v+dv-yafter-da)/(v+dv-ybefore-db) for dv,da,db in product((-unc,unc),repeat=3)]
    return [min(vals),max(vals)]

curves={}
early_bounds=[]
for name,spec in f["curve_pixel_calibrations"].items():
    if "tail_plateau_y" in spec:
        z=yvalue(spec["tail_plateau_y"],spec); bd=level_bounds(spec["tail_plateau_y"],spec)
        assert bd[0]>.5
        curves[name]={"tail_probability":rd(z),"tail_probability_band":list(map(rd,bd))}
    else:
        pos,neg=spec["before_plateau_y"],spec["after_plateau_y"]
        ratio=yvalue(neg,spec)/yvalue(pos,spec); b=ratio_bounds(pos,neg,spec);early_bounds.append(b)
        zz={"before_probability":rd(yvalue(pos,spec)),"after_probability":rd(yvalue(neg,spec)),
            "after_before_ratio":rd(ratio),"ratio_band":list(map(rd,b))}
        if "last_drop_x_mid" in spec:
            ticks=spec["axes_x_pixel_at_month_0_and_29"]
            m=29*(spec["last_drop_x_mid"]-ticks[0])/(ticks[1]-ticks[0])
            assert round(m,1)==early["BIRC_pfs_median_months"][0]
            zz["last_drop_month"]=rd(m)
        curves[name]=zz
rmax=dict(f["early_with_tail_risk"])[27]
assert rmax==f["early_figure9A_risk_at_27_and_30"][0]==4
assert f["later_figure9B_risk_at_27_and_30"]==[12,5]
inside=lambda k:all(lo<=k<=hi for lo,hi in early_bounds)
r_and_d=[[n,d] for n in range(1,rmax+1) for d in range(1,n+1) if inside(Fraction(n-d,n))]
assert r_and_d==[[2,1],[4,2]]
assert a["indigo_reg"]!=a["bridge_reg"] and a["enrollment_count_status"]=="ACTUAL"
assert date.fromisoformat(early["cutoff"])<date.fromisoformat(late["cutoff"])<date.fromisoformat(i["conference_extended"]["data_cutoff"])

def sided_pairs(one,two):
    # Published precision is 1e−9; broadcast effect of round-off then intersect.
    delta=.0000000005
    return max(2*(one-delta),two-delta)<=min(2*(one+delta),two+delta)
pv=early["reported_p_values"]
p_compatible={"pfs":sided_pairs(pv["FDA_one_sided_PFS"],pv["NLM_two_sided_PFS"]),
              "ttni":sided_pairs(pv["conference_one_sided_TTNI"],pv["NLM_two_sided_TTNI"])}
assert all(p_compatible.values())

out={"checks_pass":True,"observed_age_range":ages,"domestic_printed_age_range_for_331":dom["PKU_publication_reported_age_range_of_331"],
     "protocol_minimum_and_maximum_age":[i["minimum_protocol_age_years"],i["maximum_protocol_age_years"]],
     "cutoff_pfs_pre_unblinding_days":(date.fromisoformat(late["cutoff"])-date.fromisoformat(early["cutoff"])).days,
     "cutoffs":{"first_pfs_medians_hypernym_error":early["BIRC_pfs_median_months"],
        "later_pfs_medians":late["BIRC_pfs_median_months"],"later_ttni_medians":late["TTNI_median_months"],
        "additional_events":[b-a for a,b in zip(early["pfs_events"],late["pfs_events"])],
        "same_number_hr_distinct_pfs_estimates":[early["INV_pfs_hr_ci95"],late["BIRC_pfs_hr_ci95"]],
        "post_unblinding_original_treatment_arm":i["conference_extended"]},
     "relative_to_drug_administration_or_death_composite":{"randomized_with_subsequent_intervention":[19,58],
        "placebo_with_crossover_share_among_subsequent_intervention_percent":rd(100*early["people_in_placebo_arm_with_crossover"][0]/early["interventions_after_discontinuation_people"][1])},
     "weight_threshold_membership":{"below_40_consensus":bound(39.999,ch["weight_branches"]),
        "exactly_40_consensus":bound(40,ch["weight_branches"]),"exactly_40_FDA":bound(40,reg["FDA_weight_branches"]),
        "above_40_consensus":bound(40.001,ch["weight_branches"])},
     "domain_labels":ch["printed_domains"],"correct_institution_domains":reg["organization_domains"],
     "FDA_curve_readouts":curves,
     "single_KM_step_compatible_risk_and_events":r_and_d,
     "early_n_at_risk_27mos_as_percent_randomized_active":rd(100*rmax/i["n"][0]),
     "sided_p_publication_rounding_compatible":p_compatible,
     "bridge_plan_actual_labels_and_denominators":[a["plan_2024_people"],a["enrollment_2026_06_04_people"],a["enrollment_count_status"]]}
print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))
