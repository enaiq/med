#!/usr/bin/env python3
"""Reproduce comparisons from formal, publicly released aggregates only."""
from datetime import date
from decimal import Decimal, ROUND_HALF_UP
from math import sqrt
from pathlib import Path
import json

p=Path(__file__).resolve().parent
x=json.loads((p/"source-values.json").read_text(encoding="utf8"))
b,j,c,e,t,f=(x[k] for k in ("bolero2","domestic_jebm","csco","esr1_secondary","tamrad","bolero5"))

def rd(x,d=6):
    return round(x,d)

def rvec(v):
    return [rd(z) for z in v]

def count_compat(n,pct):
    q=Decimal("0.1")
    return [i for i in range(n+1) if (Decimal(100*i)/n).quantize(q,rounding=ROUND_HALF_UP)==Decimal(str(pct))]

def wald(vals):
    hr, low, upper=vals
    w=.005
    lo,hi=sqrt((low-w)*(upper-w)),sqrt((low+w)*(upper+w))
    implied=(hr-w,hr+w)
    return {"publication":vals,"geometric_center":rvec([lo,hi]),
            "point_rounding_band":rvec(implied),
            "interval_can_be_log_wald":max(lo,implied[0])<=min(hi,implied[1]),
            "required_low_if_hr_and_upper_are_right":rvec([(hr-w)**2/(upper+w),(hr+w)**2/(upper-w)])}

def subgroup_table(table):
    sub=[val for key,val in table.items() if key!="Mutant"]
    s=[sum(p[i] for p in sub) for i in range(2)]
    return {"combined_row":table["Mutant"],"components_sum":s,
            "gaps":[a-b for a,b in zip(table["Mutant"],s)]}

pfs_secs=j["printed_pfs_in_progressors"]
pps=b["posthoc_pps"]
signature_primary=[pfs_secs["n"]]+sum(pfs_secs["arm_months_ci95"],[])
signature_source=[pps["n"]]+sum(pps["arm_months_ci95"],[])
a=e["reported_mutation_counts"]
assert len(signature_primary)==7 and signature_source==signature_primary
assert j["pfs_local_months"]==b["final_local"]["months"]
assert j["pfs_local_hr_ci95"]==b["final_local"]["hr_ci95"]
assert j["os_months_ci95"]==b["os_months_ci95"] and j["os_hr_ci95"]==b["os_hr_ci95"] and j["os_p"]==b["os_p"]
assert j["results_control"]==b["randomized_control"] and j["design_control"]!=b["randomized_control"]
assert sum(b["n"])==e["n_evaluable_of_randomized"][1]==724
assert set(j["design_active"]).intersection(b["randomized_control"])=={"EXE"}
assert c["dates_in_trial_summary"]==e["analysis_dates"]
assert c["printed_genotype_pfs_months"]==b["final_local"]["months"] and c["printed_genotype_pfs_months"]!=e["treated_d538g_y537s_pfs_months"]
assert a["D538G_including_double"]+a["Y537S_including_double"]-a["double"]==a["union"]
wald_results={key:wald(vals) for key,vals in e["pfs_hr_ci95"].items()}
assert not wald_results["D538G_only"]["interval_can_be_log_wald"]
assert sum(row["interval_can_be_log_wald"] for row in wald_results.values())==3
row1=subgroup_table(e["table1_mutant_and_subgroups_n_events"])
row2=subgroup_table(e["table2_placebo_mutant_and_subgroups_n_events"])
assert row1["gaps"]==row2["gaps"]==[1,1]
assert a["D538G_including_double"]-a["double"]==84 and e["table1_mutant_and_subgroups_n_events"]["D538G_only"][0]==83
assert b["final_safety_percent"]==j["final_safety_percent"]
diffs={key:v[0]-v[1] for key,v in b["final_safety_percent"].items()}
assert diffs=={"ae_discontinuation":24,"grade_3_4":26,"serious":17}
assert j["tamrad_pfs_labeled_months"]==[t["initial_ttp_months"],t["terminal_ttp_months"]]
assert rd(j["pfs_local_months"][0]-j["pfs_local_months"][1])==j["pfs_difference_described_as_mean"]
assert sum(t["n"])==111 and sum(f["n"])==159
independent_b5={k:[count_compat(n,r) for n,r in zip(f["n"],f[k])] for k in ("local_orr_percent","local_cbr_percent","all_grade_3plus_ae_percent")}
assert independent_b5=={"local_orr_percent":[[7],[1]],"local_cbr_percent":[[28],[13]],"all_grade_3plus_ae_percent":[[43],[23]]}
evaluable,randomized=e["n_evaluable_of_randomized"]
out={
   "checks_pass":True,
   "sample_sizes":{"bolero_2":sum(b["n"]),"progressors_posthoc":pps["n"],
                   "cfDNA_secondary":evaluable,"tamrad":sum(t["n"]),"bolero_5":sum(f["n"])},
   "arm_comparison":{"chinese_methods_control":j["design_control"],"chinese_results_control":j["results_control"],
                     "original_randomized_control":b["randomized_control"]},
   "postprogression_endpoint_signature":{"matches":7,"fields":signature_source},
   "all_randomized_controls":{"local_pfs_median_difference":rd(j["pfs_local_months"][0]-j["pfs_local_months"][1]),
                              "correctly_reported_os_months_ci95":j["os_months_ci95"],"correctly_reported_os_hr_ci95":j["os_hr_ci95"],
                              "correctly_reported_stratified_os_p":j["os_p"]},
   "csco_mapping":{"evaluable_percent":rd(100*evaluable/randomized),
                   "source_full_population_local_pfs_months":b["final_local"]["months"],
                   "same_treatment_genotype_pfs_months":e["treated_d538g_y537s_pfs_months"],
                   "genotype_pfs_source_deltas":rvec([q-r for q,r in zip(c["printed_genotype_pfs_months"],e["treated_d538g_y537s_pfs_months"])]),
                   "mutated_os_delta_months":rd(e["mutant_wt_os_months"][0]-c["printed_mutation_wt_os_months"][0]),
                   "parent_trial_enrollment_months":b["enrollment_months"],
                   "esr1_analysis_days_elapsed":(date.fromisoformat(e["analysis_dates"][1])-date.fromisoformat(e["analysis_dates"][0])).days},
   "esr1_genotype_totals":{"set_union":a["union"],"expected_d538g_only_if_same_set":a["D538G_including_double"]-a["double"],
                           "table1":row1,"table2":row2},
   "esr1_rounded_wald":wald_results,
   "safety_risk_difference_percentage_points":diffs,
   "qol_endpoint_thresholds":b["qol"],
   "tamrad_public_time_to_progression":j["tamrad_pfs_labeled_months"],
   "bolero_5_investigator_pfs_90_ci":f["local_pfs_hr_ci90"],
   "bolero_5_birc_pfs_90_ci":f["birc_pfs_hr_ci90"],
   "bolero_5_count_controls":independent_b5
}
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
