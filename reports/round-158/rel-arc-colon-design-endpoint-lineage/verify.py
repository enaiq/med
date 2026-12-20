#!/usr/bin/env python3
"""Audit the published RELARC trial accounting and the Table 3 design labels."""
import json
from math import ceil, erfc, sqrt
from pathlib import Path
from statistics import NormalDist

def normal_p_2_proportions(a,b,counts):
    n,m=counts
    p=(a+b)/(n+m)
    z=(a/n-b/m)/sqrt(p*(1-p)*(1/n+1/m))
    return erfc(abs(z)/sqrt(2))

def pct(n,d):
    return round(100*n/d,6)

def main():
    d=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
    ed=d["editorial"]
    r=d["rel"]
    p,s,y,f=[r[k] for k in ("protocol","short","three","five")]
    assert sorted(x["ref"] for x in ed["rows"])==[38,53,55]
    compare=[x for x in ed["rows"] if x["printed_randomized"]!=x["true_randomized"]]
    assert len(compare)==3 and sum(x.get("printed_observational",False) for x in compare)==2
    assert ed["rows"][-1]["groups"]==[496,508] and sum(ed["rows"][-1]["groups"])==1004
    assert ed["rows"][-1]["source_original_primary"]==ed["rows"][-1]["table_described_primary_hypothesis"]
    assert ed["rows"][-1]["source_original_primary"]!=ed["rows"][-1]["table_primary_column"]
    assert ed["rel_endpoint"]["origin"]!=p["dfs_time_origin"]
    assert set(p["dfs_events"])-set(ed["rel_endpoint"]["events_listed"])=={"death"}
    assert p["planned_masked"]!=s["actual_masked"]
    z=NormalDist()
    pa, pb=p["expected_DFS"]
    pm=(pa+pb)/2
    n_formula=(z.inv_cdf(1-p["two_sided_alpha"]/2)*sqrt(2*pm*(1-pm))+z.inv_cdf(p["power"])*sqrt(pa*(1-pa)+pb*(1-pb)))**2/(pa-pb)**2
    n_per=p["efficacy_number_per_arm"]
    assert ceil(n_formula)==n_per
    n_needed=2*n_per
    n_plan=p["printed_planned_random_total"]
    loss=p["printed_dropout_fraction"]
    assert sum(s["randomized"])==n_plan and sum(s["mITT"])==sum(y["mITT"])==f["mITT_total"]==995
    attr=[a-b for a,b in zip(s["randomized"],s["mITT"])]
    assert sum(attr)==s["excluded"]==77
    rate_loss=100*(1-n_needed/n_plan)
    plan_keep=n_plan*(1-loss)
    n_rand_for_keep=2*ceil(n_per/(1-loss))
    assert n_rand_for_keep==1118 and round(rate_loss,3)==16.604
    assert 1072<n_rand_for_keep and f["mITT_total"]>n_needed
    good=[]
    for src,label in [("vascular","vascular_injury_count"),("severe","severe_III_IV_count"),("all_postop","all_postop_count")]:
        i,j=s[label]; n,m=s["mITT"]; pp=normal_p_2_proportions(i,j,[n,m])
        assert round(pp,2 if src=="all_postop" else 3)==s[src+"_p"], (src,pp)
        good.append({"outcome":src,"event_count":[i,j],"denominators":[n,m],"exact_rates_pct":[pct(i,n),pct(j,m)],"unadjusted_pearson_p":round(pp,9)})
    cent=s["central_positive_CME"]; obs=s["central_sampled_CME"]
    assert cent<obs<s["mITT"][0] and s["central_isolated_positive_sampled_CME"]==0
    individual_values=[pct(cent,obs),pct(cent,s["mITT"][0]),pct(cent,s["randomized"][0])]
    assert round(individual_values[0])==round(individual_values[1])==3 and round(individual_values[2])==2
    assert y["DFS_hr_ci_p"][0]==f["OS_hr_ci_p"][0] and y["DFS_hr_ci_p"]!=f["OS_hr_ci_p"]
    out={"fixed_commit":d["fixed_commit"],
         "editorial_three_assignments_mismatched":[[x["name"],x["ref"]] for x in compare],
         "RESECTAT_groups":ed["rows"][-1]["groups"],
         "RELARC_three_year_DFS_definition":{"protocol_events":p["dfs_events"],"table_events":ed["rel_endpoint"]["events_listed"],"protocol_origin":p["dfs_time_origin"],"table_origin":ed["rel_endpoint"]["origin"],"protocol_planned_blind":p["planned_masked"],"2021_published_actual_blind":s["actual_masked"]},
         "RELARC_design_numbers":{"per_arm_familiar_normal_approximation":round(n_formula,6),"printed_evaluable":n_needed,"planned_random":n_plan,"multiply_evaluable_by_1_2":round(n_needed*(1+loss),2),"expected_retained_if_loss_is_among_randomized":round(plan_keep,2),"minimum_balanced_randomized_with_20pct_reduction":n_rand_for_keep,"maximum_loss_percent_in_printed_plan_to_reach_894":round(rate_loss,6),"postrandomization_exclusion_counts":attr,"observed_excluded":sum(attr),"observed_actual_modified_ITT":f["mITT_total"],"observed_excluded_pct":pct(sum(attr),n_plan)},
         "RELARC_30_day_or_intraoperative_count_controls":good,
         "RELARC_central_lymph_nodes":{"numerator_formally_reported":cent,"observed_only_biopsied_CME":[cent,obs],"coverage_of_CME_mITT_percent":pct(obs,s["mITT"][0]),"measured_positive_pct":individual_values[0],"other_divisors_numeric_only":[[cent,s["mITT"][0],individual_values[1]],[cent,s["randomized"][0],individual_values[2]]]},
         "RELARC_3y_DFS_and_5y_OS_same_HR_different_CI_and_p":[y["DFS_hr_ci_p"],f["OS_hr_ci_p"]]}
    print(json.dumps(out,ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
