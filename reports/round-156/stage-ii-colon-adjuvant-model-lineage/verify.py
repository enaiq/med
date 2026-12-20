#!/usr/bin/env python3
"""Audit aggregate counts, original parameter roles, economic arithmetic and Weibull conventions."""
import json
import math
from decimal import Decimal as D
from pathlib import Path

def difference_range(a, b):
    # Two separately rounded two-decimal values give a difference radius of .01.
    x = a - b
    return (x - D(".01"), x + D(".01"))

def printed_slope_window(q1, c1, q0, c0):
    cost_bounds = difference_range(c1,c0)
    qaly_bounds = difference_range(q1,q0)
    assert qaly_bounds[0] * qaly_bounds[1] > 0
    values = [a/b for a in cost_bounds for b in qaly_bounds]
    return (c1-c0)/(q1-q0), (min(values),max(values))

def compare(Table,arm,baseline):
    t,b=Table[arm],Table[baseline]
    nominal,window=printed_slope_window(D(t["qaly"]),D(t["cost"]),D(b["qaly"]),D(b["cost"]))
    return {"nominal":float(nominal),"conservative_rounding_window":[float(x) for x in window]}

def match(xs,ys):
    return sum(a == b for a,b in zip(xs,ys))

def main():
    d=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
    cn=d["china_markov_2023"]
    idea=d["source_idea"]
    im=d["source_impact"]
    mosa=d["source_mosaic"]
    w=d["source_wen"]
    ay=d["source_ayvaci"]
    s=d["source_sargent"]
    q=d["quasar"]
    t=cn["methods_cohorts"]; r=cn["reported_results_total"]["chemotherapy"]
    short=idea["CAPOX"][0]+idea["FOLFOX"][0]; long=idea["CAPOX"][1]+idea["FOLFOX"][1]
    methods = t["LV5FU_MOSAIC"]+t["CAPOX_IDEA"]+t["FOLFOX_IDEA"]
    assert (t["CAPOX_IDEA"], t["FOLFOX_IDEA"]) == (idea["CAPOX"][1],idea["FOLFOX"][1])
    assert methods == 1921 and r-methods == short == 1639 and long == 1634
    assert short+long == idea["mITT"] and r == idea["mITT"]+mosa["high_risk_FL_FOLFOX"][0]
    assert sum(mosa["high_risk_FL_FOLFOX"]) == mosa["high_risk"]
    assert t["observation_IMPACT"] == im["observation"]
    assert im["observation"] + im["chemo"] == im["B2_pooled_n"]
    assert len(cn["transition_names"]) == 11
    c1=cn["lv5fu_toxicity"]; c2=cn["folfox_toxicity"]; c3=cn["capox_toxicity"]
    n12=match(c1,c2); nF=match(c2,w["FOLFOX"]); nC=match(c3,w["CAPOX"])
    assert n12 == 11 and nF == 11 and nC == 11
    def states(x):
        return [math.fsum(x[:3]), math.fsum(x[3:6]), math.fsum(x[6:])]
    assert all(all(abs(z-1) <= 1.e-12 for z in states(x)) for x in (c1,c2,c3))
    assert list(cn["utility"].values()) == ay["well_mild_severe"]
    assert s["eight_year_OS_in_stageII_within_subset"] == cn["sargent_eight_year_OS"]
    assert len(idea["DFS_composite"]) == 3
    table=cn["economic_table5"]
    base_slopes={arm:compare(table,arm,"observation") for arm in ("LV5FU","FOLFOX","CAPOX")}
    for arm, entry in base_slopes.items():
        low,high=entry["conservative_rounding_window"]
        assert low <= float(table[arm]["icer_against_observation"]) <= high
        entry["printed"] = float(table[arm]["icer_against_observation"])
    incremental=compare(table,"FOLFOX","CAPOX")
    assert base_slopes["CAPOX"]["conservative_rounding_window"][1] < incremental["conservative_rounding_window"][0]
    wd=cn["p_dist_weibull"]
    lam,shape=wd["progression_to_death_lambda"],wd["progression_to_death_shape"]
    def H(t):return lam * t**shape
    def unconditional(t):return -math.expm1(-H(t))
    conditional_y2=-math.expm1(H(1)-H(2))
    two_step_as_if_each_CDF_were_transition=1-(1-unconditional(1))*(1-unconditional(2))
    assert unconditional(2) > conditional_y2 > unconditional(1)
    assert two_step_as_if_each_CDF_were_transition > unconditional(2)
    qrr=q["all_cause_death_RR"]
    lo,hi=q["death_RR_95"]
    base=q["reference_five_year_baseline_mortality"]
    assert q["rec_2year_guideline"]["estimate"] == q["estimated_overall_survival_title_transmission"]["estimate"]
    assert qrr != q["rec_2year_guideline"]["estimate"]
    assert sum(q["groups_n"]) == q["randomized"]
    out={
     "pin":d["fixed_commit"],
     "flow":{
       "IDEA_T3_CAPOX_FOLFOX_total":[idea["CAPOX"][0],idea["FOLFOX"][0],short],
       "IDEA_T6_CAPOX_FOLFOX_total":[idea["CAPOX"][1],idea["FOLFOX"][1],long],
       "IDEA_primary_mITT":idea["mITT"],"IDEA_initial_randomized":idea["randomized"],
       "Zhang_chemotherapy_declared_sum":methods,"Zhang_Results_chemotherapy":r,
       "difference":r-methods,"MOSAIC_287_plus_all_IDEA":mosa["high_risk_FL_FOLFOX"][0]+idea["mITT"],
       "IMPACT_B2_observation_control":im["observation"]},
     "table1_lineage":{
       "Zhang_LV5FU_vs_Zhang_FOLFOX_same_cells":n12,
       "Zhang_FOLFOX_vs_Wen_FOLFOX_same_cells":nF,
       "Zhang_CAPOX_vs_Wen_CAPOX_same_cells":nC,
       "state_row_totals":[states(x) for x in (c1,c2,c3)],
       "same_utility_numbers_as_cited_colon_Ayvaci_Table3":list(cn["utility"].values())},
     "model_fixed_assumptions":{
       "IDEA_event_types":idea["DFS_composite"],
       "Zhang_labelled_DFS_outflow":wd["failure_state_from_DFS"],
       "year1_death_cumulative":unconditional(1),
       "year2_death_cumulative":unconditional(2),
       "year2_conditional_among_survivors":conditional_y2,
       "year2_if_wrongly_repeated_CDF":two_step_as_if_each_CDF_were_transition,
       "fitted_scale_shape_implied_median_months":12*(math.log(2)/lam)**(1/shape)},
     "table5":{
       "each_strategy_against_observation":base_slopes,
       "FOLFOX_against_CAPOX_in_cost_effectiveness_order":incremental,
       "two_adjacent_slope_windows_disjoint":True},
     "citation_checks":{
       "Sargent_parent_and_randomized_comparison_upper_N":[s["parent_all_trials"],s["subset_randomized_to_adjuvant_vs_surgery"]],
       "QUASAR_competing_transferred_0_71_role":"2-year recurrence",
       "QUASAR_randomized_all_cause_death_RR_CI95":[qrr,q["death_RR_95"]],
       "QUASAR_conditional_five_year_OS_gain_pp":[100*base*(1-qrr),100*base*(1-hi),100*base*(1-lo)]}}
    print(json.dumps(out,ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
