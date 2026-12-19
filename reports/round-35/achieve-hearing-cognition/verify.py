#!/usr/bin/env python3
"""Replay interval attribution, subgroup rates and raw-denominator controls."""
import argparse
import json
import math
from pathlib import Path
from statistics import NormalDist

def overlap(a,b):
    return max(0,min(a[2],b[2])-max(a[1],b[1]))

def audit(i):
    c=i["cantuaria_2024"]
    a=i["achieve_2023"]
    j=i["choice_2026"]
    true,wrong,aid=[c[k] for k in ("no_aid_and_hearing_loss","china_2026_consensus_no_aid","aid_and_hearing_loss")]
    assert wrong==c["better_ear_severe_hearing_loss"] and wrong!=true
    assert aid==c["china_2026_consensus_aid"]
    assert a["all"]["n"]==a["ARIC"]["n"]+a["de_novo"]["n"]==a["all"]["n_intervention"]+a["all"]["n_control"]
    assert j["randomized_total"]==j["randomized_aid"]+j["randomized_control"]
    assert j["randomized_total"]-j["completed"]==j["imputed_aid"]+j["imputed_education"]+2*j["diagnosis_carried_forward_per_group"]
    def frac(x):
        return round(x,9)
    z2=2*NormalDist().inv_cdf(0.975)
    def logse(r):
        return math.log(r[2]/r[1])/z2
    def change(a):
        h,s=a["group_change"]
        d=h-s
        assert round(d,3)==a["difference"][0]
        return {"difference_from_displayed_SD_means":frac(d),"difference_divided_by_absolute_control_decline_percent":frac(100*d/abs(s))}
    def pairs(v):
        return [frac(100*v[k][0]/v[k][1]) for k in ("aid","control")]
    a_all,a_ARIC=change(a["all"]),change(a["ARIC"])
    assert round(a_ARIC["difference_divided_by_absolute_control_decline_percent"])==a["ARIC"]["relative_percent_source"]
    return {
      "consensus_ci_matches_other_original_exposure_exactly":True,
      "consensus_and_original_no_aid_log_interval_implied_approximate_standard_errors":[frac(logse(r)) for r in (wrong,true)],
      "overlap_with_aid_interval_original_and_consensus":[frac(overlap(r,aid)) for r in (true,wrong)],
      "achieve_ARIC_share_of_sample_percent":frac(100*a["ARIC"]["n"]/a["all"]["n"]),
      "achieve_all":a_all,"achieve_ARIC":a_ARIC,"achieve_de_novo_difference_CI":a["de_novo"]["difference"],
      "choice_observed_followup_percent":frac(100*j["completed"]/j["randomized_total"]),
      "choice_complete_case_missing_with_prior_diagnosis_carried_forward":j["randomized_total"]-j["completed"],
      "choice_raw_per_protocol_primary_percent":pairs(j["per_protocol_primary"]),
      "choice_raw_per_protocol_secondary_percent":pairs(j["per_protocol_secondary"]),
      "choice_imputed_table_rounded_marginal_naive_RD_pp_and_ratio":[[frac(u-v),frac(u/v)] for u,v in (j["primary_percents"],j["secondary_percents"])]}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    a=p.parse_args()
    base=Path(__file__).resolve().parent
    output=json.dumps(audit(json.loads((base/"inputs.json").read_text())),ensure_ascii=False,indent=2,sort_keys=True)+"\n"
    if a.check:
        assert output==(base/"results.json").read_text()
        print("Reproduction matches results.json")
    else:
        print(output,end="")
