#!/usr/bin/env python3
"""R94: reconstruct pooled denominators and known alternative estimands."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
import json
from math import comb, erfc, sqrt, log, exp
from pathlib import Path

data=json.loads(Path(__file__).with_name("inputs.json").read_text())
trial=data["ad2000"]
hta=data["NIHR_appendix_p188"]

def pct(n,d,places=4):
    return format((Decimal(100)*n/d).quantize(Decimal(1).scaleb(-places),rounding=ROUND_HALF_UP),f".{places}f")

def candidates(target,d):
    return [n for n in range(d+1) if pct(n,d,len(target.split(".")[1]) if "." in target else 0)==target]

def duration_arms():
    raw=data["guideline"]["cited"]["29"]
    fits=[]
    for n in range(1,raw["randomized_total"]):
        N=[n,raw["randomized_total"]-n]
        counts={}
        for k in ("complete_pct","ae_discontinue_pct","at_maximum_dose_pct"):
            possibilities=[candidates(rate,denom) for rate,denom in zip(raw[k],N)]
            if any(len(x)!=1 for x in possibilities):
                break
            counts[k]=[x[0] for x in possibilities]
        else:
            fits.append((N,counts))
    assert len(fits)==1
    return fits[0]

def fisher(a,n,b,m):
    sn=a+b
    low,high=max(0,sn-m),min(sn,n)
    def mass(k):
        return Fraction(comb(n,k)*comb(m,sn-k),comb(n+m,sn))
    q=mass(a)
    return float(sum((mass(i) for i in range(low,high+1) if mass(i)<=q),Fraction()))

def observed_rows():
    run,rr,active,still=(trial[x] for x in ("runin_by_arm_HTA","rerandomized_by_arm_HTA","under_study_at_week60_HTA","still_taking_trial_drug_at_week60_HTA"))
    assert sum(run)==565 and sum(rr)==486
    excluded=[n-a for n,a in zip(rr,active)]
    discontinued_risk=[n-s for n,s in zip(active,still)]
    not_taking=[n-s for n,s in zip(rr,still)]
    assert excluded==[59,72]
    assert all(x+y==z for x,y,z in zip(excluded,discontinued_risk,not_taking))
    return {"initial_randomized":trial["randomized_total_results_paragraph"],"runin":run,"rerandomized":rr,
            "start_stage_gap":sum(run)-sum(rr),
            "at_week_60_remaining_in_study_risk_set":active,
            "at_week_60_removed_from_conditional_denominator":excluded,
            "at_week_60_still_on_trial_drug":still,
            "at_week_60_continuing_among_risk_set_pct":[pct(s,n) for s,n in zip(still,active)],
            "at_week_60_not_on_trial_drug_within_risk_set":discontinued_risk,
            "at_week_60_continuing_among_all_second_randomized_pct":[pct(s,n) for s,n in zip(still,rr)],
            "at_week_60_not_on_trial_drug_among_all_second_randomized":not_taking,
            "at_week_60_not_on_trial_drug_among_all_second_randomized_pct":[pct(s,n) for s,n in zip(not_taking,rr)]}

def reconstruction():
    n1,n2=hta["baseline_two_arm_labels"]
    res={}
    for name in ("severity","age_strata"):
        totals=[sum(x) for x in hta[name]]
        res[name]={"column_sum":totals,"difference_from_heading":[totals[0]-n1,totals[1]-n2]}
    res["149_as_pct_of_283"]=pct(149,n1)
    res["numbers_consistent_with_printed_49_pct_if_n_282_or_283"]={str(n):candidates("49",n) for n in (282,283)}
    return res

def risk_summary(raw):
    rr,lo,hi,reported=raw
    se=(log(hi)-log(lo))/(2*1.959963984540054)
    from_rr=erfc(abs(log(rr)/se)/sqrt(2))
    mid=exp((log(hi)+log(lo))/2)
    from_mid=erfc(abs(log(mid)/se)/sqrt(2))
    return {"printed":raw,"standard_error_implied_by_log_CI":round(se,8),
            "approx_p_from_rounded_RR_and_CI":round(from_rr,8),
            "approx_p_from_log_midpoint_and_CI":round(from_mid,8)}

n,cmp=duration_arms()
assert n==[56,55] and cmp["complete_pct"]==[50,38] and cmp["ae_discontinue_pct"]==[6,12]
out={"AD2000_ADL_or_institutionalisation":risk_summary(trial["disability_or_institution_rr"]),
     "AD2000_institutionalisation":risk_summary(trial["institutionalisation_rr"]),
     "AD2000_coverage_and_complements":observed_rows(),
     "NIHR_baseline_as_printed":reconstruction(),
     "Wilkinson_2002_exact_integer_reverse_map":{"arms":n,"numerators":cmp,
       "completion_crude_fisher_2sided":round(fisher(cmp["complete_pct"][0],n[0],cmp["complete_pct"][1],n[1]),9),
       "AE_discontinuation_crude_fisher_2sided":round(fisher(cmp["ae_discontinue_pct"][0],n[0],cmp["ae_discontinue_pct"][1],n[1]),9)},
     "trial_time_fixed_citations":{
        "Rossler_actual_weeks":26,
        "guideline_phrase_years_1_to_5_in_weeks_using_52":[52,260],
        "Rossler_weeks_divided_by_lower_bound":0.5,
        "Bullock_two_years_in_weeks_approx":104,
        "guideline_Bullock_weeks":24,
        "Pirttila_open_extension_months":24,
        "Pirttila_max_total_exposure_months":36,
        "Lanctot_meta_study_duration_windows_weeks":[[12,14],[24,52]],
        "Pirttila_projected_untreated_minus_observed_treated_36m":9.6}}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
