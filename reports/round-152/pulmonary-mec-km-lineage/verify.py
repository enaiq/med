#!/usr/bin/env python3
"""Audit printed PMEC cohort aggregates. No network or participant observations."""
import json
from functools import lru_cache
from fractions import Fraction as F
from math import erfc, exp, floor, log, sqrt
from statistics import NormalDist

# Wiley Table 2; the label "missing" represents the publisher's dash.
TABLE2 = {
    "sex": [[25, "100", "96.0", "85.7"], [20, "100", "94.7", "82.8"]],
    "age": [[27, "100", "94.7", "88.0"], [18, "100", "96.0", "81.4"]],
    "smoking": [[25, "100", "90.0", "84.7"], [20, "100", "100", "84.9"]],
    "stage": [[22, "100", "100", "100"], [23, "100", "91.3", "69.1"]],
    "histological_grade": [[11, "100", "81.8", None], [34, "100", "100", "96.3"]],
    "lymph_nodes": [[11, "100", "81.8", None], [34, "100", "100", "96.4"]],
    "treatment": [[32, "93.8", "87.5", "18.8"], [13, "92.3", "69.2", "0.00"]],
    "maml2": [[34, "100", "100", "96.4"], [6, "100", "66.7", None]],
}
Z=NormalDist().inv_cdf(.975)

def q(x):
    return round(float(x),10)

def band(s, decimals=None):
    d = decimals if decimals is not None else len(s.partition(".")[2])
    err = F(1,2*10**d)
    return max(F(0),(F(s)-err)/100), min(F(1),(F(s)+err)/100)

def maximum_events(n, s):
    # For ordinary KM with n initial participants/one entry time:
    # no censoring supplies the upper survival envelope (n-D)/n.
    lo,_=band(s)
    return min(n, floor(n*(1-lo)))

def gg_triplet(r,d):
    surv=F(r-d,r)
    greenwood=F(d,r*(r-d))
    w=sqrt(greenwood)/abs(log(surv))
    g=log(-log(surv))
    lower=exp(-exp(g+Z*w))
    upper=exp(-exp(g-Z*w))
    return [f"{100*float(t):.1f}" for t in (surv,lower,upper)]

def direct_fraction_counts(n, vals):
    out=[]
    for v in vals:
        lo,hi=band(v)
        out.append([k for k in range(n+1) if lo<=F(k,n)<=hi])
    return out

def profiles(n,target):
    # Abstract death-risk factors listed only in memory for a consistency control.
    lo,hi=band(target)
    out=[]
    def walk(r,s,ds):
        if s<lo:
            return
        if s<=hi:
            out.append(ds)
            return
        if r>=2:
            walk(r-1,s,ds)
            walk(r-1,s*(r-1)/r,ds+(r,))
    walk(n,F(1),())
    return out

def can_pool(n,m,seq_a,seq_b,target):
    a_set,b_set=set(seq_a),set(seq_b)
    end_a=seq_a[-1] if seq_a else n+m+1
    end_b=seq_b[-1] if seq_b else n+m+1
    goal_l,goal_h=band(target)
    # Bounds over all interleavings with the prespecified marginal factors.
    @lru_cache(None)
    def tail(a,b):
        if a<end_a and b<end_b:
            return F(1),F(1)
        opts=[]
        if a:
            c=F(a+b-1,a+b) if a in a_set else F(1)
            opts.append(tuple(c*t for t in tail(a-1,b)))
        if b:
            c=F(a+b-1,a+b) if b in b_set else F(1)
            opts.append(tuple(c*t for t in tail(a,b-1)))
        return min(t[0] for t in opts),max(t[1] for t in opts)
    @lru_cache(None)
    def walk(a,b,s):
        left,right=tail(a,b)
        if s*right<goal_l or s*left>goal_h:
            return False
        if a<end_a and b<end_b:
            return goal_l<=s<=goal_h
        return bool(
            (a and walk(a-1,b, s*F(a+b-1,a+b) if a in a_set else s))
            or (b and walk(a,b-1,s*F(a+b-1,a+b) if b in b_set else s))
        )
    return walk(n,m,F(1))

def main():
    calendar=[4,0,4,0] # Published aggregates: four deaths, none by 1y; all by 3y; none afterward.
    numeric=[(s[2],s[3]) for group in TABLE2.values() for s in group if s[2] is not None and s[3] is not None]
    declines=sum(F(x)>F(y) for x,y in numeric)
    first_low=sum(F(s[1])<100 for group in TABLE2.values() for s in group)
    full=["sex","smoking","stage","histological_grade","lymph_nodes"]
    maxima={k:sum(maximum_events(n,s3) for n,_,s3,_ in TABLE2[k]) for k in full}
    assert len(numeric)==13 and declines==12 and first_low==2 and set(maxima.values())=={2}
    lo96,hi96=band("96.0")
    necessary_r=[r for r in range(2,46) if lo96<=F(r-1,r)<=hi96]
    assert necessary_r==[25] and F(43,45)<lo96
    assert F(17,18)<lo96 and F(21,22)<lo96  # 22 possible below age 45 with `n=45, median age 49`.
    reps={key:gg_triplet(n,d) for key,n,d in [
        ("matching_age_and_men",25,1),("matching_age_and_women",19,1),
        ("maml2_negative_three_year",6,2),("node_negative_five_year",28,1),
        ("low_grade_five_year",27,1),("stage_two_to_four_three_year",23,2),
    ]}
    assert reps["matching_age_and_men"]==["96.0","74.8","99.4"]
    assert reps["matching_age_and_women"]==["94.7","68.1","99.2"]
    assert reps["maml2_negative_three_year"]==["66.7","19.5","90.4"]
    assert reps["node_negative_five_year"]==["96.4","77.2","99.5"]
    assert F("96.35")>F("90.45") # one-decimal rounding in percent units.
    ther=[direct_fraction_counts(n,[v1,v3,v5]) for n,v1,v3,v5 in TABLE2["treatment"]]
    assert ther==[[[30],[28],[6]],[[12],[9],[0]]]
    shen_chi={k:q(erfc(sqrt(v/2))) for k,v in {"treatment":2.223,"stage":6.35}.items()}
    chi_bounds=[q(erfc(sqrt(v/2))) for v in [2.2235,2.2225]]
    assert chi_bounds[1]<.4545
    assert round(shen_chi["stage"],3)==.012
    # Domestic grouped percentages: a value printed as 1 in a percentage column.
    lo1,hi1=band("1")
    assert F(1,7)>hi1
    dom_n_poss=[r for r in range(2,8) if band("83.3")[0]<=F(r-1,r)<=band("83.3")[1]]
    assert dom_n_poss==[6]
    a,b=profiles(18,"72.2"),profiles(11,"72.7")
    exact_control=sum(can_pool(18,11,x,y,"65.5") for x in a for y in b)
    assert len(a)*len(b)==18 and exact_control==18
    result={
        "shen_table2":{
            "printed_aggregate_fields":TABLE2,
            "event_context":{"death_total":calendar[0],"by_one_year":calendar[1],
                 "by_three_years":calendar[2],"after_three_years":calendar[3]},
            "numeric_3y_5y_pairs":len(numeric),"pairs_with_decline":declines,"first_year_cells_below_100":first_low,
            "full_partition_event_count_upper_bounds_at_three_years":maxima,
            "full_partition_initial_n":45,
            "age_lt45_table_n":18,"age_lt45_n_upper_from_published_median":22,
            "age_specific_ceiling_if_any_event":q(F(17,18)),
            "ceiling_if_any_event_using_only_n45_and_median49":q(F(21,22)),
            "necessary_risk_for_96_0_under_no_delayed_entry":necessary_r,
            "log_log_95_percent_aggregate_fingerprints":reps,
            "fraction_compatible_numerators_treatment_not_observed_counts":ther,
            "logrank_chi_squared_1df_recomputed_p":shen_chi,
            "treatment_recomputed_p_with_rounding_bounds":chi_bounds,
            "maml2_test_denominator":40,"maml2_positive_in_abstract_tables":34,"maml2_positive_in_body":6,
        },
        "domestic_29_patient_positive_and_negative_controls":{
            "no_adjuvant_therapy_n":7,"printed_percentage_row":[1,1,83.3],
            "smallest_positive_unweighted_no_late_entry_KM_n7":q(F(1,7)),
            "alternative_proportion_recode_n7_compatible":bool(dom_n_poss),
            "global_and_sex_one_year_point_estimates_formal_compatibility":bool(exact_control),
            "marginal_profile_combinations":len(a)*len(b),"compatible_profile_combinations":exact_control,
            "same_table_adjuvant_logrank_chi_squared_1df_recomputed_p":q(erfc(sqrt(1.404/2))),
        },
        "independent_soochow_cohort_2025":{
            "all":26,"maml2_tested":21,"maml2_positive":11,"recomputed_positivity_percent":q(F(1100,21))
        },
    }
    print(json.dumps(result,ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
