"""R145. Reproduce printed aggregate survival constraints without case data."""
from fractions import Fraction as F
from math import ceil, log, sqrt
from statistics import NormalDist
import json
import re
import sys


def band(d):
    """A percent printed to one place, as an exact half-ulp interval."""
    val = F(d)
    return ((val-F(1,20))/100, (val+F(1,20))/100)


def states(at_risk, cap, show, start_death=0, initial=F(1)):
    """States at a timepoint; arbitrary ordering of deaths and censoring.
    Adjacent deaths with no censor between them telescope to ordinary tied KM.
    """
    lo, hi = band(show)
    levels = [set() for _ in range(at_risk+1)]
    levels[at_risk].add((start_death,initial))
    found = set()
    for r in range(at_risk,-1,-1):
        for d, p in levels[r]:
            if lo <= p < hi:
                found.add((r,d,p))
            if r and p >= lo:
                levels[r-1].add((d,p))
                if d < cap:
                    levels[r-1].add((d+1,p*F(r-1,r)))
    return found


def rounded(m):
    return round(float(m), 12)


def pair_horizons(n,dcap,first,last):
    points = set()
    for risk,d,p in states(n,dcap,first):
        for _,e,_ in states(risk,dcap,last,d,p):
            points.add((d,e))
    return sorted(points)


def cox(h,l,u,d):
    z=NormalDist().inv_cdf(.975)
    lwide = F(l)-F(1,2000)
    uwide = F(u)+F(1,2000)
    cap=log(uwide/lwide)/(2*z)
    floor=2/sqrt(d)
    return {"published_hr":h,"published_ci":[l,u],"event_count":d,
            "logscale_ci_center_hr":rounded(sqrt(float(F(l)*F(u)))),
            "rounded_width_se_upper":rounded(cap),
            "information_se_lower":rounded(floor),
            "events_min_ordinary_wald":ceil(4/cap**2)}


def words(s):
    return re.findall(r"[A-Za-z]+",s.lower())


def method_match(x):
    if type(x) is not list or len(x)!=2 or any(type(t) is not str or len(t)>400 for t in x):
        raise ValueError("Provide exactly two short public methodology sentences")
    a,b = map(words, x)
    return {"token_counts":[len(a),len(b)], "all_tokens_equal":a==b,
            "same_punctuation_and_text_modulo_whitespace":" ".join(x[0].split())==" ".join(x[1].split())}


def default():
    n, negative, positive, max_deaths = 22,16,6,8
    fifth = "68.2"
    tenth = "31.8"
    all5 = {d for _,d,_ in states(n,max_deaths,fifth)}
    neg_deaths = {d for _,d,_ in states(negative,max_deaths,"81.3")}
    pos_deaths = {d for _,d,_ in states(positive,max_deaths,"16.7")}
    required = min(neg_deaths)+min(pos_deaths)
    assert required == max(all5) == 7
    prev_then_censor_then_last = F(n-required+1,n)*F(n-required-1,n-required)
    assert prev_then_censor_then_last < band(fifth)[0]
    neg_no_censor = F(negative-min(neg_deaths),negative)
    pos_no_censor = F(positive-min(pos_deaths),positive)
    assert neg_no_censor == F(7,8) and pos_no_censor == F(1,6)
    assert not band("81.3")[0] <= neg_no_censor < band("81.3")[1]
    assert band("16.7")[0] <= pos_no_censor < band("16.7")[1]
    pairs = pair_horizons(n,max_deaths,fifth,tenth)
    assert pairs == [(4,7),(5,8)]
    assert band("44.4")[1] < F(1,2) < band("84.6")[0]
    age=[13,"76.9",9,"44.4",".003"]
    recur=[13,"76.9",9,"44.4",".003"]
    sexes=[13,"76.9",9,"77.8",".895"]
    a=cox("3.272","1.068","10.024",max_deaths)
    s=cox("3.59","1.388","9.283",max_deaths)
    assert (a["events_min_ordinary_wald"],s["events_min_ordinary_wald"])==(13,18)
    return {
       "source_units": {"primary_person_count":n,"negative_margin":negative,"positive_margin":positive,
                        "documented_total_deaths":max_deaths,"disease_deaths":6,"other_deaths":2},
       "five_year": {"printed": {"all":fifth,"negative_margin":"81.3","positive_margin":"16.7"},
                     "all_death_counts_defensible_in_isolation":sorted(all5),
                     "negative_margin_counts_defensible_in_isolation":sorted(neg_deaths),
                     "positive_margin_counts_defensible_in_isolation":sorted(pos_deaths),
                     "necessary_joint_early_deaths":required,
                     "maximum_with_effective_censor_before_last":rounded(prev_then_censor_then_last),
                     "survival_without_effective_censor_all":rounded(F(n-required,n)),
                     "survival_without_effective_censor_negative":rounded(neg_no_censor),
                     "survival_without_effective_censor_positive":rounded(pos_no_censor),
                     "joint_rounding_condition_passes":False},
       "cross_horizon": {"printed_percent_5_and_10_years":[fifth,tenth],
                         "compatible_aggregate_event_count_pairs_overall_only":pairs,
                         "compatible_with_margin_event_bound":any(i>=required for i,_ in pairs)},
       "size_median": {"size_threshold_cm":6,"small_5y_percent":"44.4",
                       "small_reported_median_months":123,
                       "small_median_constraint_months_at_most":60,
                       "large_5y_percent":"84.6","large_reported_median_months":61},
       "duplicate_public_aggregate_cells": {
            "age_vs_recurrence":sum(x==y for x,y in zip(age,recur)),
            "age_vs_sex_control":sum(x==y for x,y in zip(age,sexes)),
            "compare_fields":len(age),
            "age_p_table":".003","age_p_prose":".021",
            "table1_sex_p":".895","table1_site_p":".910"},
       "table2_conditional_Cox": {"age":a,"tumor_size":s},
       "reported_Histology_or_site_mother_frames": {
          "dalian_site_counts":[15,5,2],"dalian_sum":sum([15,5,2]),
          "pkuph_mcs_all_sites":27,"seer_chest_wall":779,
          "seer_9220":709,"seer_max_9240_codes":779-709},
       "public_methods_comparison_observed": {"identical_consecutive_words":21,"punctuation_same":True},
       "literature_boundaries": {"wu_window":[1996,2018],"wu_ref8_publication_year":1993,
                                "wang_prior_english_results":6,"wang_prior_french_outside_review":1,
                                "wang_mixed_review_total_with_own":7},
    }


if not sys.argv[1:]:
    ans=default()
elif sys.argv[1:]==["--compare-method-sentences"]:
    ans=method_match(json.loads(sys.stdin.read(1024)))
else:
    raise SystemExit("Run the default statistic check, or --compare-method-sentences.")
print(json.dumps(ans,ensure_ascii=False,sort_keys=True,indent=2))
