#!/usr/bin/env python3
"""Pure aggregate checks for published CDC reports; any ordered states are abstract."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import comb, erfc, log, sqrt
import json

TARGETS = (715, 572, 445)  # integer tenths of a percentage point
AT = {v: 1 << i for i, v in enumerate(TARGETS)}
FULL = (1 << len(TARGETS)) - 1

def tenths_half_up(p):
    return (2000*p.numerator+p.denominator)//(2*p.denominator)

def tenths_truncated(p):
    return (1000*p.numerator)//p.denominator

def percentage(p):
    return round(float(p*100), 12)

def km_states(n0, deaths):
    """Enumerate all distinct sequences of indistinguishable deaths/censors."""
    levels=set()
    @lru_cache(maxsize=None)
    def walk(n,d,s,rounded,truncated):
        levels.add(s)
        if n == 0:
            return Counter({(rounded,truncated):1})
        states=Counter()
        if d:
            u=s*Fraction(n-1,n)
            states.update(walk(n-1, d-1, u, rounded|AT.get(tenths_half_up(u),0),
                truncated|AT.get(tenths_truncated(u),0)))
        if n>d:
            states.update(walk(n-1,d,s,rounded,truncated))
        return states
    counts=walk(n0,deaths,Fraction(1),0,0)
    assert sum(counts.values())==comb(n0,deaths)
    closest=[]
    for t in TARGETS:
        target=Fraction(t,1000)
        lower=max((p for p in levels if p<target),default=Fraction(-1))
        upper=min((p for p in levels if p>target),default=Fraction(2))
        exact=target in levels
        best=min(levels,key=lambda p:(abs(target-p),-p))
        closest.append({"reported_tenths":t,"exact_equal_reachable":exact,
              "closest_fraction":str(best),"closest_percentage":percentage(best),
              "closest_strict_lower_pct":percentage(lower) if lower>=0 else None,
              "closest_strict_upper_pct":percentage(upper) if upper<=1 else None})
    obj={
        "initial_at_risk":n0,"observed_deaths":deaths,"right_censors":n0-deaths,
        "abstract_paths_total":sum(counts.values()),
        "half_up_paths_each":[sum(v for (r,_),v in counts.items() if r & (1<<i)) for i in range(3)],
        "half_up_paths_first_and_third":sum(v for (r,_),v in counts.items() if r & 5 == 5),
        "half_up_paths_matching_all_three":sum(v for (r,_),v in counts.items() if r==FULL),
        "truncated_paths_matching_all_three":sum(v for (_,t),v in counts.items() if t==FULL),
        "nearest_reachable_levels_by_point":closest}
    walk.cache_clear()
    return obj

def separate_likelihood_checks():
    # Tang et al., public Table 2 row summaries only.
    rows=[("symptoms_absent_univariable",4.991,1.306,19.072,.019),
          ("symptoms_absent_multivariable",10.579,2.272,49.268,.003),
          ("distant_metastasis_univariable",3.040,1.087,8.503,.034),
          ("distant_metastasis_multivariable",4.878,1.543,15.414,.007)]
    out={}
    for name,hr,lo,hi,p in rows:
        se=(log(hi)-log(lo))/(2*1.959963984540054)
        reconstructed=erfc(abs(log(hr)/se)/sqrt(2))
        assert round(reconstructed,3)==p
        out[name]={"reported_HR":hr,"reported_CI95":[lo,hi],"published_p":p,
                   "reconstructed_Wald_p":round(reconstructed,9)}
    return out

def main():
    scenarios = {
        "reported_followed_subset": (16,12),
        "postop_among_followed_if_one_unoperated_death_removed":(15,11),
        "all_surgery_if_11_deaths":(20,11),
        "all_surgery_if_12_deaths":(20,12),
        "all_enrolled_if_12_deaths":(21,12),
        "all_enrolled_if_13_deaths":(21,13)}
    enum={name:km_states(*s) for name,s in scenarios.items()}
    main_row=enum["reported_followed_subset"]
    assert main_row["abstract_paths_total"]==1820
    assert main_row["half_up_paths_each"]==[9,0,2]
    assert all(v["half_up_paths_matching_all_three"]==0 for v in enum.values())
    tang=[Fraction(10,23),Fraction(6,23)]
    assert [tenths_half_up(x) for x in tang]==[435,261]
    s=separate_likelihood_checks()
    possible_70_7=[k for k in range(578) if tenths_half_up(Fraction(k,577))==707]
    assert possible_70_7==[408]
    assert tenths_half_up(Fraction(19,43))==442
    assert tenths_half_up(Fraction(26,81))==321
    assert tenths_half_up(Fraction(184,577))==319
    out={
        "Yang_Kaplan_Meier":{
          "published_total":21,"hospital_source_total":6950,"surgery":20,
          "followed":16,"reported_deaths":12,"lost_follow_up":5,
          "published_tnm_counts":[8,2,5,6],"published_OS_tenths_pct":list(TARGETS),
          "published_times_months":[12,24,60],"published_median_months":39.1,
          "scenarios":enum},
        "Tang_controls":{"ascertained":25,"lost_before_analysis":2,
          "analytic":23,"published_deaths":22,"right_censored":1,
          "published_TNM_counts":[3,1,10,9],
          "ordinary_KM_examples_before_the_reported_late_censor":{
            "rates":[percentage(v) for v in tang],"compatible_deaths_by_two_horizons":[13,17]},
          "reported_Table2_Wald_checks":s},
        "Karakiewicz_source":{"source_nephrectomy_cohort":6608,
          "CDC":41,"clear_cell_candidates":5246,"matched_clear_cell":105,
          "adjusted_matched_RCC_specific_RR":1.1,"reported_p":.8,
          "matched_RCC_specific_survival_1y_5y_pct":{"CDC":[86,48],"clear_cell":[86,57]}},
        "Tokuda_source":{"institutions_invited":281,"reported_as_CDC":120,"centrally_confirmed":81,
          "not_confirmed_in_primary_review":39,"central_confirmed_fraction_pct":67.5,
          "nodal_denominator_2026_review_table":[19,43],"nodal_examined_rate_pct":percentage(Fraction(19,43)),
          "initial_distant_metastasis_count":26,"full_cohort_distant_rate_pct":percentage(Fraction(26,81)),
          "source_adjuvant_for_metastasis_or_recurrence":25,"source_reported_partial_responses":1,
          "Yang_discussion_initial_count_reading":{"one_partial_response_plus_others":1+25},
          "DSS_1y_3y_5y_10y_pct":[69.0,45.3,34.3,13.7]},
        "May_source_control":{"CDC_cases":95,
          "project_centers":16,"additional_centers":2,"DSS_1y_2y_5y_10y_pct":[60.4,47.3,40.3,32.8]},
        "Sui_and_2026_review":{"NCDB_CDC_cases":577,"metastatic_count_in_original_and_distant_count_in_review":184,
          "distant_fraction_pct":percentage(Fraction(184,577)),"review_nodal_count":277,
          "count_equivalent_to_printed_70_7_pct_if_denominator_577":408,
          "compatible_nodaldistant_intersection_if_70_7_pct_means_union_and_both_counts_complete":53},
        "Panunzio_review_control":{"SEER_CDC_cases":399,"node_positive":148,"distant_metastases":156,
          "node_pct":percentage(Fraction(148,399)),"distant_pct":percentage(Fraction(156,399))}}
    print(json.dumps(out,indent=2,sort_keys=True,allow_nan=False,ensure_ascii=False))

if __name__=="__main__":
    main()
