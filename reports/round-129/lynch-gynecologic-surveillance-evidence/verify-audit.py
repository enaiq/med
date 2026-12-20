#!/usr/bin/env python3
"""Reproduce only public aggregate checks using the Python standard library."""
import json
from fractions import Fraction as F
from math import comb, erfc, exp, pi, prod, sqrt
from pathlib import Path

D = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))


def f(z):
    return round(float(z), 12)


def bounds(v, percent=False):
    v = str(v)
    p = len(v.split(".")[-1]) if "." in v else 0
    h = F(1, 2*10**p)
    d = 100 if percent else 1
    return (F(v)-h)/d, (F(v)+h)/d


def possible_denominators(k, pct, largest):
    lo, hi = bounds(pct, percent=True)
    return {n for n in range(max(1,k),largest+1) if lo <= F(k,n) < hi}


def possible_numerators(n, pct):
    lo, hi = bounds(pct, percent=True)
    return [k for k in range(n+1) if lo <= F(k,n) < hi]


def common_denominators(pairs, largest):
    return sorted(set.intersection(*(possible_denominators(k,p,largest) for k,p in pairs)))


def duration_bound(row):
    n = row["n"]
    q = [bounds(v)[0] for v in row["followup_q1_median_q3"]]
    # A deliberately weak bound for ordinary empirical/sample quartiles:
    # at least floor(n/4), 2*floor(n/4), 3*floor(n/4) at/above Q3,Q2,Q1.
    floor = F(n//4) * sum(q)
    reported_upper = bounds(row["followup_person_years"])[1]
    return {"n":n,"n_in_each_of_three_weighted_blocks":n//4,
            "quartile_rounding_lower":[f(z) for z in q],
            "minimum_person_years":f(floor),"printed_total_rounding_upper":f(reported_upper),
            "minimum_minus_upper":f(floor-reported_upper),
            "within_same_n_and_duration_clock":floor <= reported_upper}


def unadjusted_group_tests(group_n, operating):
    n, a = sum(group_n), sum(operating)
    expected = [F(a*x,n) for x in group_n]
    chi = sum((k-e)**2*(1/e+1/(x-e)) for k,e,x in zip(operating,expected,group_n))
    half = float(chi)/2
    chi_p_df3 = erfc(sqrt(half)) + 2*sqrt(half/pi)*exp(-half)
    observed = prod(comb(m,k) for m,k in zip(group_n,operating))
    exact_num = 0
    for b0 in range(group_n[0]+1):
        for b1 in range(group_n[1]+1):
            for b3 in range(group_n[3]+1):
                b2 = a-b0-b1-b3
                if 0 <= b2 <= group_n[2]:
                    weight = prod(comb(m,k) for m,k in zip(group_n, [b0,b1,b2,b3]))
                    if weight <= observed:
                        exact_num += weight
    return {"surgery_count":a,"surgery_per_gene":operating,"pearson_chisquare":f(chi),
            "pearson_df":3,"pearson_p":f(chi_p_df3),
            "fisher_freeman_halton_probability_order_p":f(F(exact_num,comb(n,a)))}


e = D["eikenboom_2021"]
w = D["wang_2025_named_reprint"]
r = D["renkonen_sinisalo_2007"]
claims = w["monitoring_counts"]
number_matches = [key for key,val in claims.items() if e["abstract_numeric_fingerprint"][key] == val]
assert len(number_matches) == 4 and w["printed_country"] != e["title_country"]
assert r["country"] == w["printed_country"] and r["carriers"] != claims["surveillance_carriers"]

group_rows = e["table_1_rows"]
assert sum(x["n"] for x in group_rows[1:]) == group_rows[0]["n"] == e["has_gynecologic_surveillance_data"]
assert sum(F(x["followup_person_years"]) for x in group_rows[1:]) == F(group_rows[0]["followup_person_years"])
dur = {x["label"]:duration_bound(x) for x in group_rows}
assert dur["all"]["minimum_person_years"] == 715.45 and dur["MSH6"]["minimum_person_years"] == 283.0

n = e["has_gynecologic_surveillance_data"]
n_el = e["eligible_by_pub"]
total_visits_unique = common_denominators([(x["count"],x["print_percent"]) for x in e["visits_table1"]],3000)
assert total_visits_unique == [e["independent_public_total_visits"]]
visits = total_visits_unique[0]
counts_per_test = [x["count"] for x in e["visits_table1"]]
min_all = max(0,sum(counts_per_test)-2*visits)
max_all = min(counts_per_test)

s = e["table_4_all_gynecologic_surgeries_excluding_identified_malignancy"]
group_n = [x["n"] for x in group_rows[1:]]
operating = [x[0] for x in s["group_rows"]]
reported_surgery = s["published_total_count"][0]
assert sum(operating) == sum(s["before_since_2016"]) == sum(s["counts_by_type"]) == reported_surgery
assert (e["one_visit_only"]+e["records_from_later_visits"]) == n
reason_rows = s["reasons"]
reason_n = [sum(x["printed_group_counts"][i] for x in reason_rows) for i in range(4)]
assert all(sum(x["printed_group_counts"]) == x["printed_total"][0] for x in reason_rows)
assert sum(reason_n) == 74 and reason_n == [14,8,44,8]
all_reason_candidates = common_denominators([tuple(x["printed_total"]) for x in reason_rows],n_el)
msh2_reason_candidates = common_denominators([(x["printed_group_counts"][1],x["msh2_printed_percent"]) for x in reason_rows],group_n[1])
assert all_reason_candidates == [74] and msh2_reason_candidates == [8]
overall_candidates = sorted(possible_denominators(reported_surgery,s["published_total_count"][1],1000))
assert not overall_candidates
assert possible_numerators(n,s["published_total_count"][1]) == []
msh2_k = possible_numerators(group_n[1],s["group_rows"][1][1])
assert msh2_k == [8]
p_group = [unadjusted_group_tests(group_n,operating),unadjusted_group_tests(group_n,reason_n)]
low, high = bounds(s["group_p_print"])
assert all(not (low <= F(str(t["pearson_p"])) < high) and
           not (low <= F(str(t["fisher_freeman_halton_probability_order_p"])) < high) for t in p_group)

sch = D["schmeler_2006_table2"]
control = sch["arm_matched_no_prophylactic_hysterectomy"]
intervention = sch["arm_prophylactic_hysterectomy"]
assert w["reported_no_surgery_endometrial_cancer_percent"] == round(100*F(control["later_endometrial_cancers"],control["n"]))
assert w["reported_approx_followup_years"] == round(F(intervention["mean_followup_years"]))

sy = D["syngal_2000_table2"]
sy_numbers = []
P = sy["mutation_positive"]
N = sy["families"] - P
for row in sy["rows"]:
    tp = row["mutation_positive_fulfilling"]
    fp = row["fulfilled"] - tp
    sy_numbers.append({"criteria":row["criteria"],"true_positive":tp,"false_positive":fp,
          "reference_positive_families":P,"reference_other_families":N,
          "specificity_from_70_if_complete_fraction":f(F(N-fp,N)),
          "specificity_print_percent":row["specificity_print_percent"]})
assert [sy_numbers[i]["specificity_print_percent"] for i in (0,2)] == w["family_criteria_specificities_print_percent"]
assert sy_numbers[1]["specificity_print_percent"] == 25

out = {
   "country_and_source_match":{
     "named_reprint_country":w["printed_country"],"dutch_publication_country":e["title_country"],
     "numerical_fields_matching_dutch_abstract":number_matches,
     "separate_finnish_public_cohort":{"participants":r["carriers"],"case_count":r["endometrial_cancers_total"],
       "detected_via_surveillance":r["endometrial_cancers_detected_via_surveillance"],"intrauterine_biopsy":r["via_intrauterine_biopsy"]},
     "routes_in_dutch_public_results":e["results_aggregate_cancer_paths"]},
   "surveillance_participant_and_visit_denominators":{
     "participants_with_gyn_data":n,"eligible_people":n_el,"gyn_data_availability_fraction":f(F(n,n_el)),
     "one_visit_only":e["one_visit_only"],"later_surveillance_records":e["records_from_later_visits"],
     "implicit_common_total_visits":total_visits_unique,"lower_and_upper_for_visits_with_all_three_tests":[min_all,max_all],
     "at_least_missing_one_of_three":visits-max_all},
   "eikenboom_total_followup_conditional_quartile_check":dur,
   "table_4":{
     "surgery_percent_from_73_of_164":f(100*F(reported_surgery,n)),
     "candidate_integer_denominators_for_73_and_45_5":overall_candidates,
     "candidate_integer_numerators_for_164_and_45_5":possible_numerators(n,s["published_total_count"][1]),
     "surgical_type_period_and_genotype_margins":[sum(s["counts_by_type"]),sum(s["before_since_2016"]),sum(operating)],
     "all_reason_denominator":[sum(reason_n),all_reason_candidates],
     "msh2_reason_denominator":[reason_n[1],msh2_reason_candidates],
     "msh2_seven_of_25_percent":f(100*F(operating[1],group_n[1])),
     "msh2_count_implied_by_printed_32_percent_given_25":msh2_k,
     "reason_within_genotype_pms2_2_over_8_percent":f(100*F(reason_rows[1]["printed_group_counts"][3],reason_n[3])),
     "same_2_over_all_reasons_percent":f(100*F(reason_rows[1]["printed_group_counts"][3],sum(reason_n))),
     "published_p":s["group_p_print"],"unadjusted_group_comparisons":p_group},
   "schmeler_2006":{
     "control_case_fraction_percent":f(100*F(control["later_endometrial_cancers"],control["n"])),
     "control_incidence_per_woman_year":f(F(control["later_endometrial_cancers"],control["women_years"])),
     "intervention_control_mean_followup_years":[float(intervention["mean_followup_years"]),float(control["mean_followup_years"])]},
   "syngal_2000_family_reference":sy_numbers
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
