#!/usr/bin/env python3
"""MIS aggregate, interval and threshold reproduction from the cited text."""
import json
from fractions import Fraction
from pathlib import Path

I = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
c = I["carnero2019"]
l = I["li2021"]
r = I["review2026"]
p = I["perez2005"]


def compatible(n, printed, places, rule):
    # In percentage points; allow both edge ties for nearest rounding.
    q = Fraction(printed)
    step = Fraction(1,10**places)
    if rule == "nearest":
        low, high, incl = q-step/2,q+step/2,True
    elif rule == "truncate":
        low, high, incl = q,q+step,False
    elif rule == "broad_intermediate":
        # Conservative outer envelope for one extra printed decimal before final rounding.
        low, high, incl = q-step*Fraction(11,20),q+step*Fraction(11,20),True
    else:
        raise ValueError(rule)
    return [k for k in range(n+1)
            if low <= Fraction(100*k,n)
            and (Fraction(100*k,n) <= high if incl else Fraction(100*k,n) < high)]


def feasible_margins(limit, rate, places, rule):
    return {d:x for d in range(1,limit+1) if (x:=compatible(d,rate,places,rule))}


def totals(cap, d1, d0):
    all_totals = sorted({a+b for a in d1 for b in d0})
    return {
        "diseased_compatible_denominators_within_nominal_n":list(d1),
        "nondiseased_compatible_denominators_within_nominal_n":list(d0),
        "smallest_required_total":min(all_totals),
        "possible_sums_at_most_nominal_n":[n for n in all_totals if n<=cap],
        "full_nominal_n_can_match":cap in all_totals
    }


def pct(k,n):
    return float(Fraction(100*k,n))


car_ci, car_controls = c["ci_count"], c["total"]-c["ci_count"]
printed = (l["cited_se_pct"],l["cited_sp_pct"])
round_full = [compatible(n,t,0,"nearest") for n,t in zip((car_ci,car_controls),printed)]
truncate_full = [compatible(n,t,0,"truncate") for n,t in zip((car_ci,car_controls),printed)]
nearest_with_missing = [
    max(feasible_margins(n,t,0,"nearest")) for n,t in zip((car_ci,car_controls),printed)
]
secondary_as_pct = [str(Fraction(r[k])*100) for k in ("sensitivity","specificity")]
review_round = [compatible(n,t,0,"nearest") for n,t in zip(r["reported_n"],secondary_as_pct)]
assert r["reported_n"] == [car_ci,car_controls]
assert truncate_full == review_round == [[71],[45]]

perez = {}
for row in p["published_rates"]:
    cap=p["sample_n"]
    a,b=row["sensitivity_pct"],row["specificity_pct"]
    pm = {(f,g):totals(cap,feasible_margins(cap,a,1,f),feasible_margins(cap,b,1,g))
          for f,g in (("nearest","nearest"),("truncate","truncate"),
                      ("truncate","nearest"),("nearest","truncate"),
                      ("broad_intermediate","broad_intermediate"))}
    perez[row["endpoint"]] = {
        "threshold_le":row["threshold_le"],"printed_rates_pct":[a,b],
        "uniform_nearest":pm["nearest","nearest"],"uniform_truncate":pm["truncate","truncate"],
        "positives_truncate_negatives_nearest":pm["truncate","nearest"],
        "positives_nearest_negatives_truncate":pm["nearest","truncate"],
        "two_step_outer_rounding":pm["broad_intermediate","broad_intermediate"]
    }

score_max=l["score_max"]
y = I["york2007"]
before, after = y["exercise_two_thresholds"]
initial = set(range(before+1))
final = set(range(after+1))
assert 0<=after<before<=score_max and final<initial

bc=I["controls"]["buschke1999"]
lt=I["controls"]["lipton2003"]
ld=feasible_margins(lt["ahrq_total"],lt["ahrq_dementia_prevalence_pct"],1,"nearest")
lip_candidates=ld[lt["ahrq_total"]]
assert len(lip_candidates)==1
lint=lip_candidates[0]

R={
 "chinese_review":{
   "printed_target":l["endpoint_in_p928_and_p929"],"source_abstract_target":c["published_reference_class"],
   "distinct_named_targets":l["endpoint_in_p928_and_p929"]=="痴呆" and c["published_reference_class"]=="cognitive impairment (CI)",
   "general_positivity_scores_lt_5":list(range(l["rule_in_general_description_lt"])),
   "reference_2026_rule_lte_5":list(range(r["threshold_le"]+1)),
   "score_in_later_lte_rule_only":[r["threshold_le"]],
   "carnero_abstract_case_control_n":[car_ci,car_controls],
   "li_print_full_n_ordinary_nearest_count_candidates":round_full,
   "li_print_full_n_uniform_trunc_count_candidates":truncate_full,
   "ordinary_nearest_max_n_allowing_missing_per_group":nearest_with_missing,
   "min_missing_total_in_that_model":c["total"]-sum(nearest_with_missing),
   "later_systematic_review_rate_nearest_count_candidates":review_round,
   "observed_rate_pct_for_common_conditional_count_candidates":[pct(71,car_ci),pct(45,car_controls)]
 },
 "spanish_independent_perez_2005":{
   "nominal_total":p["sample_n"],"by_outcome":perez
 },
 "york_score_set_check":{
   "before_cut_positive_scores":sorted(initial),"after_cut_positive_scores":sorted(final),
   "scores_lost":sorted(initial-final),"same_reference_sample_sensitivity_direction":"nonincreasing",
   "same_reference_sample_specificity_direction":"nondecreasing"
 },
 "version_controls":{
   "buschke1999_in_person":{
     "denominators":[bc["dementia_count"],bc["total"]-bc["dementia_count"]],
     "ordinary_nearest_count_candidates":[
       compatible(bc["dementia_count"],bc["ahrq_sensitivity_pct"],0,"nearest"),
       compatible(bc["total"]-bc["dementia_count"],bc["ahrq_specificity_pct"],0,"nearest")]
   },
   "lipton2003_telephone":{
     "denominators":[lint,lt["ahrq_total"]-lint],
     "ordinary_nearest_count_candidates":[
       compatible(lint,lt["reported_mis_t_matched_sensitivity_pct"],0,"nearest"),
       compatible(lt["ahrq_total"]-lint,lt["reported_mis_t_specificity_pct"],0,"nearest")]
   }
 }
}
print(json.dumps(R,ensure_ascii=False,indent=2))
