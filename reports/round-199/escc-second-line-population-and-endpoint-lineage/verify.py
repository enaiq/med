"""Reproduce the R199 public aggregate checks. Requires Python 3 only."""
import json
import sys
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

D = Decimal

def percent(event, denominator):
    return D(100) * D(event) / D(denominator)

def printed(event, denominator, digits):
    return str(percent(event, denominator).quantize(D(1).scaleb(-digits), rounding=ROUND_HALF_UP))

def counts_at(value, denominator, digits):
    return [k for k in range(denominator + 1) if printed(k, denominator, digits) == value]

def pairs_at(events, denominators, digits):
    return [printed(e, n, digits) for e, n in zip(events, denominators)]

vectors = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
a = vectors["attraction_3_original"]
k = vectors["keynote_180_original"]
k3 = vectors["keynote_181_original"]
e = vectors["escort_original"]
s = vectors["sun_yat_sen_safety"]
shah_orr_whole = printed(k["orr_events_all"], k["all"], 1)
shah_orr_scc = printed(k["orr_events_escc"], k["escc"], 1)
shah_severe = printed(k["grade_3_to_5_treatment_related_events_all"], k["all"], 1)
row_pair = [k["pfs_m_all"], k["os_m_all"], shah_orr_scc, shah_severe, k["all"]]
same_keys = [name for name, lhs, rhs in zip(vectors["columns"], vectors["wang_keynote_180_row"], vectors["wang_keynote_181_row"]) if lhs == rhs]
assert row_pair == vectors["wang_keynote_180_row"] == vectors["wang_keynote_181_row"]
assert len(same_keys) == 5 and shah_orr_whole == "9.9"
assert sum(k3["randomized_arms"]) == 628
assert s["KEYNOTE_181"] == s["ATTRACTION_3"] == k3["grade_3_to_5_treatment_related_percent"]

usual_grade = pairs_at(a["grade_3_to_4_treatment_related_events"], a["safety_arms"], 1)
serious = pairs_at(a["serious_treatment_related_events"], a["safety_arms"], 0)
den = a["safety_arms"][1]
integer_candidates = counts_at(s["ATTRACTION_3"][1], den, 1)
assert usual_grade == ["18.2", "63.0"]
assert integer_candidates == [85]
assert a["grade_3_to_4_treatment_related_events"][1] - integer_candidates[0] == 46
assert serious == vectors["wang_attraction_grade_ge_3_percent"]
assert pairs_at(a["response_events"], a["response_arms"], 0) == vectors["wang_attraction_orr_percent"]
assert sum(a["response_arms"]) == 329 and sum(a["randomized_arms"]) == 419
esc_orr = pairs_at(e["response_events"], e["treated_arms"], 1)
assert esc_orr == ["20.2", "6.4"]
assert vectors["wang_escort_orr_months"] == vectors["earlier_escort_median_dor_m"]
assert sum(e["treated_arms"]) == 448 < e["randomized_n"]

result = {
    "Wang_KEYNOTE_180_and_181_exact_fields": same_keys,
    "KEYNOTE_180_orr_whole_percent": shah_orr_whole,
    "KEYNOTE_180_orr_escc_percent": shah_orr_scc,
    "KEYNOTE_180_grade_3_to_5_related_percent": shah_severe,
    "KEYNOTE_181_randomized_total": sum(k3["randomized_arms"]),
    "KEYNOTE_181_SCC_total": k3["escc"],
    "Sun_Yat_sen_identical_safety_pairs_percent": s,
    "ATTRACTION_3_grade_3_to_4_related_percent": usual_grade,
    "ATTRACTION_3_control_counts_at_40_9_given_208": integer_candidates,
    "ATTRACTION_3_control_excess_events": a["grade_3_to_4_treatment_related_events"][1] - integer_candidates[0],
    "ATTRACTION_3_serious_related_percent_rounded_integer": serious,
    "ATTRACTION_3_response_percent_rounded_integer": pairs_at(a["response_events"], a["response_arms"], 0),
    "ATTRACTION_3_response_total": sum(a["response_arms"]),
    "ESCORT_randomized_total": e["randomized_n"],
    "ESCORT_treated_total": sum(e["treated_arms"]),
    "ESCORT_ORR_percent": esc_orr,
    "ESCORT_month_values_previously_labeled_median_DOR": vectors["earlier_escort_median_dor_m"]
}
sys.stdout.write(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True) + "\n")
