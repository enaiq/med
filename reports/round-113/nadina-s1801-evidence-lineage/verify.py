#!/usr/bin/env python3
"""Recompute published aggregate counts and fixed-time EFS contrasts."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

D = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))


def pct(k, n):
    return 100.0 * k / n


def rounded_book(k, n, digits):
    ans = Decimal(100) * Decimal(k) / Decimal(n)
    return ans.quantize(Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP)


def inverse_percent(obs, n, digits):
    target = Decimal(str(obs))
    return [k for k in range(n + 1) if rounded_book(k, n, digits) == target]


s = D["s1801"]
c = D["camargo"]
a = D["amaria"]
n = D["nadina"]

assert sum(s["randomized"]) == 313 and sum(s["events"]) == 105
assert sum(D["relativity_020"]["treatment_sublayers"]) == D["relativity_020"]["n_aggregate"] == 518
assert c["MPR"] + c["non_MPR"] == c["reported_surgery"] == 35
arithmetic_surgery = c["recruited"] - c["reported_unable_to_have_surgery"]
assert arithmetic_surgery == 34
assert c["reported_unable_to_have_surgery"] + c["relapsed_after_adjuvant"] == c["total_EFS_events"]
assert rounded_book(c["MPR"], c["reported_surgery"], 0) == c["reported_MPR_percent"]
assert rounded_book(c["grade_3_or_4_irAE"], c["recruited"], 0) == 30

x = a["pathologic_categories_of_30"]
amaria_major = x["pCR"] + x["near_pCR"]
amaria_any = amaria_major + x["pPR"]
assert sum(x.values()) == a["started_neoadjuvant"]
assert amaria_any + x["pNR"] == a["underwent_surgery"]
assert a["RFS_percent_1_2_year"]["any_path_response"] == [100, 92]
assert a["RFS_percent_1_2_year"]["all_surgery"] == [97, 82]

nn = n["randomized"][0]
assert sum(n["randomized"]) == 423 and sum(n["efficacy_events"]) == 100
assert sum(n["central_counts"]) == sum(n["local_counts"]) == nn
assert sum(n["central_counts"][:3]) == n["neo_arm_surgery"] == 198
assert sum(n["local_unreported_and_unavailable_split"]) == n["local_counts"][-1]
asco_counts = [inverse_percent(v, nn, 1) for v in n["asco_percent"]]
assert all(len(v) == 1 for v in asco_counts)
asco_unique = [v[0] for v in asco_counts]
assert sum(asco_unique) == nn
assert asco_unique == [123, 17, 56, 5, 11]
assert rounded_book(n["central_counts"][0], nn, 1) == Decimal("59.0")
assert rounded_book(n["local_counts"][0], nn, 1) == Decimal("56.6")
assert rounded_book(n["central_pCR"], nn, 1) == Decimal("47.2")

ne, ad = (Decimal(str(v)) for v in n["efsurvival_12m_percent"])
ne_event, ad_event = 100 - ne, 100 - ad
rfs = a["RFS_percent_1_2_year"]
ans = {
    "s1801": {
        "randomized_total": sum(s["randomized"]),
        "EFS_event_total": sum(s["events"]),
        "two_year_EFS_difference_percentage_points": s["two_year_EFS_percent"][0] - s["two_year_EFS_percent"][1],
    },
    "camargo": {
        "reported_surgery": c["reported_surgery"],
        "recruited_minus_reported_unable_to_have_surgery": arithmetic_surgery,
        "reported_surgery_minus_arithmetic": c["reported_surgery"] - arithmetic_surgery,
        "grade_3_4_irAE_given_37_percent": pct(c["grade_3_or_4_irAE"], c["recruited"]),
        "MPR_among_the_printed_35_percent": pct(c["MPR"], c["reported_surgery"]),
        "MPR_if_using_all_37_percent": pct(c["MPR"], c["recruited"]),
    },
    "amaria": {
        "screened_started_surgery_adjuvant_completed": [a["screened"], a["started_neoadjuvant"], a["underwent_surgery"], a["started_adjuvant"], a["completed_treatment"]],
        "pCR_percent_30": pct(x["pCR"], a["started_neoadjuvant"]),
        "MPR_percent_30": pct(amaria_major, a["started_neoadjuvant"]),
        "any_response_percent_30": pct(amaria_any, a["started_neoadjuvant"]),
        "any_vs_no_response_RFS_gap_percentage_points": [v-w for v, w in zip(rfs["any_path_response"], rfs["no_path_response"])],
        "any_response_vs_all_surgery_RFS_gap_percentage_points": [v-w for v, w in zip(rfs["any_path_response"], rfs["all_surgery"])],
        "grade_3_or_4_irAE_percent_by_phase": a["grade_3_or_4_irAE_percent"],
    },
    "nadina": {
        "efficacy_event_count_total": sum(n["efficacy_events"]),
        "received_two_prespecified_cycles_among_randomized_neo_percent": pct(n["neo_arm_received_two_prespecified_cycles"], nn),
        "started_any_adjuvant_therapy_among_randomized_adj_percent": pct(n["adj_arm_started_systemic_adjuvant"], n["randomized"][1]),
        "started_any_adjuvant_therapy_among_surgical_adj_percent": pct(n["adj_arm_started_systemic_adjuvant"], n["adj_arm_surgery"]),
        "started_any_adjuvant_among_intended_neoadjuvant_arm_percent": pct(n["neo_arm_started_systemic_adjuvant"], n["neo_arm_intended_systemic_adjuvant"]),
        "asco_counts_implied_by_212_and_nearest_tenth": asco_unique,
        "NEJM_central_counts_printed": n["central_counts"],
        "NEJM_local_MPR_percent": pct(n["local_counts"][0], nn),
        "NEJM_central_MPR_percent": pct(n["central_counts"][0], nn),
        "12_month_EFS_difference_percentage_points": float(ne - ad),
        "12_month_composite_event_KM_percent": [float(ne_event), float(ad_event)],
        "approximate_relative_reduction_of_12_month_composite_event_probability_percent": float(100 * (1 - ne_event / ad_event)),
        "100_times_one_minus_composite_hazard_ratio_percent": 100 * (1 - n["hazard_ratio"]),
    },
}
print(json.dumps(ans, indent=2, ensure_ascii=False))
