#!/usr/bin/env python3
"""Offline check of the published aggregate Qmci-CN tables, standard library only."""
from fractions import Fraction as F
from pathlib import Path
from math import erfc, sqrt, ceil
from statistics import NormalDist
import json

D = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
S = D["stroke_2021"]
C = D["frailty_2020"]


def half_up(non_negative):
    q = non_negative + F(1, 2)
    return q.numerator // q.denominator


def rate_hits(n, shown, intermediate=False):
    def reported(k):
        p = F(100 * k, n)
        if intermediate:
            p = F(half_up(10 * p), 10)
        return half_up(p)
    return [k for k in range(n + 1) if reported(k) == shown]


def counts_at_or_below(n, limits, threshold):
    lo, hi = limits
    if threshold < lo:
        return [0, 0]
    if threshold >= hi:
        return [n, n]
    return [1, n - 1]


def candidate(thresh, rates, better, worse):
    nb = sum(S["cohort"][x] for x in better)
    nw = sum(S["cohort"][x] for x in worse)
    s, p = rates
    disease = [rate_hits(nw, s), rate_hits(nb, p)]
    disease_twostage = [rate_hits(nw, s, True), rate_hits(nb, p, True)]
    above = [rate_hits(nb, s), rate_hits(nw, p)]
    above_twostage = [rate_hits(nb, s, True), rate_hits(nw, p, True)]
    union = [sorted(set(a) | set(b)) for a, b in zip(above, above_twostage)]
    implied = None
    if list(map(len, union)) == [1, 1]:
        b_hit, w_hit = (a[0] for a in union)
        implied = [str(F(nw - w_hit, nw)), str(F(b_hit, nb))]
    return {
        "threshold": thresh,
        "print_sens_spec": rates,
        "n_better_worse": [nb, nw],
        "disease_se_sp_count_matches": disease,
        "disease_se_sp_count_matches_double_round": disease_twostage,
        "better_worse_scores_above_count_matches": above,
        "better_worse_scores_above_count_matches_double_round": above_twostage,
        "when_above_roles_assumed_disease_se_sp": implied,
    }


cutpoints = {}
for obj in S["table_4"]:
    cutpoints[obj["key"]] = {
        row[0]: candidate(row[2], row[3:], obj["better"], obj["worse"])
        for row in obj["rows"]
    }
all_rates = [v for group in cutpoints.values() for v in group.values()]
direct = sum(sum(bool(x) for x in v["better_worse_scores_above_count_matches"]) for v in all_rates)
with_double = sum(all(a or b for a, b in zip(v["better_worse_scores_above_count_matches"],
                                           v["better_worse_scores_above_count_matches_double_round"])) for v in all_rates)
disease_both = sum(all(a or b for a, b in zip(v["disease_se_sp_count_matches"],
                                            v["disease_se_sp_count_matches_double_round"])) for v in all_rates)
assert (direct, with_double, disease_both) == (28, 15, 0)
q_55 = cutpoints["PSCIND_NC"]["Qmci"]
q_55_both = cutpoints["PSCI_NC"]["Qmci"]
threshold_55_nested = {
    "cut": q_55["threshold"],
    "conditional_above_counts_NC_PSCIND_PSD": [
        q_55["better_worse_scores_above_count_matches"][0][0],
        q_55["better_worse_scores_above_count_matches"][1][0],
        q_55_both["better_worse_scores_above_count_matches_double_round"][1][0]
        - q_55["better_worse_scores_above_count_matches"][1][0],
    ],
}
assert q_55["threshold"] == q_55_both["threshold"]
s_ranges = S["table_2_qmci_range"]
bounds = {}
for instrument in ("Qmci", "MoCA", "MMSE"):
    c = F(cutpoints["PSD_NC"][instrument]["threshold"])
    nr = s_ranges["NC"] if instrument == "Qmci" else S["table_2_psd_nc_other_range"]["NC"][instrument]
    pr = s_ranges["PSD"] if instrument == "Qmci" else S["table_2_psd_nc_other_range"]["PSD"][instrument]
    nc, psd = S["cohort"]["NC"], S["cohort"]["PSD"]
    lo, hi = counts_at_or_below(nc, nr, c)
    pl, ph = counts_at_or_below(psd, pr, c)
    bounds[instrument] = {
        "PSD_at_or_below_count_bounds": [pl, ph],
        "NC_strictly_above_count_bounds": [nc - hi, nc - lo],
    }
assert bounds["Qmci"]["NC_strictly_above_count_bounds"] == [8, 8]
assert bounds["MMSE"]["PSD_at_or_below_count_bounds"] == [11, 11]

z_rows = {}
norm = NormalDist()
for entry in S["table_5"]["groups"]:
    rows = []
    for cmp, z_s, p_s in zip(S["table_5"]["comparisons"], entry["z"], entry["p"]):
        z, p = float(z_s), float(p_s)
        sf = lambda z: erfc(abs(z) / sqrt(2))
        p_lo, p_hi = sf(z + .0005), sf(z - .0005)
        rows.append({
            "comp": cmp, "z": z_s, "p": p_s, "two_sided_p": round(sf(z), 10),
            "p_interval_from_z_rounding": [round(p_lo, 10), round(p_hi, 10)],
            "printed_p_round_compatible": max(p_lo, p - .0005) <= min(p_hi, p + .0005),
            "abs_normal_z_implied_by_printed_p": round(norm.inv_cdf(1 - p / 2), 8),
        })
    z_rows[entry["key"]] = rows
z_same = [a["z"] == b["z"] for a,b in zip(z_rows["PSD_NC"], z_rows["PSD_PSCIND"])]
z_hits = sum(row["printed_p_round_compatible"] for rows in z_rows.values() for row in rows)
assert z_same == [True, True, True] and z_hits == 12
assert not any(row["printed_p_round_compatible"] for row in z_rows["PSD_NC"])

auc_pairs = {}
for entry in S["table_4"]:
    nb = sum(S["cohort"][x] for x in entry["better"])
    nw = sum(S["cohort"][x] for x in entry["worse"])
    auc_pairs[entry["key"]] = {}
    for test, a, *_ in entry["rows"]:
        m = 2 * nb * nw
        hit = [j for j in range(m+1) if abs(F(j, m) - F(a)) <= F(1, 2000)]
        assert len(hit) == 1
        auc_pairs[entry["key"]][test] = {
            "twice_wins_including_half_weight_ties": hit[0],
            "twice_pair_count": m,
            "auc_fraction": str(F(hit[0], m)),
        }
auc_check = {}
for test in ("Qmci", "MoCA", "MMSE"):
    auc_check[test] = {}
    for dest, a, b in [
        ("PSCI_NC", "PSCIND_NC", "PSD_NC"),
        ("PSD_NC_PSCIND", "PSD_NC", "PSD_PSCIND"),
    ]:
        field1,field2 = "twice_wins_including_half_weight_ties","twice_pair_count"
        h, j, k = (auc_pairs[key][test] for key in (dest, a, b))
        auc_check[test][dest] = (
            j[field1] + k[field1] == h[field1] and j[field2] + k[field2] == h[field2]
        )
assert all(all(checks.values()) for checks in auc_check.values())

n = C["n_frailty"]
cf = C["table_1_qmci"]["frailty"]
m = F(cf["mean"])
a, b = map(F, cf["range"])
m0, m1 = m-F(1,2), m+F(1,2)
lo, hi = a-F(1,2), b+F(1,2)
varguy = min(m1, max(m0, (lo+hi)/2))
variance_pop_bound = (hi-varguy)*(varguy-lo)
smallest_n_using_rounded_bounds = ceil((hi-(a+F(1,2)))/(hi-m0))
spread = {
    "sd_upper_at_printed_central_values_n_36": round(sqrt(float((b-m)*(m-a)*F(n,n-1))),10),
    "sd_upper_at_rounding_boxes_n_36": round(sqrt(float(variance_pop_bound * F(n,n-1))),10),
    "minimal_n_from_reported_rounded_mean_and_extrema": smallest_n_using_rounded_bounds,
    "sd_upper_at_rounding_boxes_for_any_n_at_least_minimum": round(
        sqrt(float(variance_pop_bound * F(smallest_n_using_rounded_bounds, smallest_n_using_rounded_bounds-1))),10
    ),
    "printed_sd_min_with_rounding": float(F(cf["sd"])-F(1,2)),
}
assert spread["sd_upper_at_rounding_boxes_for_any_n_at_least_minimum"] < spread["printed_sd_min_with_rounding"]
frailty_thresholds = [{
    "comparison": row["key"], "threshold": row["threshold"], "printed_sensitivity": row["sens"],
    "integer_candidates_for_printed_se_at_n_36": rate_hits(n, row["sens"]),
    "se_if_same_cf_scores_at_or_below_threshold_percent": 100 if row["threshold"] >= hi else None
} for row in C["table_3_cf"]]
assert all(row["se_if_same_cf_scores_at_or_below_threshold_percent"] == 100 for row in frailty_thresholds)
source_mci = C["table_3_mci_dementia_vs_scd"]
result_mci = C["results_mci_dementia_vs_scd"]
assert (source_mci["sens"], source_mci["spec"]) == (result_mci["spec"], result_mci["sens"])
assert [D["citation_chain"]["nursing_review"][s] for s in ("male","female")] == [C[s] for s in ("men","women")]


def union_range(subranges):
    return [min(x[0] for x in subranges), max(x[1] for x in subranges)]


frailty_ranges = C["table_1_qmci"]
c2 = C["table_2_qmci_ranges"]
out = {
    "stroke_2021": {
        "printed_vs_partition_range_qmci": [s_ranges["all"], union_range([s_ranges[k] for k in ("NC","PSCIND","PSD")])],
        "table4_candidate": cutpoints,
        "table4_probability_cells_match_above_roles_direct": direct,
        "table4_probability_rows_match_above_roles_with_optional_double_round": with_double,
        "table4_rows_jointly_match_printed_disease_roles_with_optional_double_round": disease_both,
        "table4_same_score_threshold_55_5_nested_example": threshold_55_nested,
        "table2_psd_nc_direct_count_bounds": bounds,
        "table5_by_endpoint": z_rows,
        "table5_z_pair_repeated_flags": z_same,
        "table5_rounded_p_matches_across_15_rows": z_hits,
        "table4_auc_pair_counts": auc_pairs,
        "table4_auc_tie_half_weight_positive_controls": auc_check,
        "psd_pscind_qmci_auc_results_vs_tables": [S["results_psd_pscind_qmci_auc"], S["table_4"][2]["rows"][0][1]],
    },
    "frailty_2020": {
        "table1_printed_vs_partition_range": [
            frailty_ranges["all"]["range"], union_range([frailty_ranges[k]["range"] for k in ("frailty","others")])
        ],
        "table2_printed_vs_partition_range": [c2["all"], union_range([c2[k] for k in ("SCD","MCI","dementia")])],
        "table1_cf_sample_sd_bounds": spread,
        "table3_cf_at_threshold": frailty_thresholds,
        "mci_dementia_vs_scd_table3_then_results": [
            [source_mci["sens"],source_mci["spec"]],[result_mci["sens"],result_mci["spec"]]
        ],
        "nursing_review_sex_counts_same_as_table1": True,
    },
}
print(json.dumps(out, ensure_ascii=False, indent=2, sort_keys=True))
