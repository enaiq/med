#!/usr/bin/env python3
"""Recompute published aggregate arithmetic. Python standard library only."""
from fractions import Fraction as F
from math import exp
from pathlib import Path
import json

here = Path(__file__).resolve().parent
i = json.loads((here / "aggregate-inputs.json").read_text(encoding="utf-8"))


def rounded(x, n=6):
    return round(float(x), n)


def display_interval(s):
    # Enlarge to the closed rounding interval. Ties at either end are admitted.
    x = F(s)
    d = (len(s.split(".")[1]) if "." in s else 0)
    h = F(1, 2 * 10**d)
    return x - h, x + h


def contained(value, s):
    lo, hi = display_interval(s)
    return lo <= value <= hi


def overlaps(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def ratio_interval(new, old):
    a, b = display_interval(new)
    c, d = display_interval(old)
    assert c > 0
    return a / d, b / c


h = i["hu_2017"]
base, mult, cost = h["fixed_floor"], h["province_multiplier"], h["cost_rmb_per_case"]
tot = h["historical_hospital_totals"]
presumptive = [x - base for x in tot]
assert [sum(tot), sum(presumptive)] == h["historical_printed_totals"]
assert presumptive == h["historical_printed_presumptive_cases"]
pub = h["published_forecasts"]
p2016 = pub["2016"]
p2025, p2030 = pub["2025"], pub["2030"]
forecasts = []
for yr, d in pub.items():
    comps = d.get("components_logistic_trendline_forecast")
    if comps is None:
        continue
    raw_mean = F(sum(comps), len(comps))
    changsha = round(raw_mean)
    annual_hunan = changsha * mult
    # 1 亿元 = 100,000,000 yuan; the journal cost row is in 10^9 yuan.
    forecasts.append({
        "year": int(yr), "components_logistic_trendline_forecast": comps,
        "equal_mean_exact": str(raw_mean), "equal_mean_rounded_cases": changsha,
        "printed_changsha_annual_cases": d["annual_changsha"],
        "printed_minus_equal_mean_rounded": d["annual_changsha"] - changsha,
        "provincial_annual_cases_from_equal_mean": annual_hunan,
        "printed_provincial_annual_cases": d["annual_hunan"],
        "provincial_annual_cost_100m_rmb_from_equal_mean": rounded(F(annual_hunan * cost, 10**8)),
        "provincial_annual_cost_100m_rmb_from_printed_annual_cases": rounded(F(d["annual_hunan"] * cost, 10**8)),
        "printed_provincial_annual_cost_billion_rmb": d["annual_hunan_billion_rmb"],
        "cost_print_rounding_compatible_from_printed_cases": contained(
            F(d["annual_hunan"] * cost, 10**9), d["annual_hunan_billion_rmb"]),
        "provincial_cumulative_cases_minus_three_times_city": d["cumulative_hunan"] - mult * d["cumulative_changsha"]
    })
assert [r["year"] for r in forecasts if r["printed_minus_equal_mean_rounded"]] == [2030]
early_cum = []
for yr in range(2017, 2021):
    now, then = pub[str(yr)], pub[str(yr - 1)]
    inc = now["cumulative_changsha"] - then["cumulative_changsha"]
    early_cum.append({"year": yr, "increment": inc, "coincides_with_annual": inc == now["annual_changsha"]})
assert all(x["coincides_with_annual"] for x in early_cum)
last = forecasts[-1]
adjustment_city = last["printed_minus_equal_mean_rounded"]
cum_step = p2030["cumulative_changsha"] - p2025["cumulative_changsha"]
minimum_cum_with_printed_2030 = p2025["cumulative_changsha"] + 4*p2025["annual_changsha"] + p2030["annual_changsha"]
y2030_model = h["logistic_printed"]
logistic_at_2030 = y2030_model["K"] / (
    1 + float(y2030_model["C"]) * exp(-float(y2030_model["k"]) * (2030 - y2030_model["base_year"])))
assert minimum_cum_with_printed_2030 > p2030["cumulative_changsha"]
assert p2030["annual_changsha"] > h["fig5b_y_axis_top"] > last["equal_mean_rounded_cases"]
counterfactual_hunan_total = p2030["cumulative_hunan"] - mult * adjustment_city

# Compare both common interpretations of "increase". Displayed ages and
# outcomes are evaluated at the printed population-group level.
l = i["liu_2025"]
round_bits = {}
ranks = {}
for kind, d in l["table1"].items():
    ratios, absolutes = {}, {}
    round_bits[kind] = []
    for region, old, new, trc0 in zip(l["region_order"], d["1990"], d["2021"], d["TRC"]):
        lo, hi = ratio_interval(new, old)
        compat = overlaps((lo - 1, hi - 1), display_interval(trc0))
        round_bits[kind].append({"region": region, "compatible": compat})
        ratios[region] = F(new) / F(old) - 1
        absolutes[region] = F(new) - F(old)
    ranks[kind] = {
        "relative_ratio_minus_1": {k: rounded(v) for k, v in sorted(ratios.items(), key=lambda x:-x[1])},
        "absolute_difference_per_100k": {k: rounded(v) for k, v in sorted(absolutes.items(), key=lambda x:-x[1])}
    }
trc_comp = sum(x["compatible"] for v in round_bits.values() for x in v)
assert trc_comp == 24
same_rank = {}
for k in ("incidence", "mortality"):
    prose = l["prose_" + k + "_order_top4"]
    same_rank[k] = {}
    for typ, points in ranks[k].items():
        ordered = list(points)
        same_rank[k][typ] = {"table_rank_order": ordered, "matches_prose_top_four": ordered[:4] == prose}
assert not any(r["matches_prose_top_four"] for r in same_rank["incidence"].values())
assert same_rank["mortality"]["absolute_difference_per_100k"]["matches_prose_top_four"]

regs = l["region_order"]
incs = dict(zip(regs, map(F, l["table1"]["incidence"]["2021"])))
prev = dict(zip(regs, map(F, l["table1"]["prevalence"]["2021"])))
g = i["gao_2026"]
a, b = g["early_stage_rates"]
geo = i["liu_2015"]
regional = i["hu_2020"]
fold_range = ratio_interval(b, a)
g_rounded = display_interval(g["reported_fold"])
assert not overlaps(fold_range, g_rounded)
results = {
    "hu_2017": {
        "historical_hospital_cases": sum(tot),
        "historical_fixed_floor_years": len(tot),
        "historical_presumptive_total": sum(presumptive),
        "historical_total_in_hunan_from_multiplier": sum(presumptive) * mult,
        "historical_cumulative_hunan_cost_100m_rmb": rounded(F(sum(presumptive) * mult * cost, 10**8)),
        "2016_presumptive_percent_of_hospital_cases": rounded(F(100 * presumptive[-1], tot[-1])),
        "frontiers_2026_2016_percent_rounding_compatible": contained(
            F(100 * presumptive[-1], tot[-1]), h["frontiers_2026_reported_2016_share_pct"]),
        "forecast_annual_rows": forecasts,
        "earlier_year_to_year_cumulative_annual_controls": early_cum,
        "2030_only_annual_cost_excess_100m_rmb": rounded(F(mult * adjustment_city * cost, 10**8)),
        "2030_logistic_by_printed_equation": rounded(logistic_at_2030),
        "2030_fig5b_y_top": h["fig5b_y_axis_top"],
        "2026_to_2030_published_cumulative_increment_city": cum_step,
        "2026_to_2029_implied_mean_if_2030_printed_annual_city": rounded(F(cum_step - p2030["annual_changsha"], 4)),
        "2026_to_2029_implied_mean_if_2030_equal_mean_city_with_cumulative_fixed": rounded(F(cum_step - last["equal_mean_rounded_cases"], 4)),
        "2030_city_cumulative_lower_bound_if_annual_nondecreasing_and_2030_printed": minimum_cum_with_printed_2030,
        "printed_city_cumulative_shortfall_vs_nondecreasing_minimum": minimum_cum_with_printed_2030 - p2030["cumulative_changsha"],
        "2030_hunan_cumulative_counterfactual_if_original_cumulative_includes_printed_2030_annual_and_other_years_unchanged": counterfactual_hunan_total,
        "same_counterfactual_hunan_cumulative_cost_100m_rmb": rounded(F(counterfactual_hunan_total * cost, 10**8))
    },
    "liu_2025": {
        "table1_relative_change_cells_compatible_with_source_rounding": [trc_comp, 24],
        "relative_change_rounding_by_row": round_bits,
        "ranks_and_prose_match": same_rank,
        "recomputed_changes": ranks,
        "printed_source_positive_controls": {
            "2021_taiwan_incidence_over_china_excluding_taiwan": rounded(incs["Taiwan"] / incs["China excluding Taiwan"]),
            "2021_republic_of_korea_incidence_over_dpr_korea": rounded(incs["Republic of Korea"] / incs["DPR Korea"]),
            "2021_taiwan_prevalence_over_mongolia": rounded(prev["Taiwan"] / prev["Mongolia"])
        },
        "female_indicator_leaders_in_results": l["results_female_leaders"],
        "female_overall_burden_leader_in_discussion": l["discussion_female_burden_leader"]
    },
    "different_hunan_estimands": {
        "liu_2015_osf_comparator_arm_sizes": [geo["osf_with_oscc_cases"], geo["osf_without_oscc_controls"]],
        "liu_2015_highest_frequency_or_ci": geo["highest_frequency_or"],
        "liu_2015_highest_duration_or_ci": geo["highest_duration_or"],
        "hu_2020_case_control_sizes": [regional["cases"], regional["controls"]],
        "hu_2020_adjusted_or_ci": regional["adjusted_betel_quid_or"]
    },
    "gao_2026": {
        "early_stage_rate_ratio_from_printed_rates": rounded(F(b) / F(a), 8),
        "rate_ratio_rounding_interval_closed": [rounded(z, 8) for z in fold_range],
        "reported_fold_rounding_interval_closed": [rounded(z, 8) for z in g_rounded],
        "intervals_overlap": overlaps(fold_range, g_rounded),
        "fitted_apc_pct_distinct_from_endpoint_ratio": g["fitted_apc_pct"],
        "apc_compounded_over_nine_years_descriptive": rounded((1 + F(g["fitted_apc_pct"]) / 100)**9, 8)
    }
}
print(json.dumps(results, indent=2, ensure_ascii=False, sort_keys=True))
