"""转载数据与取整区间。运行 python verify.py；仅需 Python 标准库。"""
import itertools
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

D = Decimal
HERE = Path(__file__).resolve().parent
I = json.loads((HERE / "inputs.json").read_text())
J = I["jia_2018"]
R = I["ren_2022"]
W = I["who_2021"]


def fmt(x, places=6):
    return str(D(x).quantize(D(10) ** -places, rounding=ROUND_HALF_UP))


def h(x):
    y = D(x)
    radius = (D(10) ** y.as_tuple().exponent) / 2
    return y - radius, y + radius


def s(a, b):
    return a[0] - b[1], a[1] - b[0]


def inter(a, b):
    lower, upper = max(a[0], b[0]), min(a[1], b[1])
    return (lower, upper) if lower <= upper else None


def product(a, b):
    return bounds(x*y for x, y in itertools.product(a, b))


def fraction(a, b):
    assert b[0] > 0
    return bounds(x/y for x, y in itertools.product(a, b))


def bounds(seq):
    seq = list(seq)
    return min(seq), max(seq)


def fband(box, places=6):
    return [fmt(v, places) for v in box]


national = D(J["national_patients_millions"])
per = D(J["per_person_usd"])
published_national = D(J["total_national_usd_billions"])
n = J["n_complete"]
weighted = {}
weights = {}
for label, group, count, mean in J["table_2_n_and_mean"]:
    weighted[group] = weighted.get(group, D(0)) + count * D(mean) / n
    weights[group] = weights.get(group, 0) + count
overall = sum(weighted.values())
overall_lo = overall - sum(weights.values())*D("0.005")/n
overall_hi = overall + sum(weights.values())*D("0.005")/n
national_compatible = tuple(v / 1000 for v in product(
    h(J["national_patients_millions"]), h(J["per_person_usd"])))
published_share = {}
for k, val, pct in zip(weighted, J["published_subtotals_usd_billions"], J["published_shares_pct"]):
    w = weighted[k]
    expected = w * national / 1000
    err = D(weights[k]) * D("0.005") / n
    expected_rng = tuple(v/1000 for v in product((w-err, w+err), h(J["national_patients_millions"])))
    published_share[k] = {
        "table2_weighted_usd_per_person": fmt(w),
        "share_pct_of_table2_weighted_total": fmt(100*w/overall),
        "published_national_usd_billions": val,
        "national_usd_billions_using_table2": fmt(expected),
        "national_usd_billions_rounding_band": fband(expected_rng),
        "bands_intersect": inter(expected_rng, h(val)) is not None,
        "published_share_pct": pct,
        "percent_point_difference_print_minus_table2": fmt(D(pct)-100*w/overall)
    }
old = J["previous_estimates_usd_billions"]
u = D(R["rate_cny_per_usd"])
wtp_21 = D(R["nbs_gdp_per_capita_cny"]["2021"])*3/u
wtp_20 = D(R["methods_wtp_usd"][1])
ren_rows = {}
thresholds = []
for row in R["model_displayed_rows"]:
    c1, c0 = row["c_screen"], row["c_compare"]
    q1, q0 = row["q_screen"], row["q_compare"]
    d_c_pair = s(h(c1), h(c0))
    d_c_col = h(row["delta_c"])
    d_q = inter(s(h(q1), h(q0)), h(row["delta_q"]))
    printed_i = h(row["icer"])
    assert d_q is not None and d_q[0] > 0
    group_bare_i = fraction(d_c_pair, d_q)
    ratio_c = product(printed_i, d_q)
    pair_c = inter(d_c_pair, ratio_c)
    print_c = inter(d_c_col, ratio_c)
    common_c = inter(pair_c, print_c) if pair_c and print_c else (pair_c or print_c)
    assert common_c
    out = {
        "published_screening_minus_comparison_cost": fmt(D(c1)-D(c0), 2),
        "printed_increment_cost": row["delta_c"],
        "delta_cost_bands_overlap": inter(d_c_pair, d_c_col) is not None,
        "group_cost_icer_band": fband(group_bare_i, 3),
        "group_cost_and_printed_icer_can_coexist": pair_c is not None,
        "delta_cost_and_printed_icer_can_coexist": print_c is not None,
        "cost_band_compatible_with_icer": fband(common_c),
        "qaly_increment_rounding_band": fband(d_q)
    }
    if "nmb" in row:
        nmb = D(row["nmb"])
        nmb_band = h(row["nmb"])
        # Retain the cost reading compatible with displayed QALYs and ICER.
        center = (D(c1)-D(c0)) if pair_c is not None and print_c is None else D(row["delta_c"])
        if not common_c[0] <= center <= common_c[1]:
            center = sum(common_c)/2
        q_center = center / D(row["icer"])
        lambda_est = (nmb+center)/q_center
        lambda_band = bounds(i*(1+m/c) for i, m, c in
                             itertools.product(printed_i, nmb_band, common_c))
        values = {
            "published_nmb_usd": row["nmb"],
            "curve_compatible_cost_point": fmt(center),
            "icer_implied_qaly_point": fmt(q_center, 9),
            "implied_threshold_usd": fmt(lambda_est, 4),
            "implied_threshold_rounding_band": fband(lambda_band, 4),
            "fits_methods_threshold": lambda_band[0] <= wtp_20 <= lambda_band[1],
            "fits_2021_gdp_threshold": lambda_band[0] <= wtp_21 <= lambda_band[1],
            "nmb_at_methods_wtp_point": fmt(wtp_20*q_center-center),
            "nmb_at_2021_gdp_wtp_point": fmt(wtp_21*q_center-center),
            "nmb_at_methods_wtp_from_arm_displays": fband(
                s(product((wtp_20,wtp_20), d_q), d_c_pair)),
            "death_avoided_pct_from_count": fmt(D(row["death_avoided"])*100/R["model_cohort"],3),
            "untreated_severe_avoided_pct_from_count": fmt(D(row["untreated_severe_avoided"])*100/R["model_cohort"],3)
        }
        # Explicit compatible witness at the statistical communiqué's 2021 RMB GDP.
        scale = wtp_21/D(row["icer"])-1
        nmb_c = bounds(v/scale for v in nmb_band)
        c_witness = inter(nmb_c, common_c)
        values["constructive_cost_witness_2021_wtp"] = (
            fmt(sum(c_witness)/2,9) if c_witness else None)
        out.update(values)
        if row["id"] != "start_70":
            thresholds.append(lambda_band)
    ren_rows[row["id"]] = out
threshold_window = max(t[0] for t in thresholds), min(t[1] for t in thresholds)

S3 = R["supplement_s3_values"]
cost_source = {x[0]: x[3] for x in J["table_2_n_and_mean"]}
factor_windows = [fraction(h(row[1]),h(cost_source[row[0]])) for row in S3["rows"]]
factor_window = max(a[0] for a in factor_windows),min(a[1] for a in factor_windows)
s3_labeled = list(map(D,S3["point_lower_upper"]))
s3_from_items = [sum(D(row[i]) for row in S3["rows"]) for i in range(1,4)]
fig = R["fig_4_pixels"]
fig_thresholds = [R["methods_wtp_usd"][0], R["figures_3_4_wtp_usd"][0],
                  R["methods_wtp_usd"][1], R["figures_3_4_wtp_usd"][1]]

out = {
    "jia_2018": {
        "national_from_displayed_n_and_mean_usd_billions": fmt(national*per/1000, 8),
        "national_difference_usd_billions": fmt(published_national-national*per/1000,8),
        "national_difference_pct_of_published": fmt(100*(published_national-national*per/1000)/published_national),
        "national_rounding_band_from_n_and_mean_usd_billions": fband(national_compatible),
        "printed_national_rounding_band_usd_billions": fband(h(J["total_national_usd_billions"])),
        "national_headline_compatible": inter(national_compatible,h(J["total_national_usd_billions"])) is not None,
        "population_implied_millions_if_other_cells_fixed": fmt(published_national*1000/per,9),
        "table2_weighted_total_per_person_usd": fmt(overall,9),
        "weighted_total_band_intersects_published_person_cost": inter(
            (overall_lo, overall_hi),h(J["per_person_usd"])) is not None,
        "subtotals": published_share,
        "previous_to_new_national_fold": fmt(published_national/D(old["china_2015"])),
        "correct_2015_world_replacement": fmt(D(old["globally_2015"])-D(old["china_2015"])+published_national,2),
        "university_news_global_amount_factors": {
            y: fmt(D(old[y])/D(value),0)
            for y, value in J["ccmu_news_previous_estimates_usd_billions"].items()
        },
        "university_news_new_global_forecasts_labeled_china_factors": {
            y:fmt(D(J["new_global_forecast_usd_billions"][y])/D(v),0)
            for y,v in J["ccmu_news_new_estimates_labeled_china_usd_billions"].items()
        },
        "table1": {
            group: {"count_sum":sum(q[1] for q in rows),
                    "displayed_percent_sum":fmt(sum(D(q[2]) for q in rows),2),
                    "rows":[[label,count,val,fmt(D(count)*100/n,2)] for label,count,val in rows]}
            for group,rows in J["table_1"].items()
        }
    },
    "ren_2022": {
        "rows":ren_rows,
        "threefold_GDP_threshold_from_NBS_2020_using_paper_FX":fmt(D(R["nbs_gdp_per_capita_cny"]["2020"])*3/u),
        "threefold_GDP_threshold_from_NBS_2021_using_paper_FX":fmt(wtp_21),
        "five_compatible_rows_common_threshold_band":fband(threshold_window,4),
        "all_five_can_use_the_figures_threshold_from_NBS_2021":threshold_window[0] <= wtp_21 <= threshold_window[1],
        "fig_4_approx_probability_pct_by_threshold": {
           th: fmt(D(100)*(D(fig["y_0"])-D(y))/(fig["y_0"]-fig["y_1"]),2)
           for th,y in zip(fig_thresholds,fig["orange_median_y"])
        },
        "table2_mci_point_within_table2_range":
          D(R["treated_mci_point_lower_upper"][1]) <= D(R["treated_mci_point_lower_upper"][0]) <= D(R["treated_mci_point_lower_upper"][2]),
        "table3_severe_lower_fraction_of_point":fmt(D(R["scenario4_severe_ad_point_lower_upper"][1])/D(R["scenario4_severe_ad_point_lower_upper"][0])),
        "supplement_s3_column_totals_from_items": [fmt(x,1) for x in s3_from_items],
        "supplement_s3_amounts_if_converted_as_cny_to_usd": [fmt(c/u,1) for c in s3_labeled],
        "supplement_s3_over_jia_2018_conditional_means": {
          name:fmt(D(point)/D(cost_source[name]),7) for name,point,_,_ in S3["rows"]
        },
        "supplement_s3_common_factor_rounding_band": fband(factor_window,9),
        "supplement_s3_common_factor_feasible": factor_window[0] <= factor_window[1],
        "blue_and_ren_cite_printed_share_triplet":R["cost_shares_pct"] == J["published_shares_pct"]
    },
    "who_2021": {
        "informal_care_pct_check_2019": fmt(D(W["informal_2019_usd_billions"])*100/D(W["total_2019_usd_billions"]),1),
        "difference_between_2030_scenarios_usd_trillions": fmt(D(W["projected_2030_usd_trillions"][1])-D(W["projected_2030_usd_trillions"][0]),1)
    }
}
print(json.dumps(out, ensure_ascii=False, indent=2))
