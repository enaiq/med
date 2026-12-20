#!/usr/bin/env python3
"""R123 offline arithmetic from printed aggregates and verified figure bands."""
from hashlib import sha256
from itertools import product
from math import erfc, exp, sqrt
from pathlib import Path
import argparse
import json

GROUPS = {
    "mao_fig3": {"size": [685, 406], "x_zero_end": [73, 501, 200], "y_one_zero": [35, 336],
                 "centers": {"12": 99, "25": 126, "36": 150, "60": 201},
                 "y_bands": {"12": [106, 130], "25": [152, 162],
                             "36": [183, 196], "60": [245, 246]},
                 "tail_columns": [447, 448],
                 "sha256": "636bbf7cb7fd1f50bb142db73190528ed23ac98f76a298225a3ea4addb105dbe"},
    "mao_fig4": {"size": [685, 378], "x_zero_end": [65, 516, 200], "y_one_zero": [31, 319],
                 "centers": {"60": 200, "90": 268},
                 "y_bands": {"vaginal_60": [232, 233], "vulvar_60": [180, 181],
                             "vaginal_90": [267, 268], "vulvar_90": [235, 236]},
                 "vulvar_tail_columns": [459, 460],
                 "sha256": "6339693e6fd3a0ed517610b49ea08d8c736a4b12402dd6bd58b3327514ada12f"},
    "zhao_fig2": {"size": [700, 526], "x_zero_end": [88, 530, 100], "y_one_zero": [16, 462],
                  "centers": {"60": 353}, "y_bands": {"vulvar_60": [252, 254]},
                  "sha256": "78bc02c24f381963d9d39c4d0ca12251a819780873e91b4967058f7b9e9948af"},
}
PIXEL_PAD = 2
PUBLISHED_MAO = {"12": 73.3, "36": 53.3, "60": 16.7}


def pad_range(centers, padding=PIXEL_PAD):
    return (centers[0] - padding, centers[-1] + padding)


def ordinate_bounds(fig, edge):
    y_one, y_zero = fig["y_one_zero"]
    vertices = product(pad_range(edge), pad_range([y_one]), pad_range([y_zero]))
    vals = [100 * (z-v)/(z-o) for v,o,z in vertices]
    return [round(min(vals), 6), round(max(vals), 6)]


def time_bounds(fig, edge):
    x_zero, x_end, end_months = fig["x_zero_end"]
    vertices = product(pad_range(edge), pad_range([x_zero]), pad_range([x_end]))
    vals = [end_months*(v-z)/(e-z) for v,z,e in vertices]
    return [round(min(vals), 6), round(max(vals), 6)]


def intersects(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def printed_band(x, decimals=1):
    d = 0.5*10**(-decimals)
    return [x-d, x+d]


def wald_zhao():
    # In printed Table 1 order: site, size, ulceration, adjuvant, surgical scope.
    rows = [(2.693, 1.142, .018, 14.774), (1.887, .805, .019, 6.600),
            (2.028, .907, .025, 7.596), (1.455, .843, .084, 4.284),
            (.680, .928, .464, 1.973)]
    out = []
    for b, se, p, ratio in rows:
        b_lo, b_hi = printed_band(b, 3)
        se_lo, se_hi = printed_band(se, 3)
        p_expand = [erfc(b_hi/se_lo/sqrt(2)), erfc(b_lo/se_hi/sqrt(2))]
        ratio_expand = [exp(b_lo), exp(b_hi)]
        out.append({"exp_b": round(exp(b), 7), "printed_ratio": ratio,
                    "exp_rounds_compatibly": intersects(ratio_expand, printed_band(ratio, 3)),
                    "p_wald": round(erfc(b/se/sqrt(2)),9), "printed_p": p,
                    "p_rounds_compatibly": intersects(p_expand, printed_band(p,3))})
    return out


def build():
    fs = {g: {p:ordinate_bounds(v,edge) for p,edge in v["y_bands"].items()} for g,v in GROUPS.items()}
    fig3_time = time_bounds(GROUPS["mao_fig3"], GROUPS["mao_fig3"]["tail_columns"])
    fig4_time = time_bounds(GROUPS["mao_fig4"], GROUPS["mao_fig4"]["vulvar_tail_columns"])
    p_band = printed_band(PUBLISHED_MAO["36"])
    mao_reconstitution = {k:intersects(printed_band(y),fs["mao_fig3"][k]) for k,y in PUBLISHED_MAO.items()}
    diff = {k: round(fs["mao_fig4"]["vulvar_"+k][0]-fs["mao_fig4"]["vaginal_"+k][1],6) for k in ("60","90")}
    assert p_band[0] > 50 and fs["mao_fig3"]["25"][0] > 50 and mao_reconstitution=={"12":True,"36":False,"60":False}
    assert all(d>0 for d in diff.values()) and min(fig3_time)>36 and intersects(fig3_time,fig4_time)
    zhao_control = intersects(printed_band(46.9),fs["zhao_fig2"]["vulvar_60"])
    assert zhao_control
    rows = wald_zhao()
    assert all(r["exp_rounds_compatibly"] and r["p_rounds_compatibly"] for r in rows)
    yang = [round(100*a/29,6) for a in (10,4,3)]
    assert [round(x,1) for x in yang] == [34.5,13.8,10.3]
    # With fixed baseline n and no delayed entry, the absence of censoring provides
    # the upper KM survival at a fixed number of cumulative observed events.
    cap31 = max(d for d in range(32) if 100 * (31-d)/31 >= printed_band(32.3)[0])
    return {"figures": {"transcription": GROUPS, "padding_for_axis_and_height_px": PIXEL_PAD,
                        "curve_percent_bands": fs,
                        "mao_fig3_last_downstep_months": fig3_time,
                        "mao_fig4_vulvar_last_downstep_months": fig4_time,
                        "mao_fig4_vulvar_minus_vaginal_minimum_pp": diff,
                        "zhao_fig2_vulvar_60mo_46_9_control":zhao_control},
            "mao": {"n":60,"site_counts_sum":sum((35,15,10)), "reported_os_followup_months":[12,36],
                    "published_os_percent":PUBLISHED_MAO,"published_median_os_months":25,
                    "os_36_rounding_interval":p_band,
                    "median_implied_upper_os_36_percent":50,
                    "body_headline_vs_figure_overlap":mao_reconstitution,
                    "pathology_modes_total":sum((40,12,7)),"reported_confirmed":59,
                    "age_at_least_55_reported_hr": .009},
            "zhao":{"case_counts_sum":sum((16,18)), "figo_partition_sum":sum((20,4,6,4)),
                    "ajcc_partition_sum":sum((2,16,5,7,4)),"zhao_table1_wald_controls":rows},
            "yang":{"pooled_recurrence_percent":round(100*29/51,6),
                    "site_percentages_10_4_3_of_29": yang, "reported": [34.5,13.9,10.3]},
            "huang":{"cohort_n":31,"treated_n":29,"ever_deaths":23,"surviving_n":8,
                    "assuming_same_fixed_risk_set_five_year_maximum_deaths":cap31,
                    "assuming_same_fixed_risk_set_minimum_late_deaths":23-cap31},
            "historical_ncdb":{"all_diagnosed_1985_1994":84836,"all_dss_1985_1989":25795,
                     "female_genital_mucosal_dss_n":59,"five_year_dss_pct":11.4,
                     "historical_mucosal_proportion_pct":1.3,"literal_ca_print_one_third_pct":round(1/3,6)}}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check-local-sha256", nargs=2, metavar=("FIGURE_KEY","LOCAL_FILE"),
                     help="Optional integrity check for a user-supplied local original")
    o = cli.parse_args()
    if o.check_local_sha256:
        key, p = o.check_local_sha256
        assert sha256(Path(p).read_bytes()).hexdigest() == GROUPS[key]["sha256"]
    print(json.dumps(build(), ensure_ascii=False, indent=2, sort_keys=True))
