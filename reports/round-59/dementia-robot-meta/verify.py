#!/usr/bin/env python3
"""Read-only, deterministic checks of published aggregate values (Python 3.9+)."""
import json
import math
from pathlib import Path
from statistics import NormalDist

data = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
Z975 = NormalDist().inv_cdf(0.975)


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    return round(x, 8) if isinstance(x, float) else x


def ci(point, se):
    return [point - Z975 * se, point + Z975 * se]


def fixed(rows):
    effects = [r["mean"][0] - r["mean"][1] for r in rows]
    variances = [sum(s ** 2 / n for s, n in zip(r["sd"], r["n"])) for r in rows]
    w = [1 / v for v in variances]
    pooled = sum(x * y for x, y in zip(w, effects)) / sum(w)
    se = math.sqrt(1 / sum(w))
    q = sum(wi * (yi - pooled) ** 2 for wi, yi in zip(w, effects))
    return {
        "MD": pooled, "CI95": ci(pooled, se), "SE": se, "Z": pooled / se,
        "Q": q, "I2_pct": max(0, 1 - (len(rows) - 1) / q) * 100 if q else 0,
        "study": {
            row["trial"]: {"MD": effect, "CI95": ci(effect, math.sqrt(var)), "weight_pct": wi / sum(w) * 100}
            for row, effect, var, wi in zip(rows, effects, variances, w)
        },
    }


def dl(rows):
    y = [r["SMD"] for r in rows]
    v = [((r["ci"][1] - r["ci"][0]) / (2 * Z975)) ** 2 for r in rows]
    w = [1 / x for x in v]
    mf = sum(a*b for a, b in zip(w, y)) / sum(w)
    q = sum(wi * (yi - mf) ** 2 for wi, yi in zip(w, y))
    df = len(rows) - 1
    c = sum(w) - sum(wi ** 2 for wi in w) / sum(w)
    tau2 = max(0, (q - df) / c)
    wr = [1 / (x + tau2) for x in v]
    mr = sum(a*b for a, b in zip(wr, y)) / sum(wr)
    return {"k": len(rows), "SMD": mr, "CI95": ci(mr, math.sqrt(1 / sum(wr))),
            "I2_pct": max(0, 1 - df/q) * 100 if q else 0, "tau2": tau2}


out = {}
p = data["petersen_2017"]
for use, f in [("RAID", "figure_5_RAID"), ("CSDD", "figure_3_CSDD")]:
    pp = p["Table_1_baseline"][use]
    ch = p["Table_2_change_post_minus_pre"][use]
    fig = data["hsieh_2023"][f]
    peter = next(r for r in fig["rows"] if r["trial"] == "Petersen 2017")
    by_control = [bl + ch["mean"][1] for bl in pp["mean"]]
    implied = [a+b for a, b in zip(pp["mean"], ch["mean"])]
    diff = ch["mean"][0] - ch["mean"][1]
    assert peter["n"] == p["n_at_baseline"]
    assert all(math.isclose(a, b) for a,b in zip(peter["mean"], by_control if use == "RAID" else implied))
    assert peter["sd"] == ([ch["se"][1]]*2 if use == "RAID" else ch["se"])
    ch_se = math.hypot(*ch["se"])
    # If the same paired sample supplies both tables and SE = SD(change)/sqrt(n),
    # the reverse triangle inequality for centered score vectors bounds SD(post).
    min_postsd = [abs(sd-se * math.sqrt(n)) for sd,se,n in zip(pp["sd"], ch["se"], peter["n"])]
    assert all(figure_sd < lower for figure_sd, lower in zip(peter["sd"], min_postsd))
    computed = fixed(fig["rows"])
    assert abs(computed["MD"] - fig["pooled_md"]) < 0.006
    assert all(abs(a - b) < 0.006 for a,b in zip(computed["CI95"],fig["pooled_ci"]))
    out[f] = {
        "figure_reproduction": computed,
        "petersen_baseline_difference": pp["mean"][0] - pp["mean"][1],
        "petersen_implied_post_means_if_same_people": implied,
        "petersen_implied_post_difference_if_same_people": implied[0] - implied[1],
        "petersen_change_contrast": diff,
        "petersen_change_contrast_independent_arm_normal_sensitivity": {"SE": ch_se, "CI95": ci(diff, ch_se)},
        "petersen_post_values_if_control_change_were_used_on_both_arms": by_control,
        "conditional_minimum_post_SD_same_people_and_mean_change_SE": min_postsd,
        "post_score_SD_from_Table_1_and_2": "not identified: change/post-baseline covariance missing",
    }
r = data["du_2023"]["printed_figure_2A_PRT_rows"]
out["du_pairwise_sensitivity_only"] = {
    "all_six_rows_from_rounded_figure": dl(r),
    "five_rows_after_removing_doll_trial": dl([item for item in r if item.get("Table_1") != "Lifelike doll"]),
    "doll_weight_pct_in_full_Figure2A": next(item["paper_overall_weight_pct"] for item in r if item.get("Table_1") == "Lifelike doll"),
}
assert p["Table_2_change_post_minus_pre"]["RAID"]["mean"][1] == 0.55
assert all(sum(i["meta_arm_n"]) == sum(i["trial_arm_n"]) and i["meta_setting"] != i["trial_setting"]
           for i in data["du_2023"]["olsen_rows"])
assert data["du_2023"]["olsen_rows"][1]["meta_arm_n"] == list(reversed(data["du_2023"]["olsen_rows"][1]["trial_arm_n"]))
out["du_olsen_trials"] = data["du_2023"]["olsen_rows"]
print(json.dumps(clean(out), ensure_ascii=False, indent=2))
