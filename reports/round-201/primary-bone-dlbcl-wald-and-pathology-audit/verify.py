#!/usr/bin/env python3
"""Reproduce R201 using only transcribed public aggregate cells."""
from decimal import Decimal, ROUND_HALF_UP
from math import erfc, exp, sqrt
from statistics import NormalDist
import json

ROWS = (
    ("beta2_microglobulin", -2.677, 1.333, 4.036, 0.069, 0.005, 0.937, 0.045),
    ("ecog", -1.227, 1.468, 0.699, 0.293, 0.016, 5.206, 0.403),
    ("soft_tissue_invasion", -1.177, 1.250, 0.887, 0.308, 0.027, 3.571, 0.887),
    ("initial_response", 0.350, 1.481, 0.056, 1.419, 0.078, 25.878, 0.813),
)

def p_wald(wald):
    return erfc(sqrt(wald / 2))

def round_decimal(value, places):
    return float(Decimal(str(value)).quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP))

def audit_row(row):
    key, beta, se, wald, hr, lo, hi, p = row
    delta = 0.0005
    b = abs(beta)
    w_coef_min = ((b-delta)/(se+delta))**2
    w_coef_max = ((b+delta)/(se-delta))**2
    w_joint_min = max(wald-delta, w_coef_min)
    w_joint_max = min(wald+delta, w_coef_max)
    assert w_joint_max >= w_joint_min
    w_p_min = p_wald(w_joint_max)
    w_p_max = p_wald(w_joint_min)
    z975 = NormalDist().inv_cdf(.975)
    return {
        "row": key, "published_wald": wald, "published_p": p,
        "published_log_wald_ci95": [lo, hi], "published_hr": hr,
        "wald_from_rounded_coefficient_and_se": (beta/se)**2,
        "wald_from_coefficient_rounding_envelope": [w_coef_min, w_coef_max],
        "joint_wald_rounding_envelope": [w_joint_min, w_joint_max],
        "two_sided_wald_p_at_printed_wald": p_wald(wald),
        "two_sided_wald_p_from_rounded_coefficient_and_se": p_wald((beta/se)**2),
        "joint_wald_p_envelope": [w_p_min, w_p_max],
        "reported_p_rounding_envelope": [p-delta,p+delta],
        "wald_p_rounding_intersects": max(w_p_min, p-delta) <= min(w_p_max, p+delta),
        "center_p_rounds_to_printed_p": round_decimal(p_wald(wald), 3) == p,
        "hr_from_rounded_coefficient": exp(beta),
        "log_wald_ci95_from_rounded_coefficient_and_se": [
            exp(beta-z975*se), exp(beta+z975*se)
        ],
    }

rows=[audit_row(row) for row in ROWS]
assert [r["center_p_rounds_to_printed_p"] for r in rows]==[True, True, False, True]
assert [r["wald_p_rounding_intersects"] for r in rows]==[True, True, False, True]
target=rows[2]
assert target["published_wald"] == target["published_p"]
assert target["reported_p_rounding_envelope"][0] > target["joint_wald_p_envelope"][1]
assert round_decimal(target["hr_from_rounded_coefficient"],3)==target["published_hr"]
assert [round_decimal(v,3) for v in target["log_wald_ci95_from_rounded_coefficient_and_se"]]==target["published_log_wald_ci95"]

n, hist = 21, [12,6,2]
pct=[100*v/n for v in hist]
pcts_printed=[57.1,28.6,9.5]
assert [round_decimal(v,1) for v in pct]==pcts_printed
assert sum(hist) == 20 and n-sum(hist) == 1

data={
    "xuzhou_table_2": rows,
    "xuzhou_soft_tissue_separation_of_p_ranges": target["reported_p_rounding_envelope"][0]-target["joint_wald_p_envelope"][1],
    "beijing_pathology_summary": {
        "all_primary_bone_lymphoma": n,
        "listed_histologies_dlbcl_alcl_t_lymphoblastic": hist,
        "listed_count_sum": sum(hist),
        "arithmetic_remainder": n-sum(hist),
        "pct_of_full_cohort": pct,
        "pct_printed_in_english_abstract": pcts_printed,
        "listed_pct_of_full_cohort": 100*sum(hist)/n
    }
}
print(json.dumps(data,ensure_ascii=True,indent=2,sort_keys=True))
