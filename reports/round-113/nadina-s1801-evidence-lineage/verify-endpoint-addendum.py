#!/usr/bin/env python3
"""Aggregate arithmetic and conditional log-rank checks from published figures."""
from decimal import Decimal
from itertools import product
from pathlib import Path
from math import erfc, sqrt
import json

d = json.loads(Path(__file__).with_name("endpoint-addendum-evidence.json").read_text(encoding="utf-8"))
s, a = d["nadina"], d["amaria"]
orig = [Decimal(str(v)) for v in s["twelve_month_efs_KM_percent"]]
w = [Decimal(str(v)) for v in s["wilson_12mo_EFS_percent"]]
assert w[0] == Decimal(str(s["CI_99_9"][0][0])) and w[1] == orig[1]
for cat in [s["local_pCR_near_pCR_MPR"], s["central_pCR_near_pCR_MPR"]]:
    assert sum(cat[:2]) == cat[-1]
assert sum(s["central_RFS_path_layers"]) == s["surgical_pathology_denominator"]
assert [round(x) for x in s["central_RFS_12mo_percent"]] == s["wilson_EFS_12mo_table_percent"]

pcr, near, ppr, none = a["pCR_near_pCR_pPR_pNR"]
assert [pcr + near + ppr, none] == [a["fig3c_risk_row_at_0_5_10_15_20_25_30_35"][g][0] for g in ["any_response", "none"]]
setup = a["coarse_risk_intervals_before_five_failure_steps"]
def conditional_logrank(yes):
    u, v = 0, 0
    for yr, nr, observed in zip(yes, setup["none"], setup["event_in_any_response"]):
        exp = yr / (yr + nr)
        u += observed - exp
        v += exp * (1 - exp)
    return erfc(abs(u) / sqrt(2 * v))
bounds = [
    (conditional_logrank(pattern), pattern)
    for pattern in product(*(range(hi0, hi1 + 1) for hi0, hi1 in setup["any_response"]))
]
assert len(bounds) == 168
compatible = [p for p, pattern in bounds if 0.0045 <= p < 0.0055]
assert len(compatible) == 27
witness = (21,18,13,9,5)
rfs=a["landmark_RFS"]
print(json.dumps({
    "wilson_two_printed_values_difference_percentage_points": float(w[0] - w[1]),
    "primary_paper_point_estimate_difference_percentage_points": float(orig[0] - orig[1]),
    "absolute_difference_between_displays_percentage_points": float((orig[0] - orig[1]) - (w[0] - w[1])),
    "near_pCR_percent_of_212_local_and_central": [100 * s[key][1] / s["randomized"][0] for key in ["local_pCR_near_pCR_MPR","central_pCR_near_pCR_MPR"]],
    "Amaria_surgical_any_response_split_and_pCR_split": [[pcr + near + ppr, none], [pcr, near + ppr + none]],
    "Amaria_24m_RFS_difference_any_and_pCR_percentage_points": [rfs["any_response"][1] - rfs["none"][1],rfs["pCR"][1] - rfs["not_pCR"][1]],
    "conditional_logrank_enumerated": len(bounds),
    "conditional_logrank_p_span": [min(bounds)[0], max(bounds)[0]],
    "round_to_0_005_count": len(compatible),
    "constructive_P_in_bound_not_inferred_or_literal_at_risk": conditional_logrank(witness),
}, ensure_ascii=False, indent=2))
