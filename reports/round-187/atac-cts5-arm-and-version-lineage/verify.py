#!/usr/bin/env python3
"""Recompute from the public publication aggregates in source-values.json."""

from decimal import Decimal as D
import json
import math
from pathlib import Path
from statistics import NormalDist


def main():
    data = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
    arms = data["ATAC2002"]["arms"]
    randomized = sum(arms.values())
    mono = arms["alone_anastrozole"] + arms["alone_tamoxifen"]
    assert randomized == data["ATAC2002"]["reported_randomized"] == 9366
    assert mono == data["ATAC100mo"]["monotherapy_itt"] == 6241
    assert randomized - mono == arms["combination"] == 3125

    tr = data["TransATAC"]
    rs_n = sum(tr["clinical_lymph_node_strata"].values())
    assert tr["reported_RS"] == rs_n == 1231
    src = tr["CN16_adjacent_HR_pairwise"]
    hr = D(src["intermediate_vs_low"])
    lo, hi = map(D, src["ci"])
    half_unit = D(src["rounding_decimal"]) / 2
    hr_upper, lo_upper, hi_lower = hr + half_unit, lo + half_unit, hi - half_unit
    zcrit = NormalDist().inv_cdf(.975)
    # We use only the narrowest admissible full CI width, and the largest HR.
    # This intentionally relaxes the requirement that the printed interval be log-centered at that HR.
    se_lower = math.log(float(hi_lower / lo_upper)) / (2 * zcrit)
    z_upper = math.log(float(hr_upper)) / se_lower
    p_lower = math.erfc(z_upper / math.sqrt(2))
    assert p_lower > float(src["adjacent_p_lt"])

    cts = data["CTS5"]
    taj = data["Tajiri"]
    iv = [D(x) for x in cts["initial_cutoffs"]]
    fv = [D(x) for x in cts["final_cutoffs"]]
    assert cts["CN22_cutoffs"] == cts["initial_cutoffs"]
    assert taj["method_cutoffs"] == cts["final_cutoffs"]
    assert taj["included_postmenopausal_n"] < taj["initial_postmenopausal_n"]
    gaps = [x-y for x, y in zip(iv, fv)]
    assert gaps == [D("1.22"), D("1.16")]

    print(json.dumps({
        "atac_randomized_three_arms": randomized,
        "atac_two_monotherapy_arms": mono,
        "atac_combination_arm": randomized - mono,
        "transatac_with_recurrence_score": rs_n,
        "transatac_event_counts_by_stratum": tr["distant_recurrences"],
        "log_wald_conditional": {
            "rounding_HR_upper": str(hr_upper),
            "rounding_L_upper": str(lo_upper),
            "rounding_U_lower": str(hi_lower),
            "min_CI_ratio": str(hi_lower / lo_upper),
            "log_SE_lower": round(se_lower, 12),
            "z_upper": round(z_upper, 12),
            "two_sided_p_lower": round(p_lower, 12)
        },
        "cts5_atac_training": cts["train_atac_n"],
        "cts5_big1_98_validation": cts["validation_big_n"],
        "cts5_initial_minus_final_cutoffs": [str(x) for x in gaps],
        "tajiri_population_and_included_analysis": [
            taj["initial_postmenopausal_n"], taj["included_postmenopausal_n"]
        ]
    }, indent=2))


if __name__ == "__main__":
    main()
