"""Recompute printed CREAD contrasts and Yang 2019 Fig. 5 proportions."""
from decimal import Decimal
from fractions import Fraction
import json
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parent
D = Decimal


def fisher(a, b, c, d):
    """Two-sided fixed-margin probability ordering used by R fisher.test."""
    row = a + b
    positive = a + c
    neg = b + d
    w_obs = comb(positive, a) * comb(neg, row - a)
    weights = [comb(positive, x) * comb(neg, row-x)
               for x in range(max(0, row-neg), min(row, positive)+1)]
    return Fraction(sum(w for w in weights if w <= w_obs), comb(positive+neg, row))


def contrast(obj):
    p, c = map(D, obj["adjusted_mean"])
    delta = D(obj["p_minus_c"])
    assert p - c == delta
    lower, upper = map(D, obj["ci_p_minus_c"])
    order = obj["eu_display_group_order"]
    display = delta if order[0] == "placebo" else -delta
    return {
        "p_minus_c": str(delta), "c_minus_p": str(-delta),
        "ci_p_minus_c": [str(lower), str(upper)],
        "ci_c_minus_p": [str(-upper), str(-lower) if lower else str(lower)],
        "eu_first_minus_second": str(display),
        "printed_point_matches_first_minus_second": display == delta,
        "alternative_sign_separation": str(abs(display - delta)),
    }


def main():
    data = json.loads((ROOT / "inputs.json").read_bytes())
    out = {}
    for trial in ("CREAD", "CREAD2"):
        obj = data[trial]
        n = sum(obj["randomized"])
        at_visit = sum(obj["visit_observed"])
        assert obj["screened"] - obj["excluded"] == n
        out[trial] = {
            "screened": obj["screened"], "randomized_total": n,
            "safety_total": sum(obj["safety"]),
            "reported_primary_week": obj["reported_primary_week"],
            "protocol_primary_week": obj["protocol_primary_week"],
            "week_shift": obj["protocol_primary_week"]-obj["reported_primary_week"],
            "observed_at_reported_week": at_visit,
            "observed_at_reported_week_pct_of_total_randomized": round(100 * at_visit / n, 6),
            "contrast": contrast(obj),
            "eu_centres_minus_article_sites": obj["eu_reported_centres"]-obj["publication_sites"],
            "eu_selected_enrollment_areas": obj["eu_selected_enrollment_areas"],
        }
    out["CREAD2_secondary_positive_control"] = contrast(data["CREAD2"]["secondary_positive_control"])
    assert out["CREAD"]["contrast"]["printed_point_matches_first_minus_second"]
    assert not out["CREAD2"]["contrast"]["printed_point_matches_first_minus_second"]
    assert out["CREAD2_secondary_positive_control"]["printed_point_matches_first_minus_second"]

    y = data["yang_2019"]
    counts = {}
    for col in y["columns"]:
        rows = [x[col] for x in y["figure_5_results"].values() if col in x]
        counts[col] = [sum(x[k] for x in rows) for k in (0, 1)]
    assert [x[1] for x in counts.values()] == y["baseline_quantifiable"]
    p, pn = counts["placebo"]
    rn = sum(counts[k][1] for k in ("SC", "IV"))
    ry = sum(counts[k][0] for k in ("SC", "IV"))
    out["yang_2019"] = {
        "groups": counts,
        "total_pair_count": sum(y["paired_specimens"]),
        "oligomer_assayed": y["oligomer_assay_n"],
        "has_quantifiable_baseline": sum(y["baseline_quantifiable"]),
        "drug_pct_with_decrease": round(100*ry/rn, 8),
        "all_quantifiable_pct_with_decrease": round(100*(ry+p)/(rn+pn), 8),
        "placebo_pct_with_decrease": round(100*p/pn, 8),
        "two_sided_fisher_vs_placebo": {
            k: round(float(fisher(a,b-a,p,pn-p)), 11)
            for k,(a,b) in counts.items() if k != "placebo"
        },
    }
    print(json.dumps(out, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
