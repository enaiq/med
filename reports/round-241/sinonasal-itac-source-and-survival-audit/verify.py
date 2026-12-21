"""Audit published source counts and conditional Wald footprints; standard library only."""
import json
from decimal import Decimal, ROUND_HALF_UP
from math import erfc, log, sqrt

# Huang Table 1, case counts in published record order, keyed by reference.
T1 = {4: [2], 7: [153], 9: [169], 19: [30], 17: [31, 43],
      36: [4], 37: [5], 21: [10], 12: [117, 252], 23: [62],
      34: [42], 38: [8], 11: [123], 22: [23, 20], 35: [32]}
OLD = {10: 44}  # Leuven earlier publication, in bibliography but outside Table 1.
ROWS = [
    ("3y_survival", [4,7,9,10,17,19,21,22,23,36,38], 404, 555, "72.8"),
    ("5y_survival_control", [4,7,9,11,19,22,34,35,36,38], 401, 606, "66.2"),
    ("10y_survival_control", [4,7,11,38], 140, 286, "49"),
    ("local_recurrence", [4,7,9,10,11,17,19,21,22,23,34,35,36,37,38], 244, 757, "32.2")
]


def pct(n, d, label):
    return str((Decimal(100)*Decimal(n)/Decimal(d)).quantize(Decimal(label), rounding=ROUND_HALF_UP))


def sums():
    out = {}
    for label, refs, n, printed_d, printed_pct in ROWS:
        placed = {str(r): T1[r] for r in refs if r in T1}
        d = sum(sum(v) for v in placed.values())
        plus = d + sum(OLD.get(r, 0) for r in refs)
        out[label] = {"table2_refs":refs, "table1_record_counts_by_ref":placed,
                      "printed_numerator":n, "printed_denominator":printed_d,
                      "replayed_table1_denominator":d, "if_add_referenced_ref10":plus,
                      "printed_percent":printed_pct,
                      "replayed_percent":pct(n,d,printed_pct)}
        assert d==printed_d and pct(n,d,printed_pct)==printed_pct
    assert out["3y_survival"]["if_add_referenced_ref10"] == 599
    assert out["local_recurrence"]["if_add_referenced_ref10"] == 801
    assert out["5y_survival_control"]["if_add_referenced_ref10"] == 606
    assert sum(len(v) for v in T1.values()) == 18
    assert sum(sum(v) for v in T1.values()) == 1126
    return out


def wald(hr, lower, upper):
    symmetric_log_se = log(upper/lower)/(2*1.959963984540054)
    return erfc(log(hr)/(sqrt(2)*symmetric_log_se))


def leuven():
    hr, lower, upper = 2.34, 1.08, 5.09
    e = .005  # conservative closed envelopes for all three two-decimal displays
    lo_p, hi_p = wald(hr+e, lower+e, upper-e), wald(hr-e, lower-e, upper+e)
    assert hi_p < .035 and lo_p > .025
    return {
        "adult_n":200, "age_range_years":[39,93],
        "t3_vs_t1_os": {
            "hr":hr, "ci":[lower, upper], "results_p_label":".032",
            "caption_p_label":".32", "conditional_wald_p_from_rounded_inputs":round(wald(hr,lower,upper),10),
            "conservative_rounding_wald_p_bounds":[round(lo_p,10),round(hi_p,10)]
        },
        "t4_vs_t1_dss":{"results_hr":6.27, "caption_hr":6.24, "ci_both":[1.41,27.69]},
        "source_disclosed_prior_publication_counts":[44,123]
    }


print(json.dumps({
    "huang_table1_cases":1126, "huang_table1_records":18, "huang_table2":sums(),
    "leuven": leuven(),
    "tongren_2015_public_aggregate":{
        "total":41, "integer_subtypes":{"intestinal":10,"non_intestinal":12,"salivary_gland_type":19},
        "subtype_sum":10+12+19, "age_scope":"not stated in the abstract"
    }
},indent=2,sort_keys=True))
