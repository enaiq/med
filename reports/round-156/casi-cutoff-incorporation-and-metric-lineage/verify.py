#!/usr/bin/env python3
"""Recompute diagnostics from published aggregates only; Python 3 standard library."""
import json
import math
from fractions import Fraction as F
from pathlib import Path


def rnd(value):
    return round(float(value), 8)


def closed(text):
    point = F(text)
    places = len(text.partition(".")[2])
    half = F(1, 2 * 10**places)
    return (point - half, point + half)


def match(low_a, high_a, low_b, high_b):
    lo, hi = max(low_a, low_b), min(high_a, high_b)
    return "disjoint" if lo > hi else "touching" if lo == hi else "interior"


def cox(rows):
    for row in rows:
        b_lo, b_hi = closed(row["b"])
        h_lo, h_hi = closed(row["hr"])
        e_lo, e_hi = math.exp(b_lo), math.exp(b_hi)
        yield {
            "key": row["key"],
            "exp_point": rnd(math.exp(float(row["b"]))),
            "exp_b_rounding_range": [rnd(e_lo), rnd(e_hi)],
            "printed_hr_rounding_range": [rnd(h_lo), rnd(h_hi)],
            "closed_intersection": match(e_lo, e_hi, h_lo, h_hi),
        }


def roc(rows, gates):
    # With the same score and literal shared gate, every MCI score is
    # strictly below every CU score; thus each case-control comparison wins.
    for row in rows:
        g_lo, g_hi = row["published_split"]
        assert g_hi == g_lo + 1
        options = {key: gates[key] for key in row["same_score_gate_options"]}
        for highest_mci_val, lowest_cu_val in options.values():
            assert lowest_cu_val == highest_mci_val + 1 and g_lo > highest_mci_val
        a_lo, a_hi = closed(row["auc"])
        s_lo, s_hi = closed(row["sensitivity"])
        a, s, sp = (F(row[k]) for k in ("auc", "sensitivity", "specificity"))
        # Generic ROC pair-count bounds at one working point, without any gate:
        # a positive screened case outranks a negative screened control, and
        # a negative screened case is outranked by a positive screened control.
        lo, hi = s * sp, 1 - (1 - s) * (1 - sp)
        yield {
            "key": row["key"],
            "same_score_literal_gate_options": options,
            "same_score_literal_gate_implied_auc": 1,
            "same_score_literal_gate_implied_sensitivity": 1,
            "printed_auc_rounding_range": [rnd(a_lo), rnd(a_hi)],
            "printed_sensitivity_rounding_range": [rnd(s_lo), rnd(s_hi)],
            "operating_point_alone_generic_auc_range_at_printed_points": [rnd(lo), rnd(hi)],
            "operating_point_alone_contains_printed_auc": lo <= a <= hi,
            "mci_cases_above_published_cutoff_lower_bound_conditional": rnd(1 - s_hi),
        }


def mdc(rows):
    for row in rows:
        max_score = row["max"]
        m_lo, m_hi = closed(row["mdc"])
        p_lo, p_hi = closed(row["percent"])
        law_lo, law_hi = 100 * m_lo / max_score, 100 * m_hi / max_score
        d_lo, d_hi = 100 * m_lo / p_hi, 100 * m_hi / p_lo
        yield {
            "key": row["key"],
            "range_of_theoretical_max_rate_percent": [rnd(law_lo), rnd(law_hi)],
            "range_of_printed_percent": [rnd(p_lo), rnd(p_hi)],
            "closed_intersection": match(law_lo, law_hi, p_lo, p_hi),
            "implied_normalizer_range": [rnd(d_lo), rnd(d_hi)],
            "compatible_integer_normalizers": list(range(math.ceil(d_lo), math.floor(d_hi) + 1)),
        }


def main():
    data = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
    cox_rows = list(cox(data["cox"]["rows"]))
    roc_rows = list(roc(data["roc"]["rows"], data["roc"]["same_score_gate"]))
    mdc_rows = list(mdc(data["mdc"]["rows"]))
    sample = data["domestic"]["lin2002_sample"]
    assert sample["dementia"] + sample["normal"] == sample["total"]
    assert sum(row["max"] for row in data["mdc"]["rows"][1:]) == data["mdc"]["rows"][0]["max"]
    assert [row["key"] for row in cox_rows if row["closed_intersection"] == "disjoint"] == [
        "DAT_short_term_memory", "DAT_mental_manipulation"
    ]
    assert [row["key"] for row in mdc_rows if row["closed_intersection"] == "disjoint"] == [
        "total", "long_term_memory", "short_term_memory"
    ]
    assert [row["key"] for row in mdc_rows if row["closed_intersection"] == "touching"] == [
        "abstraction_judgment"
    ]
    assert all(row["operating_point_alone_contains_printed_auc"] for row in roc_rows)
    assert all(row["printed_auc_rounding_range"][1] < 1 and row["printed_sensitivity_rounding_range"][1] < 1
               for row in roc_rows)
    print(json.dumps({"cox": cox_rows, "roc": roc_rows, "mdc": mdc_rows}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
