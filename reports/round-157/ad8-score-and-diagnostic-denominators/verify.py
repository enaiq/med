#!/usr/bin/env python3
"""Reproduce the AD8 checks from published aggregate tables without network access."""
import json
import math
from fractions import Fraction as F
from pathlib import Path


def display(x):
    return round(float(x), 8)


def box(text):
    v = F(text)
    digits = len(text.partition(".")[2])
    halfstep = F(1, 2 * 10**digits)
    return v - halfstep, v + halfstep


def compatible_count(n, pct):
    lo, hi = box(pct)
    return list(range(max(0, math.ceil(lo * n / 100)),
                      min(n, math.floor(hi * n / 100)) + 1))


def sum_to_hundred_tenths(counts):
    n, target = sum(counts), 1000
    raw = [F(count * target, n) for count in counts]
    units = [math.floor(value) for value in raw]
    order = sorted(range(len(raw)), key=lambda k: (raw[k] - units[k], -k), reverse=True)
    alloc = order[:target-sum(units)]
    for k in alloc:
        units[k] += 1
    return units, alloc


def xie(source):
    counts = source["frequencies_by_score"]
    cut = source["threshold_positive_min"]
    groups = {
        "positive": (range(cut, len(counts)), "high", "high"),
        "negative": (range(cut), "low", "low"),
        "all": (range(len(counts)), "total", "total"),
    }
    out = {}
    units, ceil_indices = sum_to_hundred_tenths(counts)
    assert [F(r, 10) for r in units] == [F(p) for p in source["percent_by_score"]]
    for name, (indexes, key, ikey) in groups.items():
        n = sum(counts[i] for i in indexes)
        totals = sum(counts[i] * i for i in indexes)
        items = source["item_endorsed_" + key]
        match = sum(v in compatible_count(n, p) for v, p in zip(items, source["item_pct_" + ikey]))
        assert match == len(items) == 8
        if name != "all":
            assert n == sum(source["ageband_" + key])
            assert sum(F(units[i], 10) for i in indexes) == F(source["percent_by_group"][key])
        out[name] = {
            "n": n,
            "table2_weighted_sum_of_scores": totals,
            "table4_sum_of_item_endorsements": sum(items),
            "difference_table4_minus_table2": sum(items) - totals,
            "table4_rate_cells_matching": match,
            "percentage_n_from_exact_counts": display(F(100*n, source["total"])),
            "percentage_n_from_the_displayed_score_bins": display(F(sum(units[i] for i in indexes), 10)),
        }
    assert out["all"]["n"] == source["total"]
    assert [a+b for a, b in zip(source["item_endorsed_high"], source["item_endorsed_low"])] == source["item_endorsed_total"]
    assert [out[k]["difference_table4_minus_table2"] for k in ("positive","negative","all")] == [10,-5,5]
    recorded_group_sum = source["table3_ad_or_mci"] + source["table3_pdd_or_vascular_dementia"]
    unknown = source["table3_undiagnosed"]
    assert recorded_group_sum + unknown == out["positive"]["n"]
    return {
        "cross_table": out,
        "rounding_display_control": {
            "amount_percent_by_score": [display(F(n, 10)) for n in units],
            "score_values_rounded_up_from_floor": ceil_indices,
        },
        "retrospective_category_total": recorded_group_sum,
        "retrospective_undiagnosed_fraction_percent": display(F(100*unknown, out["positive"]["n"])),
        "prevalence_comparator_percent": source["national_comparator"]["prevalence_percent"],
    }


def jining(source):
    n = source["total"]
    [p] = compatible_count(n, source["observed_positive_percent"])
    q = n-p
    s, t = source["model_sens"], source["model_spec"]
    p_rows = [(i, compatible_count(i, s)) for i in range(p, 0, -1)]
    q_rows = [(i, compatible_count(i, t)) for i in range(q, 0, -1)]
    p_best, tp = next((i, k) for i,k in p_rows if k)
    q_best, tn = next((i, k) for i,k in q_rows if k)
    assert (p,q,p_best,q_best) == (375,377,374,375)
    assert not p_rows[0][1] and not q_rows[0][1]
    assert tp == [339] and tn == [235]
    neighbors = {}
    for key, n_side, pub in (("sensitivity", p, s),("specificity", q, t)):
        k = math.floor(n_side*F(pub)/100)
        neighbors[key] = [(i, display(F(100*i, n_side))) for i in (k, k+1)]
    return {
        "positive_full": p,
        "negative_full": q,
        "full_sensitivity_numerators": p_rows[0][1],
        "full_specificity_numerators": q_rows[0][1],
        "neighboring_percentages": neighbors,
        "largest_compatible_subset": {
            "positive": p_best, "negative": q_best,
            "sensitivity_numerators": tp, "specificity_numerators": tn,
            "minimum_reduction_from_advertised_full_n": n-p_best-q_best,
        },
    }


def validation(rows):
    out=[]
    for r in rows:
        nr, nc = r["case_n"], r["reference_negative_n"]
        p, n = compatible_count(nr, r["sens"]), compatible_count(nc, r["spec"])
        assert len(p) == len(n) == 1
        out.append({"source":r["source"],"contrast":r["contrast"],"sensitivity":[p[0],nr],"specificity":[n[0],nc]})
    assert [r["sensitivity"][0] for r in out] == [155,122,70]
    assert [r["specificity"][0] for r in out] == [57,89,89]
    return out


def main():
    source = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
    print(json.dumps({
        "xie2014":xie(source["xie2014"]),
        "jining2026":jining(source["jining2026"]),
        "independent_threshold_reconstructions":validation(source["independent_roc"]),
    },ensure_ascii=False,indent=2))


if __name__ == "__main__":
    main()
