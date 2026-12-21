"""R236: check published four-cell labels, quartiles, and citation roles."""
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import json


def half_up(x, scale):
    y = x * scale + F(1, 2)
    return y.numerator // y.denominator


def canonical_rates(row, ordering):
    tp, fp, fn, tn = [row[i] for i in ordering]
    return F(tp, tp + fn), F(tn, tn + fp)


def valid(row, ordering, ref, displayed):
    tp, fp, fn, tn = [row[i] for i in ordering]
    if [tp + fn, tn + fp] != ref:
        return False
    return [half_up(r, 1000) for r in canonical_rates(row, ordering)] == displayed


def audit(d):
    primary = d["ruijin"]
    assert primary["age_range"][0] >= 18
    assert primary["pathology_counts"] == {"G1":20, "G2":8, "G3_NEC":8}
    assert sum(primary["pathology_counts"].values()) == 36
    tasks = primary["tasks"]
    orderings = list(permutations(range(4)))
    seen = []
    checks = {}
    for name, task in tasks.items():
        ref = task["reference"]
        checks[name] = []
        for label, auc, se, sp, row in task["rows"]:
            assert sum(row) == sum(ref)
            candidates = [p for p in orderings if valid(row, p, ref, [se, sp])]
            seen.append(set(candidates))
            swapped = [row[i] for i in (0, 2, 1, 3)]
            assert swapped[0] + swapped[3] == row[0] + row[3]
            checks[name].append({
                "label": label, "printed_auc": float(F(auc, 1000)),
                "published_rates": [float(F(se, 1000)), float(F(sp, 1000))],
                "printed_order_row": row,
                "reference_if_printed_header_literal": [row[0] + row[2], row[1] + row[3]],
                "Se_Sp_if_printed_header_literal": [float(y) for y in canonical_rates(row, (0, 1, 2, 3))],
                "swapped_middle_columns_row": swapped,
                "matched_reference": ref,
                "rebuilt_rates": [float(y) for y in canonical_rates(row, (0, 2, 1, 3))],
                "correct_calls": row[0] + row[3],
            })

    common = set.intersection(*seen)
    assert common == {(0, 2, 1, 3)}
    assert len(seen) == 9
    assert all((0, 1, 2, 3) not in x for x in seen)
    assert checks["G1_vs_G2"][0]["label"] == "G"
    q = primary["ratio_quantiles_x100"]
    orderly = {k: lower <= med <= upper for k, (med, lower, upper) in q.items()}
    assert [k for k,v in orderly.items() if not v] == ["G2"]
    med, lower, upper = q["G2"]
    assert lower - med == 921 and lower - upper == 690

    upstream = {label: [auc, se, sp] for label, auc, se, sp, _ in tasks["G1_vs_G2"]["rows"]}
    delta_rj = [r - g for r, g in zip(upstream["ratio"], upstream["G"])]
    assert delta_rj == [10, 0, 50]
    west = d["west_china"]
    assert west["ref_no"] == 18 and west["cites"] == primary["source"]
    metrics = west["table3"]
    counts = {}
    for term, o in metrics.items():
        neg, pos = o["G1_G2_table2_lesions"]
        t = [i for i in range(pos + 1) if half_up(F(i, pos), 100) == o["se_x100"]]
        k = [i for i in range(neg + 1) if half_up(F(i, neg), 100) == o["sp_x100"]]
        counts[term] = {"positive_and_negative": [pos, neg], "literal_rate_candidate_counts":[t,k]}
    assert counts["G"]["literal_rate_candidate_counts"] == [[14],[12]]
    assert counts["ratio"]["literal_rate_candidate_counts"] == [[7],[7]]
    assert half_up(F(*west["visual_table4_ppv_fraction"]), 100) == 89
    delta_west = [metrics["ratio"][k] - metrics["G"][k]
                  for k in ("auc_x100", "se_x100", "sp_x100")]
    assert delta_west == [-6, -7, -2]
    return {
        "count_order":d["count_order"],
        "binary_tasks":checks,
        "common_valid_permutations_of_24": [list(v) for v in sorted(common)],
        "matched_numeric_rows":len(seen), "matched_sensitivity_specificity_cells":2 * len(seen),
        "ratio_quantile_order_ok":orderly,
        "G2_printed_q25_minus_median":float(F(lower-med,100)),
        "G2_printed_q25_minus_q75":float(F(lower-upper,100)),
        "citation_literal_auc_Se_Sp_differences_ruijin": [float(F(i,1000)) for i in delta_rj],
        "citation_literal_auc_Se_Sp_differences_west_mixed_age_different_record_sets": [
             float(F(i,100)) for i in delta_west],
        "west_mixed_age_distinct_record_set_denominator_checks":counts
    }


if __name__ == "__main__":
    inputs = Path(__file__).with_name("aggregate-inputs.json")
    print(json.dumps(audit(json.loads(inputs.read_text(encoding="utf-8"))),
                     sort_keys=True, indent=2, ensure_ascii=False))
