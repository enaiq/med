"""Check printed aggregate denominators and the scope of the reported holdout."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path


def pct(n, d, digits=1):
    return str((Decimal(n) * 100 / Decimal(d)).quantize(
        Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP))


def calculate(x):
    t, p, m = (x[name] for name in ("counts_table3", "prose_baseline", "nomogram"))
    full, train, holdout = t["column_denominators"]
    assert x["cohort"]["analysis_primary_bone_dlbcl_n"] == full == train + holdout
    rows = list(t["race_categories"].values())
    assert all(row[1] + row[2] == row[0] for row in rows)
    column_sums = [sum(c) for c in zip(*rows)]
    assert column_sums == t["column_denominators"]
    percents = [pct(n, d) for n, d in zip(t["race_categories"]["white"], column_sums)]
    assert percents == t["white_printed_percentage"]
    male = pct(t["male_total"], full)
    assert male == p["male_printed_percentage"]
    assert m["same_registry_random_split_as_stated"]
    assert not m["other_database_validation_as_stated_by_limitations"]
    return {
        "table3_category_column_sums": column_sums,
        "white_counts_by_table3_column": t["race_categories"]["white"],
        "white_percent_rounded_by_table3_column": percents,
        "white_exact_ratio_to_four_percent_decimals": pct(t["race_categories"]["white"][0], full, 4),
        "baseline_prose_white_percent": p["white_printed_percentage"],
        "male_percent_control": male,
        "validation_roles": {
            "training_n": train,
            "holdout_n": holdout,
            "equal_origin_as_stated": m["same_registry_random_split_as_stated"],
            "results_label": m["results_label"],
            "other_database_validation_as_stated_by_limitations": m["other_database_validation_as_stated_by_limitations"],
            "reported_c_index": m["reported_c_index"]
        }
    }


if __name__ == "__main__":
    raw = Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8")
    print(json.dumps(calculate(json.loads(raw)), ensure_ascii=False, indent=2))
