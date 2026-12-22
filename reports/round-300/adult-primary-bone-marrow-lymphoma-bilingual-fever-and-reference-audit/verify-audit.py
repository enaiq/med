"""Verify one bilingual aggregate and one published citation with primary records."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path


def pct(n, d):
    return str((Decimal(n) * 100 / Decimal(d)).quantize(
        Decimal("0.1"), rounding=ROUND_HALF_UP))


def calculate(x):
    g = x["gansu"]
    n = g["published_n"]
    assert g["english_fever"] == "all"
    assert g["both_blood_routine_abnormal"] == "all"
    assert sum(g["histology_counts"].values()) == sum(g["sex_counts"]) == n
    cn = g["chinese_fever_n"]
    ref = x["jinling"]["reference_44"]
    r, s = [x["official_records"][k] for k in ("result", "design")]
    keys = ["journal", "year", "volume", "issue", "pages"]
    assert all(ref[k] == r[k] for k in keys)
    assert ref["printed_doi"].casefold() == s["doi"].casefold()
    assert ref["printed_doi"].casefold() != r["doi"].casefold()
    return {
        "gansu_bilingual_fever": {
            "chinese": [cn, n, pct(cn, n)],
            "english_all": [n, n, pct(n, n)],
            "display_percentage_point_gap": pct(n - cn, n),
            "blood_routine_abnormal_both_count": n,
            "histology_counts_sum": sum(g["histology_counts"].values()),
            "sex_counts_sum": sum(g["sex_counts"])
        },
        "jinling_reference_44": {
            "publication_metadata_matches_result": {k: r[k] for k in keys},
            "official_result_doi": r["doi"],
            "printed_doi_matches_design": s["doi"],
            "printed_doi_design_venue_and_year": [s["journal"], s["year"]]
        }
    }


if __name__ == "__main__":
    data = Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8")
    print(json.dumps(calculate(json.loads(data)), ensure_ascii=False, indent=2))
