"""Reconcile the published adult MILES aggregate counts (standard library)."""
import json
from pathlib import Path

data = INPUT if "INPUT" in globals() else json.loads(
    Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")
)
s = data["source_values"]
a = s["group_analyses"]
excluded_after = sum(s["after_randomization_exclusions"].values())
analyzed = sum(g["n"] for g in a)
min_age, max_age = min(g["range"][0] for g in a), max(g["range"][1] for g in a)
under_age = sum(g["explicitly_below_70"] for g in a)
eligible_upper = analyzed - under_age
assert s["assessed"] - s["randomized"] == 52
assert excluded_after == 9
assert analyzed == s["randomized"] - excluded_after == s["author_label_itt_available"] == 698
assert [min_age, max_age] == s["overall_age"]["range"] == [63, 86]
assert under_age == 4 and eligible_upper == 694
assert all((g["range"][0] < s["eligibility_minimum_years_inclusive"]) ==
           (g["explicitly_below_70"] > 0) for g in a)
assert data["sources"]["cn_2011"]["claim_count"] == data["sources"]["cn_2022"]["claim_count"] == analyzed
print(f"Assessed {s['assessed']}; randomized {s['randomized']}; "
      f"excluded after randomization {excluded_after}; author-labelled ITT {analyzed}.")
print(f"Age range {min_age}-{max_age}; at least {under_age} aged <70; at most {eligible_upper} aged >=70.")
