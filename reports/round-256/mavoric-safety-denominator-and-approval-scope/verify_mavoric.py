"""Verify printed arm counts and displayed integer percentages, offline."""
import json
from pathlib import Path

try:
    evidence = INPUT
except NameError:
    evidence = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

author, north = (evidence["printed"][k] for k in ("author", "hospital"))

def integer_pct(k, n):
    return (200 * k + n) // (2 * n)

assert author["randomized"] == north["called_treated"] == [186, 186]
assert [r - w for r, w in zip(author["randomized"], author["pre_treatment_withdrawal"])] == author["safety"]
assert north["pre_treatment_withdrawal_active"] == author["pre_treatment_withdrawal"][0]
assert sum(author["randomized"]) == author["randomized_total"] == 372
assert sum(author["safety"]) == author["safety_total"] == 370
grade = author["grade_3_4_any_cause"]
assert [integer_pct(k, n) for k, n in zip(grade["counts"], author["safety"])] == grade["percent_print"] == north["grade_3_4_percent"]
control_n = author["safety"][1]
events = author["vorinostat_serious_any_cause"]
assert all(integer_pct(r["n"], control_n) == r["percent_print"] == 3 for r in events.values())
assert events["cellulitis"] == events["pulmonary_embolism"] == north["vorinostat_adjacent_each"]
s = north["vorinostat_serious_sepsis"]
assert integer_pct(s["n"], control_n) == 2 and s["percent_print"] == 3
matches = [k for k in range(control_n + 1) if integer_pct(k, control_n) == s["percent_print"]]
assert matches == [5, 6] and events["sepsis"]["n"] == 5
assert author["investigator_assessed_itt_pfs"]["medians_months"] == north["pfs_medians_months"]
assert author["investigator_assessed_itt_pfs"]["hr"] == north["pfs_hr"]
print("Randomized: 186/186 = 372; safety: 184/186 = 370")
for k in (s["n"], *matches):
    print(f"{k}/{control_n} = {100*k/control_n:.6f}% -> {integer_pct(k,control_n)}%")
print(f"Counts compatible with printed 3%: {matches}")
