"""Recompute BELIEF's printed counts and subgroup percentages, offline."""
import json
from pathlib import Path

try:
    evidence = INPUT
except NameError:
    evidence = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

d = evidence["data"]
cn, author, sub = d["china"], d["n_129_enrolled_n_120_evaluable"], d["fda_ircs_by_central_pathology"]

def tenths(k, n):
    return (2000 * k + n) // (2 * n)

assert sum(x["n"] for x in sub.values()) == author["evaluable"] == cn["all_evaluable"] == 120
assert sum(x["r"] for x in sub.values()) == author["responded"] == cn["overall_responders"] == 31
assert tenths(author["responded"], author["evaluable"]) == round(10 * author["orr_percent"])
for k in ("PTCL_NOS", "AITL", "ALK_neg_ALCL"):
    r = sub[k]
    assert tenths(r["r"], r["n"]) == round(10 * r["printed_pct"])
    print(f"{k}: {r['r']}/{r['n']} = {100 * r['r'] / r['n']:.6f}%")
n = sub["ALK_neg_ALCL"]["n"]
choices = [k for k in range(n + 1) if tenths(k, n) == round(10 * cn["orr_percent_assigned_to_alk_negative"])]
assert not choices and cn["orr_percent_assigned_to_alk_negative"] == sub["AITL"]["printed_pct"]
assert d["odac_fda_introduction"]["PROPEL"] == d["odac_sponsor_efficacy_tables"]["PROPEL"] == 109
assert d["odac_fda_introduction"]["BELIEF"] == 109
assert d["odac_sponsor_efficacy_tables"]["BELIEF"] == author["evaluable"] < author["enrolled"] == 129
assert d["dor_versions"]["event_includes_death"] == cn["death_inclusive_dor_months"] == 8.4
print(f"45.5% with ALK-negative n={n}: {choices}")
print("BELIEF: 129 enrolled, 120 evaluable; FDA introduction prints 109.")
