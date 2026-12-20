#!/usr/bin/env python3
"""Recompute documented public aggregate checks; no access to individual records."""
import json
from datetime import date
from decimal import Decimal
from pathlib import Path

data = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
b = data["bolt"]

def rounded_pct(k, n):
    """Percent with one decimal, round-half-up, exact integer arithmetic."""
    return Decimal((2000 * k + n) // (2 * n)) / 10

def solve(n, printed):
    return [k for k in range(n + 1) if rounded_pct(k, n) == Decimal(str(printed))]

def all_categories(c):
    return sum(c[k] for k in ("cr", "pr", "sd", "pd", "unknown"))

local, meta = (b["central_outcomes"][a] for a in ("local", "metastatic"))
ln, mn = (b["native_for_tables"][a] for a in ("local", "metastatic"))
assert tuple(map(sum, (ln, mn))) == tuple(b["chinese_guide_401"]["reported_at_200mg"])
assert sum(ln + mn) == b["randomized_design"]["total"] == 230
assert (ln[0] + mn[0], ln[1] + mn[1]) == (79, 151)
assert b["native_for_tables"]["actual_received_800"] == 150
assert b["nhsa_company_form"]["reported_200mg_local_n"] == ln[0]
for arm, nt in zip((local, meta), (ln[0], mn[0])):
    assert all_categories(arm) == arm["n"] == nt
rates = b["chinese_guide_401"]["reported_rates_percent"]
checks = (
    ("laBCC ORR", sum(ln), local["n"], local["cr"]+local["pr"], rates["local_orr"], []),
    ("mBCC ORR", sum(mn), meta["n"], meta["cr"]+meta["pr"], rates["metastatic_orr"], []),
    ("laBCC CR", sum(ln), local["n"], local["cr"], rates["local_cr"], []),
    ("mBCC CR", sum(mn), meta["n"], meta["cr"], rates["metastatic_cr"], [0]),
)
for name, printed_n, true_n, k, p, wanted in checks:
    assert rounded_pct(k, true_n) == Decimal(str(p))
    cand = solve(printed_n, p)
    assert cand == wanted
    print(f"{name}: {k}/{true_n}={rounded_pct(k,true_n):.1f}%; printed n={printed_n}: {cand}")

alt = b["alternative_rule"]
n = alt["local_n"]
assert all_categories(alt) == n == local["n"]
assert alt["orr"] == alt["cr"] + alt["pr"] == 40
assert [rounded_pct(alt[k], n) for k in ("orr", "cr")] == [Decimal("60.6"), Decimal("21.2")]
ie = b["listed_mix_2021"]
assert (ie["orr"], ie["cr"], ie["month"]) == (56.1, 21.2, 30)
hybrid = (local["cr"] + local["pr"]) - alt["cr"]
assert (hybrid, local["pr"], alt["pr"]) == (23, 34, 26)
print(f"42-month calibration: original PR=34 or 26, mixed implied PR={hybrid}; CR shift={(alt['cr']-local['cr'])/n*100:.6f} pp")

f = b["sensitivity_2021_baseline"]
assert sum(f[k][0] for k in ("printed_aggressive", "printed_nonaggressive")) == f["local_n"] == n
assert f["with_mbstudy_200_n"] == ln[0] + mn[0]
for k in ("printed_aggressive", "printed_nonaggressive"):
    count, p = f[k]
    assert rounded_pct(count, f["with_mbstudy_200_n"]) == Decimal(str(p))
    print(f"{k}: {count}/79 = {p}%; {count}/{n} = {rounded_pct(count,n):.1f}%")
for name, arm in (("laBCC", local), ("mBCC", meta)):
    print(f"{name} BOR: PD={rounded_pct(arm['pd'],arm['n']):.1f}%, PD + unknown={rounded_pct(arm['pd']+arm['unknown'],arm['n']):.1f}%")
e = b["erivance_early_central"]
assert (rounded_pct(e["local_pd"], e["local_n"]), rounded_pct(e["metastatic_pd"], e["metastatic_n"])) == (Decimal("12.7"), Decimal("3.0"))

c = data["cemi"]
days = (date.fromisoformat(c["fda_bcc_initial_date"]) - date.fromisoformat(c["original_us_cSCC_date"])).days
assert days == 865
q = c["lancet_2021_local"]
assert q["cr"] + q["pr"] == q["orr"] == q["confirmed_before_original_cutoff"] + q["confirmed_after_original_cutoff"] == 26
assert q["confirmed_before_original_cutoff"] == c["fda_2021_label"]["local_orr_n"] == 24
keys = ("orr", "grade3to4_teae_any_cause", "serious_teae_any_cause", "serious_teae_treatment_related")
assert [rounded_pct(q[k],q["n"]) for k in keys] == list(map(Decimal, ("31.0", "47.6", "34.5", "10.7")))
print(f"FDA cSCC-to-BCC first approval gap: {days} days")
for k in keys:
    print(f"Study 1620 laBCC {k}: {q[k]}/{q['n']} = {rounded_pct(q[k],q['n']):.1f}%")
fm = c["ann_oncol_metastatic"]
assert fm["cr"] + fm["pr"] == fm["orr"] == 12 and fm["n"] == c["fda_2023_label"]["metastatic_n"] == 54
for k in ("fda_2021_label", "fda_2023_label"):
    print(f"{k}: local {c[k]['local_orr_n']}/{c[k]['local_n']}, metastatic {c[k]['metastatic_orr_n']}/{c[k]['metastatic_n']}")
print(f"Annals of Oncology metastatic: {fm['orr']}/{fm['n']} = {rounded_pct(fm['orr'],fm['n']):.1f}%")
