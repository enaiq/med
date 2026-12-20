#!/usr/bin/env python3
"""Audit calculations from public trial aggregates, standard library only."""
from datetime import date
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import json

D = lambda x: Decimal(str(x))
def pct(n, d):
    return D(100) * D(n) / D(d)

def digits(value, p=1):
    return value.quantize(Decimal(1).scaleb(-p), rounding=ROUND_HALF_UP)

data = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
k = data["pembro"]
a, b, c = k["analyses"]
assert (date.fromisoformat(k["fda_actions"][1]["signed"]) -
        date.fromisoformat(k["fda_actions"][0]["signed"])).days == 372
assert (date.fromisoformat(data["sources"]["guideline"]["received"]) -
        date.fromisoformat(k["fda_actions"][0]["signed"])).days == 158
assert a["rm"][0] == a["rm_first_line"][0] + a["rm_later_line"][0]
assert b["rm"][0] == b["rm_first_line"][0] + b["rm_later_line"][0]
assert a["rm"][1] == a["rm_first_line"][1] + a["rm_later_line"][1] == 105
assert k["jho_table"]["n"] == b["la"][1] == k["fda_actions"][1]["n"] != k["fda_actions"][0]["n"]
assert k["jho_table"]["fda_date"] == k["fda_actions"][0]["signed"]
assert digits(pct(*a["rm"])) == D("34.3")
assert digits(pct(*b["rm"])) == D("35.2")
assert digits(pct(*b["la"])) == D("50.0")
assert digits(pct(*a["rm_first_line"])) == D("50.0")
assert digits(pct(*a["rm_later_line"])) == D("31.9")
assert digits(pct(b["rm"][0] + b["la"][0], b["rm"][1] + b["la"][1])) == D("40.3")
assert digits(pct(*k["immune_analysis"]["rm"])) == D("40.0")
assert digits(pct(*c["la"])) == D("51.9")
print("KEYNOTE-629 R/M first, R/M second, LA second, LA later:",
      *[str(digits(pct(*x))) + "%" for x in (a["rm"], b["rm"], b["la"], c["la"])])

e = data["cemi"]
g = e["original_groups_1_to_3"]
assert [sum(r[key] for r in g) for key in ("r", "n")] == e["jaad"]["groups_1_to_3"]
assert sum(r["n"] for r in g if r["regimen"] == "weight-based") == 137
assert sum(r["n"] for r in g if r["regimen"] == "fixed") == 56
assert digits(pct(*e["jaad"]["groups_1_to_3"])) == digits(
    pct(e["fda_initial_pool"]["responders"], e["fda_initial_pool"]["n"])) == D("47.2")
assert e["fda_initial_pool"]["orr_ci"] != e["jho_table"]["orr_ci"]
assert digits(pct(*e["jaad"]["group_6"])) == D("44.8")
assert digits(pct(*e["registry"]["primary_orr_group6"])) == D("47.3")
assert sum(e["registry"]["groups_n"]) == 432
assert e["jaad"]["groups_1_to_3"][1] + e["jaad"]["group_6"][1] == 358
print(f"EMPOWER identical displayed ORR: 51/108 and 91/193; fixed-dose fraction {pct(56,193):.2f}%")

p = data["cpost"]
t, c = map(D, p["dfs_24m"])
assert sum(p["randomized"]) == 415
absolute = t - c
relative = pct(t - c, c)
risk_relative_reduction = pct(t - c, D(100) - c)
hazard_relative_reduction = (D(1) - D(p["hr"])) * D(100)
s = D("0.05")
round_bound = (pct((t - s)-(c + s), c+s), pct((t+s)-(c-s), c-s))
implied_rate = c * (D(1)+D(p["ioncol_dfs_rate_relative_increase_pct"])/D(100))
assert absolute == D("23.0")
assert digits(relative, 2) == D("35.88")
assert digits(risk_relative_reduction, 2) == D("64.07")
assert hazard_relative_reduction == D(68) and implied_rate == D("107.688")
assert round_bound[0] <= relative <= round_bound[1] < hazard_relative_reduction
print(f"C-POST: {absolute} pp, +{relative:.2f}% relative, "
      f"rounding {round_bound[0]:.2f}–{round_bound[1]:.2f}%, "
      f"fixed-time event risk reduction {risk_relative_reduction:.2f}%, "
      f"HR complement {hazard_relative_reduction:.0f}%")
