#!/usr/bin/env python3
"""Audit three printed fields using only published aggregate input."""
import json
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
table = {row["id"]: row for row in d["table1"]}
a, b, t = [table[k] for k in ("younger", "older", "overall")]
analysis_n = d["sample"]["screened"] - sum(d["sample"]["exclusions_printed"])
assert a["n"] + b["n"] == t["n"] == analysis_n == 137
assert a["alive"] + b["alive"] == t["alive"] == 103
assert d["sample"]["adult_age_years"][0] == 18
q2 = lambda v: v.quantize(D("0.01"), rounding=ROUND_HALF_UP)
rows = {}
for name, row in table.items():
    rate = D(row["alive"]) / D(row["n"]) * 100
    printed = D(row["printed_percentage"])
    rows[name] = {"published": str(printed), "recalculated_6_places": str(rate.quantize(D("0.000001"))),
                  "nearest_two_decimals": str(q2(rate)), "matches": q2(rate) == printed}
assert [rows[name]["matches"] for name in ("younger", "older", "overall")] == [False, True, True]
methods = d["variable_inclusion"]
assert methods["method_caption_text_operator"] == methods["results_text_operator"] == "AND"
assert methods["method_main_text_operator"] == "OR"
logic = []
for cox, importance in [(False, False), (False, True), (True, False), (True, True)]:
    logic.append({"cox_criterion_met": cox, "importance_criterion_met": importance,
                  "either_rule_selects": cox or importance, "both_rule_selects": cox and importance})
ml = d["model_report"]
delta = D(ml["FLAMB"]["concordance"]) - D(ml["IPI"]["concordance"])
assert delta == D("0.016")
print(json.dumps({"analysis_n":analysis_n, "table1_same_column":rows, "inclusion_logic":logic,
                  "published_model_values":ml, "concordance_absolute_difference":str(delta),
                  "logrank_role":"Separate within-model survival group comparison; not a direct two-concordance difference test."}, ensure_ascii=False, indent=2))
