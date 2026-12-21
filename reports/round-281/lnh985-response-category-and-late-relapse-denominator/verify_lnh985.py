"""Check LNH-98.5 publication links, count closure, and displays."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

s, t, c = (e[key] for key in ("sources", "trial", "calculated"))
cn, ten = (s[key] for key in ("cn", "ten"))
assert cn["reference_20"]["doi"] == s["five"]["doi"]
assert cn["reference_21"]["doi"] == ten["doi"]
assert cn["printed_orr_A_percent"] == ten["cr_plus_cru_percent_AB"][0]
assert ten["cr_plus_cru_percent_AB"] == [75, 63]
assert ten["pooled_pr_and_sd_percent_AB"] == [8, 6]
assert cn["same_sentence_control_ten_year_percent_A"] == ten["ten_year_percent_A"]
assert t["randomized_AB"] == s["conference"]["randomized_AB"] == [202, 197]
assert sum(t["randomized_AB"]) == t["randomized_total"] == 399
v = ten["progressions_by_time"]
assert sum(v.values()) == sum(ten["progressed_AB"]) == ten["all_progressed"] == 204
p = Decimal(100 * v["after_5_years"]) / Decimal(ten["all_progressed"])
assert p.quantize(Decimal(".01"), rounding=ROUND_HALF_UP) == Decimal(str(c["late_among_all_progressions_percent_2dp"]))
assert int(p.quantize(Decimal(1), rounding=ROUND_HALF_UP)) == c["late_among_all_progressions_percent_rounded_int"] == ten["late_rounded_percent"] == 7
print("CR+CRu: 75 / 63 percent; PR and SD pooled separately")
print("progressions: 178 + 12 + 14 = 204; late subset: 14/204 = 6.86% (7% integer)")
print("randomized: 202 + 197 = 399")
