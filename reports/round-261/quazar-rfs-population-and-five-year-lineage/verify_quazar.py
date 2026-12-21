"""Check public QUAZAR group counts, endpoint labels, and printed intervals."""
import json
from decimal import Decimal as D
from pathlib import Path

try:
    evidence = INPUT
except NameError:
    evidence = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

p = evidence["printed"]
assert p["randomized"] == p["translated_as_treated"] == [238, 234]
assert p["safety_treated"] == [236, 233]
assert sum(p["randomized"]) == 472 and sum(p["safety_treated"]) == 469
assert [r - s for r, s in zip(p["randomized"], p["safety_treated"])] == [2, 1]
mixed, control = (p[k] for k in ("college_body_with_mixed_label", "college_same_page_control"))
assert mixed["medians"] == control["medians"] == p["trial_RFS"]["medians"]
assert mixed["p"] == control["p"] == p["trial_RFS"]["p_exact_early"]
assert mixed["body_label"] == control["label"] == "RFS" and mixed["parenthetical_label"] == "PFS"
y3, y5 = (p["follow_up"][k] for k in ("year3", "year5"))
assert D(y3["ci"][0]) > 0
assert D(y5["ci"][0]) < 0 < D(y5["ci"][1])
assert p["follow_up"]["median_months"] == "55.5"
print("Randomization 238/234; actual treatment 236/233; difference 2/1.")
print("Same 10.2/4.8 months, labeled RFS and PFS in different page locations.")
print("Published five-year difference +6.3 pp, CI -2.1 to +14.7 pp includes zero.")
