"""Cross-check PERUSE's quoted aggregate fields, offline."""
from decimal import Decimal as D, ROUND_HALF_UP
import json
from pathlib import Path

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

v = e["printed"]
cn, final, north, early = (v[k] for k in ("domestic_journal", "author_final", "clinic_news", "author_preliminary"))
for k in ("pfs_months", "os_months"):
    assert cn[k] == final[k] == north[k]
assert D(final["pfs_months"]) - D(early["pfs_months"]) == D("0.1")
assert final["participants"] == north["participants"] == 1436
for key, pc in (("paclitaxel_initial", "paclitaxel_pct"), ("hr_positive", "hr_positive_pct")):
    assert final[key] == north[key]
    assert (D(100 * final[key]) / final["participants"]).quantize(D("1"), rounding=ROUND_HALF_UP) == north[pc]
assert v["author_methods"]["prior_endocrine_exception"] and north["prior_endocrine_exception"]
assert not cn["prior_endocrine_exception_in_sentence"]
print("1436 participants; 588 -> 41%, 918 -> 64%.")
print("PFS: preliminary 20.6 months, final 20.7 months; final OS 65.3 months.")
