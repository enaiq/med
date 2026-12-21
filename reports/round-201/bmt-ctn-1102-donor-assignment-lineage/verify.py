"""Repeat the public cohort label and arithmetic checks for BMT CTN 1102."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
D = Decimal
q = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
o, b, n, cn = (q[k] for k in ("jco","beijing","nmdp","du_chen"))

def gap(rate):
    return str(D(rate[0]) - D(rate[1]))

def whole(rate):
    return int(D(rate).quantize(D("1"), rounding=ROUND_HALF_UP))

assert sum(o["arms_by_donor_availability"]) == o["population"] == 384
assert o["ITT"]["OS_3y_percent"] == b["primary_os_percent"] == n["lead_os_percent"] == n["results_os_percent"] == cn["ITT_OS_3y_percent"]
assert n["lead_labels"] != n["results_labels"]
assert o["as_treated"]["OS_3y_percent"] != o["ITT"]["OS_3y_percent"]
assert gap(o["ITT"]["OS_3y_percent"]) == o["ITT"]["OS_difference_pp"] == b["primary_os_difference_pp"]
assert gap(o["ITT"]["LFS_3y_percent"]) == o["ITT"]["LFS_difference_pp"]
assert list(map(whole, o["ITT"]["OS_3y_percent"])) == b["primary_round_percent"]
assert gap(cn["as_treated_OS_3y_percent"]) == b["later_same_page_as_treated_difference_pp"]["OS"]
assert cn["as_treated_LFS_3y_percent"] == o["as_treated"]["LFS_3y_percent"]
assert gap(o["as_treated"]["LFS_3y_percent"]) == b["later_same_page_as_treated_difference_pp"]["LFS"]
assert D(o["as_treated"]["OS_3y_percent"][1]) - D(cn["as_treated_OS_3y_percent"][1]) == D("0.4")

out = {
  "assigned_total":sum(o["arms_by_donor_availability"]),
  "identical_OS_3y_by_assigned_arm_pair":o["ITT"]["OS_3y_percent"],
  "ITT_OS_gap_pp":gap(o["ITT"]["OS_3y_percent"]),
  "ITT_LFS_gap_pp":gap(o["ITT"]["LFS_3y_percent"]),
  "as_treated_jco_OS_gap_pp":gap(o["as_treated"]["OS_3y_percent"]),
  "as_treated_du_chen_OS_gap_pp":gap(cn["as_treated_OS_3y_percent"]),
  "as_treated_common_LFS_gap_pp":gap(cn["as_treated_LFS_3y_percent"]),
  "as_treated_control_jco_minus_du_chen_pp":"0.4",
  "Beijing_summary_whole_values":list(map(whole,o["ITT"]["OS_3y_percent"])),
  "du_chen_reference_25":cn["direct_reference_doi"]
}
print(json.dumps(out, ensure_ascii=False, indent=2, sort_keys=True))
