"""Recompute aggregate RADIANT-3 version and citation comparisons offline."""
from decimal import Decimal
import json
from pathlib import Path
try:
    d = INPUT
except NameError:
    d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
v = d["data"]
n = sum(d["subject"]["randomized"])
assert n == v["caca"]["n"] == 410

def month_number(key):
    y,m = (int(x) for x in key.split("-"))
    return 12*y+m

end0 = v["initial_random_months"][1]
end1 = v["jco_results_random_months"][1]
times = month_number(end1)-month_number(end0)
assert times == 58
assert v["jco_abstract_enrolled_months"] == v["jco_results_random_months"]
assert end1 == v["final_os_cutoff"][:7]
assert all(x == end1 for x in v["chinese_media_end_months"].values())
m = v["median_months"]
assert m["author_1132O_os"] == m["final_jco_os"]
assert m["primary_pfs"] == v["caca"]["median_months"]
gap = Decimal(str(m["final_jco_os"][1]))-Decimal(str(m["nci_os"][1]))
assert gap == Decimal("0.4")
assert v["os_p"] > v["os_prespecified_boundary_1132O"]
print("randomized", n, "randomization-to-final-month difference", times)
print("NCI control median reported lower by", gap, "months")
