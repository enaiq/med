"""Cross-check printed NEJ009 fields, without reconstructing trial analyses."""
from decimal import Decimal
import json
from pathlib import Path

try:
    evidence = INPUT
except NameError:
    evidence = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

assert sum(evidence["trial"]["randomized"]) == 345
p = evidence["printed"]
a, r, d, s = (p[k] for k in ("source_abstract", "source_results", "downstream", "source_testing"))
assert a["pfs_median_months"] == d["pfs_median_months"] == ["20.9", "11.9"]
assert r["pfs_median_months"] == ["20.9", "11.2"]
diff = Decimal(a["pfs_median_months"][1]) - Decimal(r["pfs_median_months"][1])
assert diff == Decimal("0.7")
assert a["pfs_p"] == r["pfs_p"] == {"op": "<", "value": "0.001"}
assert d["pfs_p"] == {"op": "=", "value": "0.001"}
assert d["orr_percent"] == a["orr_percent"] and d["orr_p"] == a["orr_p"]
assert d["os_median_months"] == a["os_median_months"]
assert d["os_hr"] == a["os_hr"] and d["os_p"] == a["os_nominal_p"]
assert s["prespecified_sequence"] == ["PFS", "PFS2", "OS"]
assert s["preplanned_pfs2_p"] == "0.092" and not s["os_formally_reached"]
print(f"Control PFS median: {a['pfs_median_months'][1]} vs {r['pfs_median_months'][1]} months; difference {diff}")
print("PFS: author P<0.001 (twice), downstream P=0.001")
print("Preplanned PFS2 P=0.092; OS nominal P=0.021, exploratory")
