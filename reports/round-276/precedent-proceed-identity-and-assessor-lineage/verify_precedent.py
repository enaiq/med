from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

m = e["materials"]
a, b, r, d = (m[k] for k in ["phase2", "phase3", "registry", "ema"])
assert a["id"] == r["id"] != b["id"]
assert a["name"] == m["frontiers"]["printed_stopped_trial"] == m["springer"]["printed_stopped_trial"]
assert b["id"] == m["springer"]["printed_id"] and b["name"] != a["name"]
assert (a["phase"], b["phase"]) == (2, 3)
v, w = r["as_submitted"]
assert v["date"] < w["date"] and v["primary_endpoint"] == w["primary_endpoint"]
assert v["evaluator"] != w["evaluator"] == d["pfs_evaluator_in_main_analysis"]
assert sum(d["randomized"]) == 162 and sum(d["primary_measurable_mitt"]) == 149
assert [x - y for x, y in zip(d["randomized"], d["primary_measurable_mitt"])] == [9, 4]
main, extra = d["primary_unadjusted"], d["sensitivity_including_non_measurable"]
assert Decimal(str(main["hr"])).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP) == Decimal(str(a["pfs_reported_hr"]))
print(f"{a['name']} {a['phase']} {a['id']}; {b['name']} {b['phase']} {b['id']}.")
print(f"Randomized {d['randomized']}; primary measurable mITT {d['primary_measurable_mitt']}.")
print(f"EMA main HR={main['hr']} p={main['p']}; sensitivity HR={extra['hr']} p={extra['p']}.")
