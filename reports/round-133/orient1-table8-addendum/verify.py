#!/usr/bin/env python3
"""Verify the public aggregate distinctions in ORIENT-1."""
from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP
import json

data=json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
row, orient, other = (data[k] for k in ("jho","orient1","unrelated_orient"))
primary, updated = orient["primary"], orient["followup"]
assert row["printed_nct"] == other["nct"] != orient["nct"]
assert orient["disease"] != other["disease"] and orient["trial_drug"] != other["trial_drug"]
assert row["pfs95"] == updated["pfs95"]
lo, hi = row["pfs95"]
assert row["median_pfs"] < lo <= updated["median_pfs"] <= hi
delta=Decimal(str(updated["median_pfs"]))-Decimal(str(row["median_pfs"]))
assert delta==Decimal("10.0")
assert (row["os24"], row["os24_ci"]) == (updated["os24"], updated["os24_ci"])
def rate(n, d):
    return (100*Decimal(n)/Decimal(d)).quantize(Decimal(".1"), rounding=ROUND_HALF_UP)
assert row["trial_n"] == primary["treated"] == orient["actual_n"] == 96
assert rate(primary["responders"],primary["efficacy_fas"])==Decimal(str(row["reported_orr"]))
assert rate(primary["responders"],primary["treated"])==Decimal("77.1")
assert not any(rate(x,96)==Decimal("80.4") for x in range(97))
print(f"ORIENT-1 {orient['nct']}; Table 8 points to {other['nct']}")
print(f"PFS {row['median_pfs']} vs {updated['median_pfs']} months (difference: {delta}), interval {lo}–{hi}")
print(f"ORR {rate(74,92)}% on 92; {rate(74,96)}% on 96")
