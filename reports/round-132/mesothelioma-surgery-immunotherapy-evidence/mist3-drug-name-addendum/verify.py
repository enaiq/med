#!/usr/bin/env python3
"""Offline arithmetic for the published MiST-3 aggregate measures."""
import json
from pathlib import Path

data = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
d = data["dcr"]
actual = [round(100 * k / d["asco_n"], 1) for k in d["asco_events"]]
assert actual == d["cjl_percent"] == [46.2, 38.5]
matches = [
    arm for arm, size, nums in zip(d["registered_arm_labels"], d["registered_arm_n"], d["registered_arm_events"])
    if (size, nums) == (d["asco_n"], d["asco_events"])
]
assert matches == ["MiST-3"]
print("MiST-3 controls at 12 / 24 weeks:", d["asco_events"], "over", d["asco_n"], "=", actual)
print("Registry groups with both counts and denominator:", matches)
