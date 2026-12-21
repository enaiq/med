#!/usr/bin/env python3
"""Arithmetic checks of public arm-level ECHELON-2 baseline entries."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
bt = e["baseline"]
rows = bt["rows"]
den = bt["arms_randomized"] + [sum(bt["arms_randomized"])]
assert den == [226, 226, 452]

def pct(count, total, places=4):
    return (Decimal(100 * count) / Decimal(total)).quantize(
        Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP)

for k, (a, b, total) in rows.items():
    assert a + b == total, k
    print(k, [a, b, total], [str(pct(v, n)) for v, n in zip((a, b, total), den)])

for i, n in enumerate(den):
    assert rows["alk_positive_salcl"][i] + rows["alk_negative_salcl"][i] == rows["salcl"][i]
    assert sum(rows[k][i] for k in ("salcl", "ptcl_nos", "aitl", "atll", "eatl")) == n

c = bt["china_comment_written"]
assert c["listed_sALCL_parts"] == [rows["alk_positive_salcl"][0], rows["alk_negative_salcl"][0]]
assert c["ptcl_nos_count"] == rows["ptcl_nos"][2]
assert pct(rows["salcl"][2], den[2], 0) == c["sALCL_percent"]
paired = sum(c["listed_sALCL_parts"])
assert paired == rows["salcl"][0] and paired != rows["salcl"][2]
print(f"same printed pair total: {paired}/{den[2]} = {pct(paired, den[2])}%; "
      f"{paired}/{den[0]} = {pct(paired, den[0])}%")
assert [j for j, (en, cn) in enumerate(zip(e["sites"]["continents_original"],
        e["sites"]["continents_cn"])) if en != cn] == [0]
r = e["subgroup"]
assert r["aitl_pfs_estimate_favors_from_subgroup_abstract"] == e["arms"][1]
assert r["aitl_os_ci"][0] < 1 < r["aitl_os_ci"][1]
print(f"AITL reported PFS direction: {r['aitl_pfs_estimate_favors_from_subgroup_abstract']}; "
      f"separate OS HR {r['aitl_os_hr']} {r['aitl_os_ci']}")
print("PASS")
