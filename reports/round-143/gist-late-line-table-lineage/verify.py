#!/usr/bin/env python3
"""Recheck published aggregate table alignment; Python 3 standard library only."""
from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path
import sys

p = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).with_name("evidence.json")
data = json.loads(p.read_text(encoding="utf-8"))
cn = data["published"]["cn"]["columns"]
geis = data["published"]["geis"]["columns"]
tr = data["trial_values"]

def pct(k, n):
    assert 0 <= k <= n and n > 0
    return Decimal(100) * Decimal(k) / Decimal(n)

def shown(k, n, digits=1):
    return str(pct(k, n).quantize(Decimal("1").scaleb(-digits), rounding=ROUND_HALF_UP))

def cell(s):
    return None if s in {"Not available", "N.A."} else Decimal(s)

assert len(cn) == len(geis) == 5
pairs = [(cell(u), cell(v))
         for a, b in zip(cn, geis)
         for u, v in zip(a["cells"], b["cells"])]
nums = sum(u is not None and v is not None and u == v for u, v in pairs)
empty = sum(u is None and v is None for u, v in pairs)
same_refs = sum(a["resolves_to"] == b["resolves_to"] for a, b in zip(cn, geis))
label_diff = [(i, a["drug"], b["drug"])
              for i, (a, b) in enumerate(zip(cn, geis), 1) if a["drug"] != b["drug"]]
assert (len(pairs), nums, empty, same_refs) == (15, 14, 1, 5)
assert label_diff == [(4, "Avapritinib", "Ripretinib")]
assert [cn[3]["line"], geis[3]["line"]] == ["Fourth-line", "⩾Fourth"]
assert cn[3]["resolves_to"] == geis[3]["resolves_to"] == "voyager"
assert data["published"]["geis"]["prose_fourth_line_reference"]["resolves_to"] == "invictus"
print(f"Table matches: {nums}/14 numbers; {empty}/1 empty; {same_refs}/5 references.")
print(f"Drug-label change (column, Shanghai, GEIS): {label_diff[0]}")

ri = tr["invictus"]["ripretinib"]
assert shown(ri["confirmed_responders"], ri["n"]) == cn[3]["cells"][0]
assert shown(ri["sd_week12"], ri["n"], 0) == ri["sd_printed_whole_percent"] == "47"
assert Decimal(ri["sd_printed_whole_percent"]) == Decimal(cn[3]["cells"][1])
assert ri["median_pfs"] == cn[3]["cells"][2]
assert tr["asco_2022"]["ripretinib_cells"] == cn[3]["cells"]
print(f"INVICTUS: ORR {pct(8, 85):.6f}%; SD at week 12 {pct(40, 85):.6f}% "
      f"(published whole percentage: {ri['sd_printed_whole_percent']}%); median PFS {ri['median_pfs']} months.")

v = tr["voyager"]
rg = v["itt"]["regorafenib"]
assert [rg["orr_pct"], rg["median_pfs"]] == [cn[2]["cells"][0], cn[2]["cells"][2]]
assert Decimal(cn[2]["cells"][1]) - Decimal(rg["best_sd_pct"]) == Decimal("0.4")
g = tr["grid"]["regorafenib"]
assert shown(g["responders"], g["n"]) == "4.5"
assert shown(g["sd"], g["n"]) == "71.4"
assert g["pfs"] == "4.8"
print(f"Regorafenib: GRID {shown(g['responders'],g['n'])}% / {shown(g['sd'],g['n'])}% / {g['pfs']} mo; "
      f"VOYAGER ITT {rg['orr_pct']}% / {rg['best_sd_pct']}% best SD / {rg['median_pfs']} mo.")
assert v["result_fourth_line_median_pfs"] == ["3.8", "5.6"]
assert v["discussion_fourth_line_median_pfs"] == ["3.8", "4.5"]
assert v["d842v_result"]["regorafenib"]["median_pfs"] == "4.5"
assert Decimal(v["result_fourth_line_median_pfs"][1]) - Decimal(v["discussion_fourth_line_median_pfs"][1]) == Decimal("1.1")
print("VOYAGER fourth-line mPFS (A/R, months): Results 3.8/5.6; Discussion 3.8/4.5.")

a, b = tr["nav_first"], tr["nav_extended"]
assert a["d842v_n"] == b["d842v_n"] == 56
assert shown(a["responders"], a["d842v_n"], 0) == a["orr_reported_whole_percent"] == "88"
assert shown(b["responders"], b["d842v_n"], 0) == b["orr_reported_whole_percent"] == "91"
assert str(Decimal(b["orr_reported_whole_percent"]).quantize(Decimal("0.1"))) == cn[4]["cells"][0]
assert b["median_pfs"] == cn[4]["cells"][2]
print(f"NAVIGATOR first/extended ORR: {a['responders']}/56={pct(a['responders'],56):.6f}% / "
      f"{b['responders']}/56={pct(b['responders'],56):.6f}%. Extended median PFS {b['median_pfs']} mo.")

it = tr["intrigue"]["sunitinib_itt"]
it_exon11 = tr["intrigue"]["sunitinib_kit_exon11_itt"]
assert [it["orr_pct"], it["median_pfs"]] == [cn[1]["cells"][0], cn[1]["cells"][2]]
assert [it_exon11["orr_pct"], it_exon11["median_pfs"]] == ["14.6", "7.0"]
assert [k for k in range(228) if shown(k, 227) == "17.6"] == [40]
print(f"INTRIGUE sunitinib: ITT {it['orr_pct']}%/{it['median_pfs']} mo; "
      f"KIT exon 11 ITT {it_exon11['orr_pct']}%/{it_exon11['median_pfs']} mo.")
early = tr["imat_early"]
assert [shown(early["partial_responses"],early["n"]), shown(early["sd"],early["n"])] == ["53.7","27.9"]
q = tr["china_avapritinib"]
assert [shown(q["irrc_responses"], q["d842v_n"]), shown(q["investigator_responses"], q["d842v_n"])] == ["75.0", "78.6"]
print("Early imatinib PR/SD: 53.7%/27.9%; China avapritinib IRRC/investigator ORR: 75.0%/78.6%.")
