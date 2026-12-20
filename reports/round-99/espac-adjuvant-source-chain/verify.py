#!/usr/bin/env python3
"""Cross-check printed aggregate cells and optional originals for ESPAC-4 audit."""
from __future__ import annotations

from argparse import ArgumentParser
from hashlib import sha256
import json
from math import erfc, sqrt
from pathlib import Path

ap = ArgumentParser()
ap.add_argument("--source-dir", type=Path, help="verify byte hashes of all five filed originals")
args = ap.parse_args()
e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
a = e["baseline"]["lancet_2017"]
b = e["baseline"]["jco_2025"]
w = e["procedure"]

def tenths_percent(k, n):
    """Round 100*k/n to one decimal using integers, ties rounded away from zero."""
    return (2000*k + n) // (2*n)

def text_pct(v):
    return f"{v//10}.{v%10}%"

assert [n - r for n, r in zip(a["randomized"], a["withdrawal_before_treatment"])] == a["analysis"]
assert [x+y for x,y in zip(a["sex"]["male"], a["sex"]["female"])] == a["analysis"]
assert {k:sum(v) for k,v in a["sex"].items()} == e["baseline"]["jama_surg_2019"]["sex_total"]
assert [x+y for x,y in zip(b["sex"]["male"], b["sex"]["female"])] == b["analysis"]
assert sum(a["analysis"]) == 730 and sum(b["analysis"]) == 732

# When at most one patient is added and all existing people are carried through
# under their original arm, placing that one person in either category exhausts
# the additions. Any further net change requires a category reassignment.
min_recodes = []
for i, extra in enumerate(a["withdrawal_before_treatment"]):
    assert b["analysis"][i] - a["analysis"][i] == extra
    same_label_costs = [
        abs(b["sex"]["male"][i] - a["sex"]["male"][i] - new_men)
        for new_men in range(extra + 1)
    ]
    min_recodes.append(min(same_label_costs))
swapped_male = [late - early for late, early in zip(b["sex"]["female"], a["sex"]["male"])]
swapped_female = [late - early for late, early in zip(b["sex"]["male"], a["sex"]["female"])]
assert min_recodes == [57,40] and sum(min_recodes) == 97
assert swapped_male == [0,1] and swapped_female == [1,0]
assert sum(sum(v) for v in a["death_by_sex"].values()) == a["deaths"]
assert sum(sum(v) for v in b["death_by_sex"].values()) == b["deaths"]
changes = {
    "male 2017 to Female-labeled row 2025":
        [y-x for x,y in zip(a["death_by_sex"]["male"],b["death_by_sex"]["female"])],
    "female 2017 to Male-labeled row 2025":
        [y-x for x,y in zip(a["death_by_sex"]["female"],b["death_by_sex"]["male"])],
}
assert list(changes.values()) == [[25,30],[32,21]]
print("SEX / same-label minimum recodes by arm", min_recodes, "total", sum(min_recodes))
print("SEX / swapped-label added men & women by arm", swapped_male, swapped_female)
print("SEX / deaths added under label-match scenario:", changes)

tab, fig = a["venous_table"], a["venous_fig3"]
assert tab["yes"] == fig["no"]["n"] and tab["no"] == fig["yes"]["n"]
for i in range(2):
    assert sum(c[i] for c in tab.values()) == a["analysis"][i]
known = sum(tab["yes"]) + sum(tab["no"])
assert known == 723
print("VENOUS / known", known, "unknown", sum(tab["unknown"]), "table yes/no",
      tab["yes"],tab["no"],"Figure 3 yes/no",fig["yes"]["n"],fig["no"]["n"])

assert [x+y for x,y in zip(a["surgery"]["whipple"],a["surgery"]["pylorus_preserving"])] == w["pancreatoduodenectomy"][2:]
assert sum(tab["no"]) == sum(w["pancreatoduodenectomy"][2:]) == 621
assert list(zip(tab["no"],w["pancreatoduodenectomy"][2:])) == [(298,310),(323,311)]
assert [x+y for x,y in zip(w["pancreatoduodenectomy"],w["venous_resection"])] == w["printed_den"]
for i,(name,n,p,v,d) in enumerate(zip(e["procedure_col_order"],w["group_n"],
                                   w["pancreatoduodenectomy"],w["venous_resection"],w["printed_den"])):
    actual_printed_p = w["printed_pancreatoduodenectomy_percent_tenths"][i]
    actual_printed_v = w["printed_venous_percent_tenths"][i]
    chosen = [m for m in range(p,n+1) if tenths_percent(p,m) == actual_printed_p]
    assert [tenths_percent(p,d),tenths_percent(v,d)] == [actual_printed_p,actual_printed_v]
    assert chosen == ([] if i < 3 else [350])
    assert tenths_percent(w["printed_control_r0_num"][i],n) == w["printed_control_r0_percent_tenths"][i]
    print("SURGERY /",name,
          f"printed {text_pct(actual_printed_p)} via {p}/{d}; "
          f"all randomised {p}/{n} -> {text_pct(tenths_percent(p,n))}; "
          f"candidate denominators <= N: {chosen}")

def p1(x):
    return erfc(sqrt(x/2))

# The source prints chi-squared to two and P to three decimal places. A
# candidate rounded P is compatible when the two rounding intervals overlap.
for name,chi,p in [("OS",b["os_logrank_chi2"],b["os_p"]),
                   ("RFS",b["rfs_logrank_chi2"],b["rfs_p"])]:
    interval = (p1(chi+.005),p1(chi-.005))
    assert interval[0] < p+.0005 and interval[1] >= p-.0005
    print(f"LOGRANK / {name} chiprint={chi:.2f} P≈{p1(chi):.8f}; "
          f"rounding range {interval[0]:.8f}–{interval[1]:.8f}; printed P={p:.3f}")

reg = e["registration"]
assert reg["ctgov_title"].endswith("Trial 3")
assert "capecitabine" not in reg["ctgov_interventions"]
assert e["china"]["jaspac_hr_ci"][-1] < e["china"]["jaspac_ni_margin"]
assert e["china"]["jaspac_hr_ci"][-1] < 1
assert sum(e["china"]["jaspac_n_randomized"]) == 385 and sum(e["china"]["jaspac_n_pp"]) == 377
print("REGISTRY /",reg["incorrect_cross_reference"],reg["ctgov_title"],"versus ESPAC4",reg["espac4"])

if args.source_dir:
    for source in e["sources"].values():
        if "sha256" in source:
            path = args.source_dir / source["file"]
            found = sha256(path.read_bytes()).hexdigest()
            assert source["sha256"] == found, (path.name,found)
            print("SOURCE /",path.name,found)
    r = json.loads((args.source_dir/e["sources"]["clinicaltrials"]["file"]).read_text(encoding="utf-8"))
    proto = r["protocolSection"]
    ij = proto["identificationModule"]
    assert ij["nctId"] == reg["incorrect_cross_reference"]
    assert ij["officialTitle"] == reg["ctgov_title"]
    assert reg["ctgov_secondary_id"] in {s["id"] for s in ij["secondaryIdInfos"]}
    assert {v["name"] for v in proto["armsInterventionsModule"]["interventions"]} == set(reg["ctgov_interventions"])
