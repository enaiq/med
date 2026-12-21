#!/usr/bin/env python3
"""Public aggregate and dated-record equality checks; Python standard library only."""
from datetime import date
from decimal import Decimal
from fractions import Fraction
from json import loads
from pathlib import Path

e = loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
q = e["verified_clinical_fields"]
early = q["initial_2014_09_01"]
late = q["update_2016_04_01"]
cn = q["chinese_pop_and_pfs"]

def display(k,n):
    return f"{(2000*k+n)//(2*n)/10:.1f}"

def n_candidates(k,pct,max_n):
    p = Fraction(Decimal(pct))
    h = Fraction(1,20)
    return {n for n in range(k, max_n+1) if p-h <= Fraction(100*k,n) < p+h}

assert sum(early["iNHL_ITT_n"]) == 396 and sum(early["FDA_label_early_FL_n"]) == 321
assert sum(late["iNHL_ITT_n"]) == cn["all_printed"] == 413
assert sum(late["FL_n"]) == 335 and late["FL_n"] == cn["arm_n_printed"]
assert late["iNHL_ITT_PFS_m"] == cn["pfs_m_printed"] and late["FL_PFS_m"] != cn["pfs_m_printed"]
assert late["iNHL_ITT_OS_m"] == cn["os_m_printed"] and late["FL_OS_m"] == ["NE",53.9]
non_fl = [a-b for a,b in zip(late["iNHL_ITT_n"],late["FL_n"])]
delta = [Decimal(str(a))-Decimal(str(b)) for a,b in zip(late["iNHL_ITT_PFS_m"],late["FL_PFS_m"])]
assert non_fl == [40,38] and delta == [Decimal(".5"), Decimal(".1")]
print("Early ITT / early FL / updated ITT / updated FL:", 396,321,413,335)
print("Updated non-FL per arm:", non_fl, "| ITT minus FL median PFS months:", [str(x) for x in delta])

s = q["safety_counts"]
assert sum(s["treated_FDA"]) == 407
assert [a-b for a,b in zip(late["iNHL_ITT_n"],s["treated_FDA"])] == [0,6]
keys = ("grade3_5_AE","serious_AE","fatal_AE")
wrong_control=[]
for j,d in enumerate(s["treated_FDA"]):
    feasible = set(range(1,late["iNHL_ITT_n"][j]+1))
    for key in keys:
        y=s[key]
        assert display(y["k"][j],d)==y["pct"][j]
        feasible &= n_candidates(y["k"][j],y["pct"][j],late["iNHL_ITT_n"][j])
        if j == 1:
            wrong_control.append(display(y["k"][j],late["iNHL_ITT_n"][j]))
    assert feasible == {d}
    print("Safety denominator compatible with all 3 rows:", d)
assert wrong_control == ["63.6","35.9","6.2"]
print("Control safety percentages if assigned denominator substituted:",wrong_control)
for row in late["EOI_response_ITT"] + late["EOI_response_FL"]:
    assert display(row["responders"],row["n"]) == row["percent"]
print("EOI response %:",[r["percent"] for r in late["EOI_response_ITT"] + late["EOI_response_FL"]])

h=e["historical_dates"]
assert h["FDA_BLA_letter_signed_date"]==h["FDA_Purple_Book_original_approval"]==h["FDA_Federal_Register_approval"]
assert h["chinese_consensus_approval_month"] == h["company_report_US_review_acceptance_month"]
approved=date.fromisoformat(h["FDA_BLA_letter_signed_date"])
cover=date.fromisoformat(h["FDA_BLA_package_cover_date_field"])
assert (approved-cover).days == 29
print("Cover-to-signature days:",(approved-cover).days)
print("PASS")
