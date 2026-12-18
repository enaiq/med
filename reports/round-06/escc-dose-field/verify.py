#!/usr/bin/env python3
import json
from pathlib import Path
from datetime import date
e=json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
p=e["population"]
assert sum(p["FAS_arm_counts"])==p["FAS"]==p["randomized"]-p["withdrew_before_planned_treatment"]
g=sum(p["grade5_by_arm"])
assert round(100*g/p["FAS"],2)==p["published_grade5_ITT_percent"]
assert round(100*g/p["randomized"],2)!=p["published_grade5_ITT_percent"]
print(f"{g} grade 5 patients: {100*g/p['FAS']:.6f}% on FAS, {100*g/p['randomized']:.6f}% on randomized")
print(f"Post-randomization withdrawal: {100*p['withdrew_before_planned_treatment']/p['randomized']:.6f}%")
print("Two-year progression count:",sum(p["progression_events_within_two_years"]))
assert sum(p["progression_events_within_two_years"])==292
d=e["registry_timeline"]
reg=date.fromisoformat(d["registry_date"])
assert (reg-date(2015,7,31)).days==59
print("Registry date days after month-end of reported accrual start:", (reg-date(2015,7,31)).days)
a=e["independent_trial_NCT01937208"]
assert a["original_Xu_dose_Gy_HD_SD"]!=a["review_dose_Gy_HD_SD"]
for kind in ["OS","PFS"]:
    med=a[f"Zhang_supplement_S3_median_{kind}_HD_SD"]
    b=a[f"review_median_{kind}_HD_SD"]
    assert b==med[::-1]
    print(f"{kind} median contrast HD minus SD: {med[0]-med[1]:.1f} months in S3, {b[0]-b[1]:.1f} months in review")
