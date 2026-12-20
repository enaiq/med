#!/usr/bin/env python3
"""Offline calculations for the public REACH-2 aggregate findings."""
from math import sqrt, log, erfc
from pathlib import Path
import json

d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
co = d["cohorts"]
g, c, a, pool = (co[k] for k in ("global_randomized","china_itt","china_new_mee","china_pooled_itt"))
overlap = [x-y for x,y in zip(c,a)]
outside = [x-y for x,y in zip(pool,c)]
assert sum(g)==292 and sum(a)==60 and sum(c)==104 and sum(pool)==155
assert sum(g)+sum(a)+co["open_label_other"]==co["registry_all"]==399
assert overlap==[31,13] and sum(overlap)==co["china_from_global_n"]==44
assert outside==[28,23] and sum(outside)==51
print("Global and regional designs:",g,a,c,pool,"China/global shared",overlap,"pool minus China",outside)

def interval_center(ci, eps=0.0005):
    l,u=ci
    return sqrt(l*u),(sqrt((l-eps)*(u-eps)),sqrt((l+eps)*(u+eps)))

rows=d["effects"]
for name in ("global_os","global_pfs","global_ttp","china_os","china_pfs","china_ttp","china_os_adjusted_afp","pooled_os","pooled_pfs"):
    h,ci=rows[name]["hr"],rows[name]["ci"]
    center,(lo,hi)=interval_center(ci)
    compatible=max(h-0.0005,lo)<min(h+0.0005,hi)
    assert compatible==(name!="china_ttp")
    print("Log-Wald/rounding:",name,f"center={center:.9f}",f"range=({lo:.9f}, {hi:.9f})",
          f"printed={h:.3f}",f"compatible={compatible}")
assert rows["china_pfs"]["hr"]==rows["china_ttp"]["hr"]==0.488
for name in ("china_os","china_pfs"):
    h=d["effects"][name]["hr"]
    l,u=d["effects"][name]["ci"]
    se=log(u/l)/(2*1.96)
    z=log(h)/se
    p=erfc(abs(z)/sqrt(2))
    print("Nominal illustration; from rounded displayed HR and CI, not trial tests:",
          name,f"z={z:.7f}",f"p={p:.7f}",f"1-HR={(1-h)*100:.1f}%",
          f"transformed CI={((1-u)*100):.1f}% to {((1-l)*100):.1f}%")
    assert (l<1<u)==(name=="china_os")

uses=d["downstream"]["ioncol"]
print("Meeting report PFS medians",uses["pfs_medians"],"vs published",rows["china_pfs"]["medians_months"])
assert uses["pfs_medians"][1]==uses["os_medians"][1]==6.18
assert uses["pfs_medians"][0]<uses["pfs_medians"][1] and rows["china_pfs"]["medians_months"][0]>rows["china_pfs"]["medians_months"][1]
assert uses["design_china_n_in_text"]==sum(g) and uses["china_n_later_in_text"]==sum(c)
printed=[round((1-h)*100,1) for h in uses["hr"]]
assert printed==[14.6,51.2] and printed!=uses["risk_reduction_pct_in_text"]
print("Meeting report percentage claims:",uses["risk_reduction_pct_in_text"],"the HR complements:",printed)

h=rows["china_os"]["hr"]; hg=rows["global_os"]["hr"]; assumed=d["china_description"]["assumed_global_os_hr"]
print("Effect-size ratios (point arithmetic, not an equivalence or protocol decision):",
      f"{log(h)/log(hg):.6f}",f"{log(h)/log(assumed):.6f}")
unit=d["units"]
b=unit["afp_cutoff_mg_ml_printed_pooled"]*unit["per_mg_ng"]
assert b/unit["afp_cutoff_ng_ml"]==1_000_000
assert all(m<b for m in unit["afp_itt_arm_medians_ng_ml"])
assert sum(n//2 for n in c)==52
print("Unit conversion and minimum per-ITT-arm median total below literal mg/mL threshold:",b,52)
print("All assertions passed.")
