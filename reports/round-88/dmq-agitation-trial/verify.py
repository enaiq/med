#!/usr/bin/env python3
"""Independent aggregate arithmetic and conservative decimal constraints."""
from pathlib import Path
from math import erfc,sqrt
from decimal import Decimal as D
import json

J=json.loads((Path(__file__).parent/'inputs.json').read_text())
half=lambda x:D(".5")*D(10)**-len(x.split(".")[-1]) if "." in x else D(".5")
normp=lambda x:erfc(abs(float(x))/sqrt(2))
zrows=[]
for r in J["register_OLS_coefficients"]:
    z=r["z"]; a=abs(D(z)); ppm=r["p"].lstrip("<=")
    lo,hi=normp(a+half(z)),normp(max(D(0),a-half(z)))
    p=D(ppm)
    rounded_accept=(lo<=float(p) if r["p"].startswith("<") else lo<=float(p+half(ppm)) and hi>=float(p-half(ppm)))
    zrows.append(dict(r,z_normal_two_sided=round(normp(z),9),z_rounding_p_bounds=[round(lo,9),round(hi,9)],
                       ordinary_z_scale_and_rounding_compatible=rounded_accept))
assert zrows[0]["outcome_index"]==0 and not zrows[0]["ordinary_z_scale_and_rounding_compatible"]
assert zrows[1]["ordinary_z_scale_and_rounding_compatible"]

C=[]
for row in J["jama_table_2_3_columns"]:
    for label,v in zip(("active","placebo","adjusted_difference"),row["trips"]):
        m,a,b=map(D,v); hm,ha,hb=map(half,v)
        delta=abs(m-(a+b)/2)
        tol=hm+(ha+hb)/2
        outside=max(D(0),m-hm-(b+hb),(a-ha)-(m+hm))
        C.append(dict(domain=row["domain"],window=row["window"],page=row["page"],n=row["n"],
                      column=label,printed=v,midpoint=str((a+b)/2),midpoint_gap=str(delta),
                      rounding_tolerance=str(tol),remaining_gap=str(max(D(0),delta-tol)),
                      rounded_point_outside_given_interval_by_at_least=str(outside)))
bad=[x for x in C if D(x["remaining_gap"])>0]
assert len(C)==145 and len(bad)==5
assert len([x for x in bad if D(x["rounded_point_outside_given_interval_by_at_least"])>0])==1
assert J["registry_QOL_difference"]=="-1.06" and round(float(J["registry_QOL_difference"]),1)==-1.1
d=J["j_discrete_counts"]; h=J["j_ever_exposed_ap"]
assert sum(J["j_stage1_assigned_ap"])==d["randomized"]
assert sum(J["j_stage1_efficacy_ap"])==d["mITT"]
assert [x+y for x,y in zip(J["j_stage2_nonresponder_ap"],J["j_stage2_responder_ap"])]==J["j_stage2_rerandomized_ap"]
assert sum(h)-d["randomized"]==J["j_stage2_rerandomized_ap"][0]==59
print(json.dumps({"registry_primary":zrows[0],"registry_other_z_controls":[
      {"audit_n":len(zrows),"coherent_n":sum(x["ordinary_z_scale_and_rounding_compatible"]for x in zrows)},
      zrows[1],zrows[2]],"journal_combined_z_two_sided":round(normp(J["jama_SPCD_z"]),10),
      "five_intervals":bad,"all_interval_cells":len(C),"hospital_summary":d,"exposed_overlap":sum(h)-d["randomized"],
      "exposure_bands_percent":{k:[round(x/y*100,6)for x,y in zip(v,h)] for k,v in J["j_ever_exposed_events_ap"].items()},
      "registry_QOL_contrast_minus_not_plus":J["registry_QOL_difference"]},indent=2,ensure_ascii=False))
