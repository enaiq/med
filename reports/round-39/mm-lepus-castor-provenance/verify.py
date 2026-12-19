#!/usr/bin/env python3
"""Check published counts, scopes and two OS snapshot sensitivities."""
import json
import sys
import xml.etree.ElementTree as ET
from hashlib import sha256
from math import exp,log,sqrt
from pathlib import Path
from urllib.request import Request,urlopen

e=json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
src=e["sources"]; d=e["derived_checks"]
orig, up=src["lepus_initial"],src["lepus_update"]
subkey="f2_prior_lines_by_initial_randomized_arm_dvd_then_vd"
for name,z in (("8.2-month cutoff",orig),("25.1-month cutoff",up)):
    all_n=[sum(x["n"][i] for x in z[subkey].values()) for i in (0,1)]
    all_e=[sum(x["events"][i] for x in z[subkey].values()) for i in (0,1)]
    assert all_n==orig["randomized"] and all_e==z["pfs_events_summed_from_f2"],(all_n,all_e)
    print(f"LEPUS {name} PFS count by original arm: {all_e[0]}/{all_n[0]} and {all_e[1]}/{all_n[1]}")
assert src["guide2022"]["pfs_medians_months"]==orig["pfs_medians_months"]==orig[subkey]["1"]["medians"]
assert src["guide2022"]["pfs_hr"]==orig[subkey]["1"]["hr"] and orig["pfs_hr"]!=orig[subkey]["1"]["hr"]
assert sum(orig[subkey]["1"]["n"])==d["lepus_exact_one_line_ITT_total"]
assert round(100*(1-orig[subkey]["1"]["hr"]))==d["lepus_initial_relative_hazard_reduction_percent_in_one_line"]
assert round(100*(1-orig["pfs_hr"]))==d["lepus_initial_relative_hazard_reduction_percent_in_all"]
assert src["guide2022"]["os_12_month_percent"]==orig["os_12_month_display_percent"]
assert [round(100*x/y,1) for x,y in zip(up["table2_response_counts"],up["table2_response_evaluable"])]==up["table2_ORR_percent"]
assert [round(100*x/y,1) for x,y in zip(up["table2_MRD_counts_in_ITT"],orig["randomized"])]==up["table2_MRD_percent"]
cast=src["castor_baseline"]
rv=src["asco_ontario"]
n=sum(cast["randomized"])+sum(orig["randomized"])
outside=sum(cast["prior_lines"][">3"])+sum(up["table1_prior_lines"][">3"])
assert n==rv["pfs_n"]==709 and outside==d["asco_pfs_exact_count_prior4_or_more"]
assert n-outside==d["asco_pfs_max_n_of_1to3_given_original_tables"]
assert sum(cast["prior_lines"][">3"])==d["asco_os_count_of_prior4_or_more"]
print(f"ASCO/CCO PFS total {n}; prior >=4 lines {outside} ({100*outside/n:.2f}%); prior 1-3 lines {n-outside}.")
g=src["guide2026"]
assert [g["reference_map"][str(i)]["antibody"] for i in g["attached_references"]]==["daratumumab","daratumumab"]

def dl(refs):
    mus=[log(x["os_hr"]) for x in refs]
    vs=[(log(x["os_ci"][1]/x["os_ci"][0])/3.92)**2 for x in refs]
    ws=[1/v for v in vs]
    wsum=sum(ws);mu=sum(w*m for w,m in zip(ws,mus))/wsum
    Q=sum(w*(m-mu)**2 for w,m in zip(ws,mus))
    df=len(refs)-1
    tau2=max(0.,(Q-df)/(wsum-sum(w*w for w in ws)/wsum))
    w=[1/(v+tau2) for v in vs]
    W=sum(w);m=sum(wi*mi for wi,mi in zip(w,mus))/W
    i2=max(0.,1-df/Q)*100 if Q else 0.
    return exp(m),[exp(m-1.96/sqrt(W)),exp(m+1.96/sqrt(W))],i2

for key,lep in (("meta_early",orig),("meta_final",src["lepus_final_abstract"])):
    hr,ci,i2=dl([src["castor_latest"],lep]); xp=d[key]
    assert max(abs(a-b) for a,b in zip([hr,*ci,i2],[xp["hr"],*xp["ci"],xp["i2_percent"]]))<1e-10
    print(f"{key}: HR {hr:.5f}, 95% CI {ci[0]:.5f}–{ci[1]:.5f}, I2 {i2:.3f}%")

def asset(url,checksum):
    with urlopen(Request(url,headers={"User-Agent":"Mozilla/5.0"}),timeout=20) as h:
        b=h.read()
    assert sha256(b).hexdigest()==checksum,url
    return b

if "--live" in sys.argv:
    for gid in ("guide2022","guide2026"):
        g=src[gid]
        asset(g["pdf_url"],g["pdf_sha256"])
        doc=ET.fromstring(asset(g["jats_url"],g["jats_sha256"]))
        if gid=="guide2022":
            row=next(x for x in doc.findall(".//tr") if "LEPUS" in ''.join(x.itertext()))
            assert "0.16" in ''.join(row.itertext())
        else:
            row=next(x for x in doc.findall(".//p") if "DVd/IsaVd" in ''.join(x.itertext()))
            assert {x.get("rid") for x in row.findall(".//xref")} >= {"b23","b24"}
    for parent,fields in (("lepus_initial",("f2","f3")),("lepus_update",("f2",))):
        for k in fields:
            asset(src[parent][k+"_url"],src[parent][k+"_sha256"])
    for prefix in ("lepus","castor"):
        s=src[prefix+"_registration"]
        r=json.loads(asset(s["url"],s["sha256"]))
        assert r["protocolSection"]["identificationModule"]["nctId"]==s["id"]
        assert r["protocolSection"]["designModule"]["designInfo"]["allocation"]=="RANDOMIZED"
    print("Both Chinese guideline sources, published LEPUS figures and two registry snapshots verified.")
