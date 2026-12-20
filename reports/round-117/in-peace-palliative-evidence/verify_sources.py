#!/usr/bin/env python3
"""Verify the offline source manifest and transcription anchors."""
from pathlib import Path
from urllib.parse import urlsplit
import json
import re
p=Path(__file__).resolve().parent
src=json.loads((p/"sources.json").read_text(encoding="utf-8"))
data=json.loads((p/"inputs.json").read_text(encoding="utf-8"))
assert re.fullmatch(r"[0-9a-f]{64}",src["repository_comparison_base"]["commit"])
s=src["sources"]
hosts={"jamanetwork.com","pmc.ncbi.nlm.nih.gov","clinicaltrials.gov",
       "jfjhlzz.smmu.edu.cn","link.springer.com","doi.org",
       "portal.research.lu.se","www.familydoctor.cn"}
for k,a in s.items():
    assert a["locate"]
    for key in {"url","alternate"}.intersection(a):
        u=urlsplit(a[key])
        assert u.scheme=="https" and u.netloc in hosts and not u.fragment
        assert not u.query or (u.netloc=="clinicaltrials.gov" and u.query=="tab=results")
        assert not any(c in u.path.lower() for c in (".pdf",".jpg","/article/pdf/","download"))
    if "checked" in a:
        assert a["checked"]["size"]>0 and re.fullmatch(r"[0-9a-f]{64}",a["checked"]["sha256"])

d=data["china_base"];m=data["mother"];t=data["child"]
assert s["china_original"]["doi"]==d["doi"] and s["original_base"]["doi"]==d["trial_doi"]
assert d["citation"]==25 and d["pain_adjusted"]==["0.01","-0.55","0.57"]
assert s["mother"]["doi"]==m["doi"] and s["terminal"]["doi"]==t["doi"]
assert m["npi_table_rows"][1]==[3,"7.75","0.64","8.51","0.62","-0.76","-2.51","0.91"]
assert m["current_registry"]["Emergency Department Visits and Hospitalizations"]["s"]==[["50",None],["80",None]]
assert t["regression_table4"]["adjusted_intervention"]==["2.54","1.25","2.03",".046"]
assert t["regression_table4"]["unadjusted_divorced"]==["4.38","2.26","-1.94",".06"]
print(json.dumps({
    "offline_scope":"Source manifest anchors and numerically transcribed public values",
    "sources":[[k,v.get("doi",v.get("id")),len(v["locate"])] for k,v in s.items()],
    "checked":{"domestic_reference":d["citation"],"domestic_cited_six_month_pain_effect":d["pain_adjusted"],
        "main_3_month_outcome":m["npi_table_rows"][1],
        "registered_any_patient_events":[50,80],
        "terminal_intervention_direction":[t["regression_table4"]["adjusted_intervention"][0],t["result_text_direction"]]}},indent=2,ensure_ascii=False))
