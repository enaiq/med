#!/usr/bin/env python3
"""Check the local source and transcription manifest. No network access."""
from pathlib import Path
from urllib.parse import urlsplit
import json
S=Path(__file__).resolve().parent
sources=json.loads((S/"sources.json").read_text(encoding="utf-8"))
D=json.loads((S/"inputs.json").read_text(encoding="utf-8"))
report=(S/"report-zh.md").read_text(encoding="utf-8")
ids={}
for item in sources["sources"]:
    x=urlsplit(item["landing"])
    assert x.scheme=="https" and x.netloc and x.fragment==""
    assert "/pdf" not in x.path.lower() and not x.path.lower().endswith((".pdf",".xlsx",".csv",".png",".docx"))
    assert item["landing"] in report and item["locator"] and item["evidence_level"]
    assert item["id"] not in ids and (item["doi"] is None or item["doi"].startswith("10."))
    ids[item["id"]]=item
assert all(a in ids and b in ids and i>0 for a,i,b in sources["bib_notes"]["verified_edges"])
assert sources["baseline"]["tree_path_count"]==6943 and sources["baseline"]["searched_text_files"]==415
assert sources["baseline"]["commit"] in report
assert len(D["zhang_table1"]["rows"])==6 and all(len(x)==3 for x in D["zhang_table1"]["rows"])
assert len(D["zhang_table2"]["rows"])==11 and all(len(x)==4 for x in D["zhang_table2"]["rows"])
assert len(D["zhang_table3"]["rows"])==5 and all(len(rs)==len(ps)==len(D["zhang_table3"]["features"])==8 for _,rs,ps in D["zhang_table3"]["rows"])
assert sum(D["zhang_table1"]["n_normal_amci"])==D["zhang_table3"]["n"]
assert D["zhang_table1"]["rows"][3]==["简化临摹","-2.090",".134"]
assert D["hong_report"]["consensus_2026_rates"]==[D["hong_report"]["printed_sensitivity_percent"],D["hong_report"]["printed_specificity_percent"]]
assert D["hong_report"]["consensus_2026_ref_identification"]=="not_verified_bibliography"
out={"scope":"offline_manifest_and_local_transcription_only","landing_urls_matched_in_report":list(ids),
     "edition_role_by_id":{k:v["evidence_level"] for k,v in ids.items()},
     "confirmed_crosslinks":sources["bib_notes"]["verified_edges"],
     "consensus_2026_ref_number_status":sources["bib_notes"]["consensus_2026_16_status"],
     "verified_table_shape":{"Zhang_Table1_ROCF":6,"Zhang_Table2":33,"Zhang_Table3":40},
     "corpus_pin":sources["baseline"]["commit"]}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
