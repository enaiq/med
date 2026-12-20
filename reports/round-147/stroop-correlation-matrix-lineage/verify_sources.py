#!/usr/bin/env python3
"""Check structured source locations, input roles and printed aggregates, offline."""
import json
from pathlib import Path
from urllib.parse import urlparse
d=Path(__file__).resolve().parent
s=json.loads((d/"sources.json").read_text(encoding="utf-8"))
i=json.loads((d/"inputs.json").read_text(encoding="utf-8"))
report=(d/"report-zh.md").read_text(encoding="utf-8")
allowed={
    "BAI22":("www.cjalz.com.cn","2096-5516.2022.01.004","白等"),
    "BAI22-J":("iac.iacademic.info","2096-5516.2022.01.004","双语题录"),
    "ZHU15":("yike.cbpt.cnki.net","1000-1492.2015.09.026","朱等"),
    "CHEN22":("cjournal.hep.com.cn","0253-9934.2022.12.005","陈等"),
    "GUO05":("doi.org","1671-8925.2005.07.017","郭等"),
    "ZHANG21":("www.chinagp.net","1007-9572.2021.00.446","张等"),
    "CHEN19":("karger.com","000493553","2019"),
    "XIN26":("www.xinyixue.cn","0253-9802.2025-0307","新医学")}
q={}
for e in s["sources"]:
    a=urlparse(e["url"])
    host,doi,label=allowed[e["id"]]
    assert a.scheme=="https" and a.netloc==host and e["doi"].endswith(doi)
    assert not a.query and not a.fragment and not a.path.endswith(".pdf")
    assert e["url"] in report and e["fields"] and e["position"] and label in report
    q[e["id"]]={"host":host,"doi":e["doi"],"location":e["position"],"published_anchors_preserved":len(e["fields"])}
assert len(q)==len(allowed)
assert i["bai_2022"]["n"]==30
assert [len(a["correlations"]) for a in i["bai_2022"]["measures"]]==[12,12]
assert i["bai_2022"]["wording_ref_8_population"]=="MCI"
assert i["bai_2022"]["bai_ref_8_pages"]=="114–117" and i["bai_2022"]["zhu_actual_pages"]=="1316–1319"
assert i["zhu_2015"]["table2"][0][9]==1.114 and i["zhu_2015"]["table2"][2][3]==1.111
assert i["chen_2022"]["AD"][1][-1]==i["chen_2022"]["AD"][2][-1]==[282.6,98.7]
assert i["chen_2022"]["AD"][0][-1]==[266.4,92.3]
assert i["zhang_2021_positive"]["n_cases"]==130 and i["zhang_2021_positive"]["n_controls"]==44
assert s["dedup"]["read_files"]==s["dedup"]["target_files"]==484
assert s["public_prior_check"]["same_field_hit"]==0
print(json.dumps({"formal_entry_count":len(q),"crosscheck":"source identities, printed fingerprints and role labels","records":q,
                  "dedup_text_files":s["dedup"]["read_files"],"public_exact_field_hits":s["public_prior_check"]["same_field_hit"]},ensure_ascii=False,indent=2,sort_keys=True))
