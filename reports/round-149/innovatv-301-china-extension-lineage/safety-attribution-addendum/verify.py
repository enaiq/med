#!/usr/bin/env python3
import json
from pathlib import Path
import sys
e = json.load(sys.stdin) if "--stdin" in sys.argv else json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
s=e["phase2"]
def pct(k,n):
    return 100*k/n
for label,a,b,r in zip(s["columns"],s["all_causalities"],s["related"],s["printed_cancers_quantity"]):
    assert round(pct(b,s["n"]))==r
    print("%s 204: all %d/%d=%.6f%%, related %d/%d=%.6f%%, gap %.6f pp."%
          (label,a,s["n"],pct(a,s["n"]),b,s["n"],pct(b,s["n"]),pct(a-b,s["n"])))
assert s["related_death_count"]==1 and s["cancers_prose_death_label"]==s["phase2_primary_death_label"]
j=e["phase3_japan"]
assert sum(j["itt"])==j["cancers_printed_header_n"]==101
assert j["treated"]==[49,50] and j["global_treated"]==[250,239]
for label,k,r in zip(j["fields"],j["jp_tv_published_numerators"],j["review_display_percent"]):
    n=j["treated"][0]
    assert round(pct(k,n),1)==r
    print("%s Japan TV: %d/%d=%.6f%%"%(label,k,n,pct(k,n)))
print("PMDA global TV indications of interest (ocular, neuropathy, bleeding):",[
      round(pct(k,j["global_treated"][0]),1) for k in j["pmda_global_tv_aesi"]])
assert e["approval"]["cancers_phase_claim_2021"]!=e["approval"]["fda_true_phase_2021"]
