#!/usr/bin/env python3
"""Validate structure and byte integrity of offline CDR evidence."""
import hashlib,json
from urllib.parse import urlsplit
from pathlib import Path
p=Path(__file__).resolve().parent
def load(n):
    return json.loads((p/n).read_text(encoding="utf-8"))
s=load("sources.json")
r=load("results.json")
ids=[x["id"] for x in s["sources"]]
assert len(ids)==len(set(ids))==6
for x in s["sources"]:
    assert x["edition"] and x["locators"] and urlsplit(x["landing"]).scheme=="https"
    h=x.get("public_copy_fingerprint")
    if h:
        assert h["bytes"]>0 and len(h["sha256"])==64
        assert all(c in "0123456789abcdef" for c in h["sha256"])
n=r["NACC_2010"]
m=r["Huzhou_2024"]
assert n["published_table2_same_CDR_mean_SD_between_FTD_and_other"]
assert n["published_table2_same_age_mean_SD_between_VaD_and_PPA"]
assert n["sum_table2_male_dementia"]==2175
assert n["compatible_rows_by_method"]["restricted_sensitivity"]=={"wald":0,"wilson":0,"clopper_pearson":0}
assert n["compatible_rows_by_method"]["restricted_specificity"]=={"wald":8,"wilson":8,"clopper_pearson":8}
assert n["compatible_rows_by_method"]["all_stage_sensitivity_as_alternative"]=={"wald":4,"wilson":6,"clopper_pearson":7}
assert m["table1_verified_rows"]==14 and m["table1_chi_square_agreement_count"]==0
assert all(all(x["independent_rounding_compatibility"].values()) for x in m["table2"])
f={}
for q in ("report-zh.md","inputs.json","verify.py","results.json","sources.json","verify_sources.py"):
    b=(p/q).read_bytes()
    f[q]={"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest()}
print(json.dumps({"mode":"offline markers and file integrity","sources":ids,"files":f},ensure_ascii=False,indent=2,sort_keys=True))
