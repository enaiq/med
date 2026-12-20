#!/usr/bin/env python3
"""Check the public aggregate facts against cached source excerpts and optional original PDF."""
import argparse
import hashlib
import json
import re
import unicodedata
from pathlib import Path
p=argparse.ArgumentParser()
p.add_argument("--cache-dir",type=Path)
p.add_argument("--pilot-pdf",type=Path)
a=p.parse_args()
if not a.cache_dir and not a.pilot_pdf: p.error("supply --cache-dir and/or --pilot-pdf")
here=Path(__file__).resolve().parent
s=json.loads((here/"sources.json").read_text())
x=json.loads((here/"inputs.json").read_text())
w=x["main_guanganmen"]
pil=x["pilot_domestic"]
out={}
if a.pilot_pdf:
    b=a.pilot_pdf.read_bytes()
    q={"sha256":hashlib.sha256(b).hexdigest(),"bytes":len(b)}
    assert q["sha256"]==s["primary"]["pilot"]["pdf_sha256"]
    assert q["bytes"]==s["primary"]["pilot"]["pdf_bytes"] and b.startswith(b"%PDF")
    out["original_pilot_pdf"]=q
if a.cache_dir:
    txt={}
    for f,h in s["cache_sha256"].items():
        b=(a.cache_dir/f).read_bytes()
        dig=hashlib.sha256(b).hexdigest()
        assert dig==h,(f,dig)
        txt[f]=b.decode()
    out["public_source_cache_sha256"]=s["cache_sha256"]
    pdf_meta=json.loads(txt["pilot-pdf-metadata.json"])
    src=s["primary"]["pilot"]
    assert pdf_meta=={"size":src["pdf_bytes"],"sha256":src["pdf_sha256"],"pages":src["pdf_page_count"]}
    d=txt["pilot-page-extract.txt"]
    assert re.search(r"(?:重\s*复\s*测\s*量\s*资\s*料\s*方\s*差)|(重复测量)",d)
    assert "Greenhouse-" in d and "Geisser" in d
    f,pv=(re.search(r"Z/F\s*值\s+((?:-?\d+\.\d+\s+){6}-?\d+\.\d+)",d).group(1).split(),
          re.search(r"P值\s+((?:\d+\.\d+\s+){6}\d+\.\d+)",d).group(1).split())
    expected=pil["table3_ADAS_Cog"]
    assert f[:4]==expected["by_visit_Z"] and pv[:4]==expected["by_visit_P"]
    assert list(map(list,zip(f[4:],pv[4:])))==list(expected["F_labeled"].values())
    assert "Z=-2.208" in d and "P=0.027" in d
    dnorm=unicodedata.normalize("NFKC",d)
    for label in ("EA","sham"):
        y=pil["table7_CIBIC"][label+"_before"]; n=pil["n"][label]
        reg=rf"{n}\s+{y[0]}\s*\({y[1]}\s*[,，]\s*{y[2]}\)\s+{y[0]}\s*\({y[1]}\s*[,，]\s*{y[2]}\)"
        assert re.search(reg,dnorm),(label,reg)
    out["pilot_printed_anchors_verified"]={"original_pdf_catalog":pdf_meta,"methods_Coordinates":"print 220","table3_FZ_P_pairs":len(f),"ADL_change_P":"0.027","CIBIC_repeated_arms":2}
    src4=txt["main-pdf-table4.txt"]
    nrows=0
    for g in ("EA","sham"):
        a1=w["table4_integer_sessions"][g]
        expected=" ".join(f"{m} ± {sd}" for m,sd in zip(a1["means"],a1["SDs"]))
        assert expected in src4,g
        nrows+=1
    out["main_pdf_adherence_rows_checked"]=nrows
    tim=txt["main-pdf-timing.txt"]
    assert "baseline and at weeks 8, 16, 20, 24, and 28" in tim
    assert "week 4 -0.61" in tim and "at week 12" in tim
    main=txt["main-paper-extract.txt"].replace("−","-")
    for week,fields in w["adas_cog"]["table2_I_minus_Sham"].items():
        u,l,h,prob=fields
        assert f"week {week}  | " in main
        assert f"{u} ({l}, {h})  | {prob}" in main,(week,fields)
    assert "(26 of 33)" in main and "(24 of 33)" in main
    assert "previous pilot study (20)" in main
    assert pil["doi"] in main
    out["main_original_table2_adas_cog_visits_checked"]=len(w["adas_cog"]["table2_I_minus_Sham"])
    reg=txt["registry-whoselect.txt"]
    for seq in ("ChiCTR2200056329","2022-02-04","2022-02-07","2024-09-22","2024-10-31","Experimental group:33;Control group:33;","Primary indicator","Secondary indicator"):
        assert seq in reg,seq
    out["registered_fields_checked"]=8
print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))
