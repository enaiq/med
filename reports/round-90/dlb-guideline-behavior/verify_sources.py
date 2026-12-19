#!/usr/bin/env python3
"""Validate raw originals and the transcription. Python stdlib + pdftotext."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

here=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument("--cache",type=Path,default=here.parent/"raw")
root=p.parse_args().cache
manifest=json.loads((here/"sources.json").read_text())["cached"]
a=json.loads((here/"inputs.json").read_text())
hashes={}
for m in manifest:
    data=(root/m['file']).read_bytes()
    h=hashlib.sha256(data).hexdigest()
    assert h==m['sha256'] and len(data)==m['bytes'], m['file']
    hashes[m['file']]=h

def pdf(file,first,last=None,flag="-raw"):
    return subprocess.check_output(["pdftotext","-f",str(first),"-l",str(last or first),flag,str(root/file),"-"]).decode()

def squash(s):
    return " ".join(s.replace("−","-").replace("·",".").replace("ﬁ","fi").split())

def check(s,tests):
    for t in tests:
        assert t in s, (t,s[:150])

def lit(file):
    return squash(" ".join(ET.parse(root/file).getroot().itertext()))

def bio(file):
    return json.loads((root/file).read_text())[0]["documents"][0]["passages"]

def tab(file,key):
    return [q["text"] for q in bio(file) if q["infons"].get("id")==key and q["infons"].get("type")=="table"][0]

def record(file):
    return json.loads((root/file).read_text())

check("".join(pdf("zh2021.pdf",8,flag="-layout").split()),["NPI评分明显高于安慰剂组"])
check("".join(pdf("zh2021.pdf",11,flag="-layout").split()),["14121582","2014","70194"])
st=squash(pdf("stinton-cam.pdf",9))
check(st,["difference -3.36","difference -4.80","NPI-4"])
assert len(re.findall(r"8\.63,\s*-0\.97",st))==2, st
check(lit("emre2010.xml"),["-4.3 vs 1.7","-5.9","20729148"])
check(lit("wang-pubmed.xml"),["24828899","307659"])
check(pdf("mori2012.pdf",7,9,flag="-layout"),["TABLE 3","NPI-4"])
v2=tab("mori2012bioc.json","tbl3")
for k,v in [("Placebo\t30",a["CIBIC_plus_dichotomy"]["phase_II_placebo"]),("10mg\t28",a["CIBIC_plus_dichotomy"]["phase_II_10mg"])]:
    row=v2.split(k,1)[1].split("\t \t",1)[0]
    assert list(map(int,re.findall(r"(\d+) \([0-9.]+%\)",row)))==v,(k,row)
v3=tab("ikeda2015bioc.json","Tab2")
check(v3,["0.232","0.016","0.661","0.391"])
iv="iv2024bioc.json"
m="ma2024bioc.json"
tx=tab(iv,"psyg13091-tbl-0002")
ty=tab(iv,"psyg13091-tbl-0003")
r = [(int(x),int(y)) for x,y in re.findall(r"\t(\d+) \([0-9.]+\)\t(\d+) \([0-9.]+\)", tx)]
D=a["phase_IV_rank_counts_placebo_active_P"]
assert list(zip(*D["global_CIBIC_plus"][:2]))==r
r = [(int(x),int(y)) for x,y in re.findall(r"\t(\d+) \([0-9.]+\)\t(\d+) \([0-9.]+\)", ty)]
assert len(r)==52
for i,k in enumerate(list(D)[1:]):assert r[i*13:i*13+13] == list(zip(*D[k][:2])),k
check(tab(iv,"psyg13091-tbl-0001"),["55.17 (11.643)","52.42 (11.235)","30 (39.5)","34 (45.3)"])
check(tab(m,"psyg13101-tbl-0002"),["55.17 +- 11.473","52.41 +- 11.396","30 (39.5)","34 (45.3)"])
check(tab(iv,"psyg13091-tbl-0004"),["0.072 ","0.004 "])
check(tab(iv,"psyg13091-tbl-0005"),["0.710","0.937"])
check("\n".join(x.get("text","") for x in bio(m)),["OR: 2.20","1.13-4.26"])

registry={}
for f,ident,n in [("nctiii.json","NCT01278407",142),("nctiv.json","NCT02345213",160),("nctemre.json","NCT00855686",199)]:
    j=record(f); z=j["protocolSection"]
    assert z["identificationModule"]["nctId"]==ident
    assert z["designModule"]["enrollmentInfo"]["count"]==n
    registry[ident]={"randomized_or_enrolled":n,"primary":[v["measure"] for v in z["outcomesModule"]["primaryOutcomes"]]}
    if ident=="NCT01278407":
        q=[r for r in j["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"] if r["type"]=="PRIMARY"]
        keys=("change_MMSE","change_NPI2")
        for i,v in enumerate(q):
            numbers=[float(m["value"]) for m in v["classes"][0]["categories"][0]["measurements"]]
            assert numbers == a["phase_III_12wk"][keys[i]]
assert len(registry["NCT01278407"]["primary"])==2
assert len(registry["NCT02345213"]["primary"])==1 and "CIBIC-plus" in registry["NCT02345213"]["primary"][0]
print(json.dumps({"sha256":hashes,"registry":registry,"validated":["Chinese guideline p1480 and [60–65]",
    "Stinton accepted manuscript repeated interval","Emre NPI direction","Mori II trial CIBIC counts",
    "Ikeda III trial registered endpoints and primary values","Mori IV five rank tables and both baseline sources"]},
    ensure_ascii=False,indent=2))
