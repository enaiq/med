#!/usr/bin/env python3
"""Offline source checks against raw originals, with optional public downloads."""
from argparse import ArgumentParser
from html.parser import HTMLParser
from pathlib import Path
import hashlib
import json
import re
import subprocess
from urllib.request import urlopen, Request
import xml.etree.ElementTree as ET

here=Path(__file__).parent
p=ArgumentParser()
p.add_argument("--cache",type=Path,default=here/"../raw")
p.add_argument("--download",action="store_true")
a=p.parse_args()
F={}
for item in json.loads((here/"sources.json").read_text())["files"]:
    fn=a.cache/item["file"]
    if a.download and not fn.exists():
        fn.parent.mkdir(parents=True,exist_ok=True)
        req=Request(item["url"],headers={"User-Agent":"Mozilla/5.0 (research reproducibility)"})
        with urlopen(req,timeout=35) as response:
            fn.write_bytes(response.read())
    data=fn.read_bytes()
    assert len(data)==item["size"] and hashlib.sha256(data).hexdigest()==item["sha256"],fn
    F[fn.name]=fn

def check(s,*terms):
    s=" ".join(s.split())
    for x in terms:
        assert " ".join(x.split()) in s, x

class HTML(HTMLParser):
    def __init__(self):
        super().__init__()
        self.parts=[]
    def handle_data(self,s):
        self.parts.append(s)

html=HTML()
html.feed(F['china.html'].read_text(encoding='utf-8'))
t=" ".join(html.parts)
check(t,"与安慰剂比","45.6%","43.5%","33.3%","10.1176/appi.ajp.2011.08121844","Maglione","2.46分")
z=" ".join(ET.parse(F["roc-euro.xml"]).getroot().itertext())
check(z,"18081622","naturalistic","58 consecutive outpatients","43.5%","45.6%","33.3%")

def passages(fn):
    return [x["text"] for x in json.loads(F[fn].read_text())[0]["documents"][0]["passages"]]
pat=passages("patel-bioc.json")
tab1=next(s for s in pat if "SymptomPresentTotal" in s)
tab2=next(s for s in pat if "RisperidoneContinued" in s)
check(tab1,"Sleep 47 42.7 41.3 42.9 47.4 0.90","Appetite 29 26.4 43.2 30 66.7 0.19",
      "Sleep* 20 18.2 47.8 17.6 33.3 0.04","Appetite 18 16.4 41.3 41.7 66.7 0.61")
check(tab2,
      "Sleep Absent 15 / 49 20 / 32 0.27 Mild 3 / 14 3 / 6 Severe 5 / 7 1 / 2",
      "Appetite Absent 12 / 39 14 / 24 0.33 Mild 8 / 19 4 / 9 Severe 3 / 12 6 / 7",
      "Sleep Absent 18 / 59 20 / 33 0.56 Mild 3 / 8 2 / 4 Severe 2 / 3 2 / 3",
      "Appetite Absent 21 / 56 22 / 34 0.40 Mild 1 / 11 2 / 6 Severe 1 / 3 0 / 0")
check(" ".join(pat),"4/20 with sleep problems","43/90 without sleep problems","p < .001")
vig=passages("vigen-bioc.json")
check(" ".join(vig),"-2.67 (-3.52,1.82) -0.21 (-1.89,1.46) 0.004","retrospective chart review of 58")
deva=passages("deva-bioc.json")
check(" ".join(deva),"Mantel-Haenszel","24 of 40 patients","23 of 70","13 of 27","2 of 13")

adad=json.loads(F['NCT00417482.json'].read_text())
assert adad['protocolSection']['designModule']['enrollmentInfo']['count']==180
rr=adad['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
for s,n,e in zip(rr[:2], [[32,38,40],[13,27]], [[15,8,24],[2,13]]):
    assert [int(x['value'])for x in s['denoms'][0]['counts']]==n
    assert [int(x['value'])for x in s['classes'][0]['categories'][0]['measurements']]==e
d=" ".join(ET.parse(F['plos.xml']).getroot().itertext())
check(d,"10.9","20.1","1.7","12 Month Assessment Data")
def pdf(f):
    return subprocess.check_output(["pdftotext","-layout",str(F[f]),"-"],text=True)
check(pdf("dartregistry.pdf"),"The primary outcome will be cognitive change on the Severe Impairment Battery.")
check(pdf("npi-manual.pdf"),"domain score = frequency x severity","A total NPI score can be calculated")
print(json.dumps({"exact_hashes":len(F),"fact_checks":["Guideline and original Rocca abstract numbers",
    "Patel 4 source rows in each table and exact time-window wording",
    "Vigen table3 and source citing Rocca",
    "ADAD headcounts, endpoint records and statistical methods",
    "DART originally specified SIB and NPI source rules"]},indent=2))
