#!/usr/bin/env python3
"""Audit the pinned public source versions; compare the six primary rows to JATS."""
import argparse
import hashlib
import json
import re
import subprocess
from pathlib import Path
from xml.etree import ElementTree as ET

ap=argparse.ArgumentParser()
ap.add_argument("--source-dir",type=Path,default=Path("raw"))
ap.add_argument("--strict-bytes",action="store_true")
A=ap.parse_args()
S=A.source_dir
D=Path(__file__).parent
META=json.loads((D/"sources.json").read_text())
J=json.loads((D/"inputs.json").read_text())
results={"downloaded":{},"anchors":{},"failures":[],"manual_targets":META["manual"]}
fail=results["failures"]


def need(condition,name):
    results["anchors"][name] = bool(condition)
    if not condition:
        fail.append(name)


def condensed(x):
    return re.sub(r"\s+","",x).replace("−","-").replace("–","-")


def all_text(x,*fragments):
    return all(condensed(fragment) in condensed(x) for fragment in fragments)


def pdf(name, start, stop=None):
    return subprocess.check_output(["pdftotext","-layout","-f",str(start),"-l",
        str(stop or start),str(S/name),"-"],text=True)


def text(n):
    return "".join(n.itertext()) if n is not None else ""


for file, item in META["downloaded"].items():
    p=S/file
    if not p.is_file():
        fail.append(f"missing {file}")
        continue
    data=p.read_bytes()
    h=hashlib.sha256(data).hexdigest()
    results["downloaded"][file]={"sha256":h,"bytes":len(data),"exact":h==item["sha256"]}
    if A.strict_bytes and h != item["sha256"]:
        fail.append(f"changed file: {file}")
if fail:
    print(json.dumps(results,ensure_ascii=False,indent=2))
    raise SystemExit(1)

cn=(S/"cndoi2.html").read_text()
ld=re.search(r'<script[^>]*type="application/ld\+json"[^>]*>(.*?)</script>',cn,re.S).group(1)
ld=json.loads(ld)
need(all_text(ld["abstract"], "233例", "加兰他敏组110例", "多奈哌齐组108例",
    "76%)比多奈哌齐组(58%)", "得分小于20分(P=0.015)", "P=0.098", "P=0.035",
    "多奈哌齐(基线发生频率为14%,16周10%)", "优于加兰他敏(基线23%,16周22%;P=0.012)"),
    "Chinese publisher abstract: sample, threshold, language and nighttime direction")

csr1=pdf("csr.pdf",1)
csr3=pdf("csr.pdf",3)
need(all_text(csr1,"CR005803","March 26, 2004 - February 4, 2005","233 cases",
    "198 cases completed the trial and 35 cases were withdrawn"),"CSR trial identity and flow, page 1")
need(all_text(csr3,"(58%, 39% and 24%", "(49%, 35% and 18%", "scores greater than 20 points",
    "group (78%)", "(58%) (p = 0.015)", "5.4±6.4 and 4.0±7.3",
    "superior to donepezil in improving night-time behavior disturbances (p = 0.012)"),
    "CSR impossible nested threshold, primary means and nighttime direction, page 3")

reg=json.loads((S/"register.json").read_text())["protocolSection"]
need(reg["identificationModule"]["orgStudyIdInfo"]["id"]=="CR005803" and
    reg["identificationModule"]["nctId"]=="NCT00645190",
    "ClinicalTrials.gov study identity")
need(reg["designModule"]["enrollmentInfo"]=={"count":215,"type":"ACTUAL"} and
    all_text(reg["outcomesModule"]["secondaryOutcomes"][0]["measure"],"78% responder rate","58% responder rate") and
    reg["statusModule"]["studyFirstPostDateStruct"]["date"]=="2008-03-27",
    "ClinicalTrials.gov enrollment, posted date, secondary outcome")

en=ET.parse(S/"english.xml").getroot()
t=en.find(".//table-wrap[@id='t2-ndt-8-571']")
parsed={}
current=""
for row in t.findall(".//tbody/tr"):
    cells=[text(c).strip() for c in row]
    if len(cells)==1:
        current=cells[0].lower()
    elif cells[0]=="Week 16":
        parsed[current]=[float(v.strip()) for v in cells[1].split("±")+cells[2].split("±")+cells[3:]]
need(parsed==J["english2012_FAS_table2_week16_domain_endpoint"],
    "2012 primary JATS: all 30 week-16 numeric fields")
p4=pdf("english.pdf",4)
p5=pdf("english.pdf",5)
need(all_text(p4,"76% [n = 78]", "58% [n = 60]", "P = 0.015", "Galantamine", "2.4 ± 2.0", "3.0 ± 2.2",
    "0.449", "0.420", "0.035"), "2012 official PDF page 4")
need(all_text(p5,"82%","78%","58%","49%","39%","35%","24%","18%","51 (44)","54 (47)"),
    "2012 official PDF page 5: original plotted percentages and safety counts")

nma=ET.parse(S/"nma2025.xml").getroot()
pars=" ".join(text(p) for p in nma.findall(".//p"))
need(all_text(pars,"investigations that were not RCTs",
    "included 23 randomized controlled trials"), "Liu NMA declares RCT-only and 23 total")
nma_rows=[[text(i).strip() for i in row] for row in nma.find(".//table-wrap[@id='tab2']").findall(".//tbody/tr")]
churow=next(row for row in nma_rows if row[0].startswith("Chu et al."))
hongrow=next(row for row in nma_rows if row[0].startswith("Hong et al."))
need(len(nma_rows)==23 and churow[4:6]==["33","19"] and condensed(churow[-2])=="24months"
    and hongrow[4]=="110108" and condensed(hongrow[-2])=="16weeks",
    "Liu NMA table 2: two specified rows and 23 trial rows")

def split_number_cell(n):
    raw=(n.text or "")+"".join(" "+text(a)+" "+(a.tail or "") for a in n)
    return [int(x.replace(",","")) for x in re.findall(r"[0-9][0-9,]*",raw)]


parts=[[re.sub(r"\s+"," ",text(tr[0]).strip()),split_number_cell(tr[4]),split_number_cell(tr[5])]
       for tr in nma.find(".//table-wrap[@id='tab2']").findall(".//tbody/tr")]
need(parts==J["liu2025_nma"]["table2_n_columns_all_rows"],
    "Liu NMA each printed experimental/comparator count in all 23 rows")
sims_root=ET.parse(S/"sims.xml").getroot()
narrative=" ".join(text(p) for p in sims_root.findall(".//p"))
need(all_text(narrative,"Among 1736 randomized participants","1182","low/medium tau pathology"),
    "Sims 2023 JAMA primary abstract: 1,182 low/medium tau inside 1,736")
simsreg=json.loads((S/"simsreg.json").read_text())["resultsSection"]["baselineCharacteristicsModule"]
combined=[int(q["value"]) for q in simsreg["denoms"][0]["counts"]]
tau=next(m for m in simsreg["measures"] if m["title"]=="Screening Tau Category")
low=[int(q["value"]) for q in tau["classes"][0]["categories"][0]["measurements"]]
need(low==[588,594,1182] and combined==[860,876,1736],
    "Sims ClinicalTrials.gov results: baseline tau category nested in same two randomized arms")


chu=ET.parse(S/"chu.xml").getroot()
paper=next(x for x in chu.findall(".//PubmedArticle") if x.findtext(".//PMID")=="17313606")
need(all_text(text(paper.find(".//Abstract")),"A historical control group (n = 19)",
    "33 and 32 subjects had completed a 1-year and 2-year follow up, respectively"),
    "Chu 2007 original abstract: historical controls and 1/2 year counts")

mem=ET.parse(S/"mem2015-abs.xml").getroot()
need(all_text(text(mem.find(".//Abstract")),"post hoc analysis","week 24",
    "One hundred sixty-seven AD patients","four subscales"),
    "Zhang 2015 original abstract: original distinct trial/memory domains")
iq=pdf("iqwig.pdf",41,43)
need(all_text(iq,"Gesamtzahl der randomisierten Teilnehmer: 233","n = 110",
    "n = 108","Hong 2006","-0.20"),
    "IQWiG table 10 and original-randomized vs analyzed denominators")
cr=json.loads((S/"crossref.json").read_text())["message"]
need(cr["DOI"]=="10.1177/08919887261470005" and
    any(d["URL"].endswith("10.1177/08919887261470005") for d in cr["link"]),
    "SAGE review Crossref registered DOI and published source link; table checked manually")

print(json.dumps(results,ensure_ascii=False,indent=2))
if fail:
    raise SystemExit(1)
