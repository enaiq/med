#!/usr/bin/env python3
"""Recompute aggregate evidence; optional raw checks: python verify.py --originals DIR."""
import argparse
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from hashlib import sha256
import json
from math import comb, erfc, sqrt
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET
data=json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
b=data["observations"]["baseline"]
f=data["observations"]["followup"]
h,l,t=b["endoscopy_high"],b["endoscopy_nonhigh"],b["events_total"]
def per1000(x,n):
    return (Decimal(x*1000)/Decimal(n)).quantize(Decimal(".1"),rounding=ROUND_HALF_UP)
def candidate(num, den, p):
    return per1000(num,den)==Decimal(str(p))
splits=[(x,t-x) for x in range(t+1) if candidate(x,h,b["reported_high_per_1000"]) and candidate(t-x,l,b["reported_nonhigh_per_1000"])]
assert splits==[(6,6)]
assert candidate(t,h+l,b["reported_overall_per_1000"])
def pearson(a,n1,c,n2,continuity=False):
    p=(a+c)/(n1+n2)
    d=abs(a/n1-c/n2)-(0.5*(1/n1+1/n2) if continuity else 0)
    z=max(0,d)/sqrt(p*(1-p)*(1/n1+1/n2))
    return erfc(z/sqrt(2))
a,c=splits[0]
weights=[comb(l,i)*comb(h,t-i) for i in range(t+1)]
fisher=Fraction(sum(w for w in weights if w<=weights[c]),sum(weights))
control=pearson(b["comparison_control_esophageal_cancer_high"],h,b["comparison_control_esophageal_cancer_nonhigh"],l)
assert round(control,3)==b["comparison_control_reported_p"]
assert sum(b["site_pathology_counts"])-b["both_sites_count"]==b["positive_distinct"]
assert round(100*b["overall_early_stage"]/b["positive_distinct"],1)==82.6
print("Major complications (non-high / high):", (c,l),(a,h), "Fisher", float(fisher), "Pearson", pearson(c,l,a,h), "Yates", pearson(c,l,a,h,True))
print("Internal baseline control Pearson:",control)
assert sum(f["all_eligible"])==234635 and sum(f["questionnaires"])==149393
print("Questionnaire coverage (%):", [round(100*x/y,4) for x,y in zip(f["questionnaires"],f["all_eligible"])])
assert sum(f["flow_nonhigh_screen_pp_components"])==f["flow_pp"][2]
assert sum(f["flow_pp"])==f["reported_pp_total"]
print("Non-high-risk screening PP count difference (table 3 vs flow):",
      [b-a for a,b in zip(f["flow_nonhigh_screen_pp_components"],f["table3_nonhigh_screen_pp_components"])],
      "total",sum(f["table3_nonhigh_screen_pp_components"])-f["flow_pp"][2])
parser=argparse.ArgumentParser()
parser.add_argument("--originals",type=Path)
args=parser.parse_args()
if args.originals:
    def get(name,key,field):
        b=(args.originals/name).read_bytes()
        assert sha256(b).hexdigest()==data["sources"][key][field]
        return b
    bx=get("PMC7686770.1.xml","primary_baseline","sha256_xml")
    xp=" ".join(" ".join(x.itertext()) for x in ET.fromstring(bx).findall(".//body//p"))
    for anchor in ("0.5 per 1000","0.2 per 1000","A total of 12 cases"):
        assert anchor in xp
    def pdf(b):
        return subprocess.check_output(["pdftotext","-layout","-","-"],input=b).decode().split(chr(12))
    sap=pdf(get("S0016508524057895-mmc2.pdf","supplemental_protocol","sha256"))
    assert "underwent questionnaire survey will be included" in " ".join(sap[17].split())
    fst=pdf(get("Effect-of-an-Endoscopy-Screening.pdf","primary_followup","sha256_pdf_copy"))
    for anchor in ("33418","10599","22819"): assert anchor in fst[3]
    for anchor in ("10,604","22,852"): assert anchor in fst[11]
    print("Original XML and two PDF anchor checks passed")
