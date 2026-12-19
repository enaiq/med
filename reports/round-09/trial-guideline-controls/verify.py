#!/usr/bin/env python3
"""Check aggregate scope and the table-header negative control."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import xml.etree.ElementTree as ET

def verify(d):
    a=d["dawna1"]
    assert sum(a["actual_randomized"])==361
    assert sum(a["actual_treated"])==360
    assert a["actual_randomized"][1]==a["actual_treated"][1]==120
    assert [o["medians"][1] for o in a["first_endpoints"]]==[7.2,7.7,14.2]
    assert a["first_endpoints"][0]["medians"]+[a["first_endpoints"][0]["hr"]]==a["guideline_pos_ctrl"]
    p=d["prime"]
    assert [p["definitive_hrp"][i]+p["hr_unknown"][i] for i in (0,1)]==p["pooled_hrp_or_unknown"]
    assert [p["hrd"][i]+p["pooled_hrp_or_unknown"][i] for i in (0,1)]==p["itt"]
    assert sum(p["pooled_hrp_or_unknown"])==127 and sum(p["definitive_hrp"])==85
    assert sum(p["observed_primary_events_by_arm"])==209
    pct=100*sum(p["hr_unknown"])/sum(p["pooled_hrp_or_unknown"])
    assert round(pct,2)==33.07
    print("DAWNA-1: randomized 361, treated 360, control endpoints 7.2 / 7.7 / 14.2 months.")
    print(f"PRIME: pooled 127, known HRp 85, indeterminate 42 ({pct:.6f}% of pooled).")
    print("Separate PRIME outcomes: PFS",p["primary_pfs"],"TFST",p["secondary_tfst"])

def verify_xml(d,file):
    info=d["prime"]["negative_screen_review"]
    b=file.read_bytes()
    assert sha256(b).hexdigest()==info["sha256"]
    xml=ET.fromstring(b)
    table=xml.find(".//table-wrap[@id='tbl2']/table")
    txt=lambda x:" ".join("".join(x.itertext()).split())
    headers=list(table.findall("thead/tr")[1])
    endpoints=[txt(x) for x in headers]
    assert endpoints==info["headers"]
    prime_row=next(row for row in table.findall("tbody/tr") if "PRIME" in txt(row))
    estimate_columns=[txt(x) for x in list(prime_row)[-len(endpoints):]]
    only=[k for k,v in zip(endpoints,estimate_columns) if "29.2" in v and "11.9" in v]
    assert only==[info["column_for_29_2_11_9"]]==["TFST"]
    print("Original ESMO Open XML: matching values appear only in the TFST column.")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--esmo-xml",help="path to locally saved PMC11613435.1.xml",type=Path)
    args=p.parse_args()
    d=json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    verify(d)
    if args.esmo_xml:
        verify_xml(d,args.esmo_xml)
