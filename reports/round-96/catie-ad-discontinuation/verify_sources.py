#!/usr/bin/env python3
"""Verify source snapshot fingerprints and minimal primary-statistic anchors."""
import argparse
import hashlib
import html
import json
from pathlib import Path
import re
import subprocess
import unicodedata
import xml.etree.ElementTree as ET

arg=argparse.ArgumentParser()
arg.add_argument("--cache",type=Path,required=True)
args=arg.parse_args()
manifest=json.loads(Path(__file__).with_name("sources.json").read_text())
out={"cached":[],"publisher_pdf_manual":[x["id"] for x in manifest["manual_public_sources"]]}

def normalize(text):
    t=unicodedata.normalize("NFKC",html.unescape(text))
    t=re.sub(r"(?<=\d)士(?=\d)", "±", t)  # inspected PDF font mapping
    return re.sub(r"\s+", "", t).lower().replace("−","-").replace("–","-").replace("—","-")

def assert_anchors(text,anchors,where):
    t=normalize(text)
    for exact in anchors:
        if normalize(exact) not in t: raise AssertionError((where,exact))

for item in manifest["cached"]:
    p=args.cache/item["filename"]
    b=p.read_bytes()
    sha=hashlib.sha256(b).hexdigest()
    assert sha==item["sha256"] and len(b)==item["bytes"], item["id"]
    kind=item["kind"]; anchors=0
    if kind=="pdf":
        assert b.startswith(b"%PDF-")
        for page,check in item["page_checks"].items():
            body=subprocess.check_output(["pdftotext","-layout","-f",page,"-l",page,str(p),"-"],text=True)
            assert_anchors(body,check,f"{item['id']}:{page}");anchors+=len(check)
    elif kind=="pubmed":
        root=ET.fromstring(b)
        nodes={item.findtext(".//PMID"):item for item in root if item.findtext(".//PMID")}
        assert set(nodes)=={"17035647","12908661","18519523"}
        assert_anchors(" ".join("".join(x.itertext()) for x in nodes["17035647"].findall(".//AbstractText")),
                       ["421 outpatients","8.1 weeks","26.7 weeks","P=0.009","P=0.22"],item["id"])
        assert nodes["18519523"].findtext(".//ArticleId[@IdType='doi']")=="10.1176/appi.ajp.2008.07111779"
        assert_anchors(nodes["12908661"].findtext(".//ArticleTitle"),["Alzheimer's disease trial"],item["id"])
        assert {a.get("RefType") for a in nodes["17035647"].findall(".//CommentsCorrections")}=={"CommentIn"}
        anchors=8
    elif kind=="pmids":
        root=ET.fromstring(b)
        assert [el.findtext(".//PMID") for el in root]==item["expected_pmids"]
        anchors=len(item["expected_pmids"])
    elif kind=="registry":
        j=json.loads(b);r=j["protocolSection"]
        assert r["identificationModule"]["nctId"]=="NCT00015548"
        assert r["designModule"]["enrollmentInfo"]["count"]==450
        assert r["designModule"]["designInfo"]["allocation"]=="RANDOMIZED"
        assert r["statusModule"]["studyFirstPostDateStruct"]["date"]=="2001-04-23"
        assert not j["hasResults"] and "outcomesModule" not in r
        anchors=6
    elif kind=="html":
        t=re.sub(r"<[^>]+>"," ",b.decode())
        assert_anchors(t,item["checks"],item["id"]);anchors=len(item["checks"])
    elif kind=="crossref":
        z=json.loads(b)["message"]
        assert z["DOI"]=="10.1056/nejmoa061240"
        assert not any(z.get(k) for k in ("relation","update-to","updated-by"))
        anchors=4
    else: raise AssertionError(kind)
    out["cached"].append({"id":item["id"],"sha256":sha,"bytes":len(b),"anchors_passed":anchors})
print(json.dumps(out,ensure_ascii=False,indent=2))
