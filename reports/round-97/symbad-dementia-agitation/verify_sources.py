#!/usr/bin/env python3
"""Verify public source snapshot identities and compact aggregate-data anchors."""
import argparse
import hashlib
import html
import json
import re
import subprocess
import unicodedata
from pathlib import Path
import xml.etree.ElementTree as ET

arg=argparse.ArgumentParser()
arg.add_argument("--cache",required=True,type=Path)
args=arg.parse_args()
manifest=json.loads(Path(__file__).with_name("sources.json").read_text())
out={"cached":[],"manual_public_sources":[x["id"] for x in manifest["manual_public_sources"]]}

def normalize(s):
    s=unicodedata.normalize("NFKC",html.unescape(s))
    s=re.sub(r"[-–—−]","-",s)
    s=re.sub(r"[·∙]",".",s).replace("’","'").replace("\u0007","")
    return re.sub(r"\s+","",s).lower()

def match(t,terms,where):
    nt=normalize(t)
    for term in terms:
        if normalize(term) not in nt: raise AssertionError((where,term))

for u in manifest["cached"]:
    file=args.cache/u["filename"]
    b=file.read_bytes()
    h=hashlib.sha256(b).hexdigest()
    assert h==u["sha256"] and len(b)==u["bytes"], u["id"]
    c=u["kind"];anchors=0
    if c=="pdf":
        assert b.startswith(b"%PDF-")
        for page,terms in u["page_checks"].items():
            src=subprocess.check_output(["pdftotext","-layout","-f",page,"-l",page,str(file),"-"],text=True)
            match(src,terms,(u["id"],page));anchors+=len(terms)
    elif c=="registry":
        t=json.loads(b)["protocolSection"]
        assert t["identificationModule"]["nctId"]=="NCT03031184"
        assert t["designModule"]["enrollmentInfo"]=={"count":207,"type":"ACTUAL"}
        a=t["outcomesModule"]["primaryOutcomes"][0]
        match(" ".join(a.values()),["Cohen Mansfield Agitation Inventory","difference in the score at 12 weeks","Baseline, 6 weeks, 12 weeks"],u["id"])
        anchors=5
    elif c=="nlm":
        t=ET.fromstring(b)
        assert t.findtext(".//PMID")==u["pmid"]
        base=" ".join(" ".join(x.itertext()) for x in t.findall(".//AbstractText"))
        match(base,u["checks"],u["id"]);anchors=1+len(u["checks"])
    elif c=="crossref":
        t=json.loads(b)["message"]
        assert t["DOI"].lower()==u["doi"]
        anchors=1
    elif c=="html":
        t=re.sub(r"</?[a-zA-Z][^>]*>"," ",b.decode("utf8",errors="replace"))
        match(t,u["checks"],u["id"]);anchors=len(u["checks"])
    else: raise AssertionError(u["kind"])
    out["cached"].append({"id":u["id"],"sha256":h,"bytes":len(b),"anchors_passed":anchors})
print(json.dumps(out,ensure_ascii=False,indent=2))
