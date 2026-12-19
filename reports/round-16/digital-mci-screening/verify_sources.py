#!/usr/bin/env python3
"""Verify PDF/JATS/DOCX provenance and anchors. Needs Python 3 and pdftotext."""
import hashlib
import json
import re
import subprocess
import sys
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

P=Path(__file__).parent
M=json.loads((P/"sources.json").read_text(encoding="utf-8"))

def normalize(s):
    s=s.replace("−","-").replace("–","-").replace("—","-").replace("\u00ad","")
    return re.sub(r"\s+", "",s)

def find(t,w,where):
    x=normalize(t)
    for p in w:
        assert normalize(p) in x, (where,p)

def pdf(d,f,p,anchors):
    x=subprocess.check_output(["pdftotext","-layout","-f",str(p),"-l",str(p),d/f,"-"],text=True)
    find(x,anchors,f)

def main():
    if len(sys.argv)!=2:
        raise SystemExit("python3 verify_sources.py SOURCE_DIRECTORY")
    dd=Path(sys.argv[1])
    for f in M["files"]:
        if "sha256" in f:
            actual=hashlib.sha256((dd/f["filename"]).read_bytes()).hexdigest()
            assert actual==f["sha256"], f["filename"]
    pdf(dd,"consensus.pdf",5,["推荐意见","SCS","社区大规模人群"])
    pdf(dd,"consensus.pdf",6,["2367", "9099","251","BABRI","AMSE","EOmc","SCS"])
    pdf(dd,"eo-main.pdf",3,["196 were verified to have received ≤6","1081","827"])
    pdf(dd,"eo-main.pdf",11,["validation set comprised 248 participants","2/73","20/175","0.912","84.9%","85.1%","7.90"])
    ej=ET.parse(dd/"eo-xml")
    t=ej.find(".//table-wrap[@id='table3']")
    find("".join(t.itertext()),["TM-Acc6","5.903 (0.0477-43.469)",".47"],"EO table3")
    with zipfile.ZipFile(dd/"eo-flow.docx") as z:
        a=ET.fromstring(z.read("word/document.xml"))
        ns="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
        alltext="".join(t.text or "" for t in a.iter(ns+"t"))
        find(alltext,["Fuzhou city","less than six years","1,584","1,081","827 participants"],"author App 1 prose")
        img=z.read("word/media/image1.png")
        sha=next(s["image_sha256"] for s in M["files"] if "image_sha256" in s)
        assert hashlib.sha256(img).hexdigest()==sha
    px=ET.parse(dd/"upstream-pubmed.xml")
    rows={}
    for rec in px.findall("PubmedArticle"):
        id=rec.findtext("MedlineCitation/PMID")
        rows[id]=" ".join("".join(p.itertext()) for p in rec.findall(".//AbstractText"))
    find(rows["37482999"],["N = 98","N = 42","N = 80","N = 31","0.793","0.671","0.657","0.803","0.903","0.945","0.700","0.986"],"SCS official PubMed")
    find(rows["36633098"],["n = 43","n = 99","0.88","86%","80%","0.78","89%","63%"],"AMES official PubMed")
    find(rows["33493465"],["0.730","0.671-0.789","0.630","0.780","0.906","0.894-0.917"],"BABRI official PubMed")
    print("Consensus and publisher PDF/JATS/DOCX hashes, original flow-image hash, and five papers' core cells: OK")

if __name__=="__main__":
    main()
