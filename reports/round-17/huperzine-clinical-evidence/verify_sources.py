#!/usr/bin/env python3
"""Original-source identifiers, hashes and text backcheck (Poppler and LibreOffice)."""
import hashlib
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from xml.etree import ElementTree as ET

B=Path(__file__).parent
M=json.loads((B/"sources.json").read_text(encoding="utf-8"))

def slim(x):
    x=x.replace("–","-").replace("−","-").replace("\u00ad","").replace("’","'")
    return re.sub(r"\s+","",x).lower()

def check(txt,tokens,group):
    norm=slim(txt)
    for a in tokens:
        assert slim(a) in norm,(group,a)

def pdf(p,*opt):
    return subprocess.check_output(["pdftotext","-layout",*opt,p,"-"],text=True)

def main():
    if len(sys.argv)!=2:
        raise SystemExit("python3 verify_sources.py SOURCE_DIR")
    d=Path(sys.argv[1]).resolve()
    for r in M["files"]:
        if "sha256" in r:
            assert hashlib.sha256((d/r["filename"]).read_bytes()).hexdigest()==r["sha256"],r["filename"]
    tree=ET.parse(d/"zh-abstract.xml")
    a=next(n for n in tree.findall(".//MedlineCitation") if n.findtext("PMID")=="12181083")
    p=" ".join("".join(k.itertext()) for k in a.findall(".//AbstractText"))
    check(p,["15 centers","n = 100","n = 102","32.75%","70% of the patients","1 approximately 3 points",
             "59.2% and 40.6%","70.0% and 36.3%"],"primary abstract")
    check(pdf(d/"review2013.pdf","-f","4","-l","4"),
        ["two individual trials","demonstrated there were no statistical differences between","Huperzine A and placebo [16,21]"],"PLOS p4")
    with tempfile.TemporaryDirectory(prefix="hup-check-") as out:
        path=Path(out)
        subprocess.run(["soffice","-env:UserInstallation="+(path/"profile").as_uri(),"--headless",
            "--convert-to","pdf","--outdir",out,d/"review2013-s005.doc"],check=True,capture_output=True)
        ts=pdf(path/"review2013-s005.pdf")
    check(ts,["Measured by ADAS-Cog at 6 weeks","MD -1.54 [-5.86, 2.78]","Measured by ADAS-Cog at 12 weeks",
              "MD -5.36 [-7.04, -3.68]","202","Zhang 2002[21]","MD -2.56 [-4.11, -1.01]","MD -1.58 [-3.31, 0.15]"],"PLOS native S2")
    check(pdf(d/"review2025.pdf"),["59.2%","vs 40.6%","70.0% vs 36.3%","Xu et al.","131 pts",
                                  "in mice"],"review2025")
    check(pdf(d/"ann300.pdf"),["完成300例受试者入组","继续开展临床试验"],"company announcement")
    print("Original hashes, full primary abstract, native PLOS Table S2, review and clinical-enrollment anchors: OK")

if __name__=="__main__":
    main()
