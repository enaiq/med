#!/usr/bin/env python3
"""Verify the captured source files and selected decisive printed/API fields."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

here = Path(__file__).parent
parser = argparse.ArgumentParser()
parser.add_argument("--cache", type=Path, default=here / "../raw")
parser.add_argument("--download", action="store_true",
                    help="Fetch missing files into cache; captured server bytes may have changed")
arg = parser.parse_args()
manifest = json.loads((here / "sources.json").read_text())["files"]
files = {}
for item in manifest:
    path = arg.cache / item["file"]
    if arg.download and not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        request = Request(item["url"], headers={"User-Agent": "Mozilla/5.0 (research source verifier)"})
        with urlopen(request, timeout=35) as r:
            path.write_bytes(r.read())
    data = path.read_bytes()
    assert len(data) == item["bytes"], path.name
    assert hashlib.sha256(data).hexdigest() == item["sha256"], path.name
    files[path.name] = path
def get_pdf(name, first, last=None):
    return subprocess.check_output(["pdftotext", "-f", str(first), "-l", str(last or first),
                                    "-layout", str(files[name]), "-"], text=True)
def normalized(s):
    return " ".join(s.split())
def check(content, values):
    content = normalized(content)
    for v in values:
        assert normalized(v) in content, v

def registry(name):
    d = json.loads(files[name+".json"].read_text())
    assert d["protocolSection"]["identificationModule"]["nctId"] == name
    return d

j = registry("NCT01922258")
s = next(x for x in j["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
         if "CGI-S" in x["title"])
assert s["type"] == "SECONDARY" and s["title"].startswith("Change in")
assert s["timeFrame"] == "From screening to week 12/early termination"
assert s["paramType"] == "MEAN" and s["dispersionType"] == "Standard Deviation"
assert [g["id"] for g in s["groups"]] == ["OG000", "OG001"]
assert [g["title"].split()[0] for g in s["groups"]] == ["Brexpiprazole", "Placebo"]
assert [c["value"] for c in s["denoms"][0]["counts"]] == ["131", "135"]
assert [(x["groupId"],x["value"],x["spread"]) for x in
        s["classes"][0]["categories"][0]["measurements"]] == [
            ("OG000","4.54","0.77"),("OG001","4.51","0.74")]
for n in ("NCT01862640","NCT03548584","NCT03620981"):
    registry(n)

check(get_pdf("fda-review.pdf",101),[
    "Study 331-12-284 Key Secondary Endpoint Results",
    "Mean CGI-S Score at Baseline (SD) 4.51 (0.74) 4.54 (0.77)",
    "Mean CGI-S Score at Week 12 (SD) 3.44 (1.11) 3.17 (0.92)",
    "LSM¹ Change from Baseline (SE) -1.02 (0.09) -1.32 (0.09)",
    "-0.31 (-0.55, -0.06)","0.0164",
])
check(get_pdf("china-guideline.pdf",4),["402 项","32 种","2.1.3","改善上均较安慰","不良反应方面与安慰剂相当"])
check(get_pdf("china-guideline.pdf",8),["[39] Lee D,Slomkowski M,Hefting N",
                                      "[40] Grossberg GT,Kohegyi E,Mergel V",
                                      "[41] Menegaz de Almeida A,Viana P,Marinheiro G"])
check(get_pdf("fda.pdf",32,34),["Table 15", "655", "388","4.16","4.75"])
h = files["huhn-bioc.json"].read_text()
check(h,["402 studies","32 antipsychotics","53 463","multi-episode schizophrenia"])
mar = ET.parse(files["PMID38763935.xml"])
author = mar.findall(".//Article/AuthorList/Author")
assert len(author)==7 and author[0].findtext("LastName")=="Marinheiro"
assert all(a.findtext("LastName")!="Viana" for a in author)
for i in (2,3,4):
    assert files[f"marinheiro{i}.png"].read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
print(json.dumps({"exact_hashes":len(files),"nct_records":4,
                  "verified_fields":["284 exactly labelled secondary plus n and four values",
                  "FDA Table26 baseline/week12/contrast and Table15 safety window markers",
                  "Chinese guideline pages 4/8 and numeric fingerprint",
                  "Huhn source population counts, Marinheiro author metadata, Springer image headers"]},
                 ensure_ascii=False,indent=2))
