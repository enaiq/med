#!/usr/bin/env python3
"""Verify downloaded domestic journal PDF digest and page-level reference anchors. Requires Poppler."""
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
import unicodedata
from xml.etree import ElementTree as ET
from zipfile import ZipFile

if len(sys.argv) not in (2,3):
    raise SystemExit("python verify_sources.py /path/to/military2026.pdf [/path/to/liang-app1.docx]")

doc=Path(sys.argv[1])
L=json.loads(Path(__file__).with_name("sources.json").read_text())["sources"]
s=L[0]
data=doc.read_bytes()
digest=sha256(data).hexdigest()
assert data.startswith(b"%PDF-")
assert digest==s["sha256"], (digest,s["sha256"])
count=int(re.search(r"^Pages:\s+(\d+)",subprocess.check_output(["pdfinfo",str(doc)],text=True),re.M)[1])
assert count==4
pages={}
for n, needles in s["anchors"].items():
    x=subprocess.check_output(["pdftotext","-f",n,"-l",n,"-raw",str(doc),"-"],text=True)
    x=re.sub(r"\s+","",unicodedata.normalize("NFKC",x))
    page={key:key in x for key in needles}
    assert all(page.values()), (n,page)
    pages[n]=page

out={"S1":{"sha256":digest,"page_count":count,"page_level_checks":pages}}
if len(sys.argv)==3:
    a=L[-1]
    assert a["id"]=="S13"
    appendix=Path(sys.argv[2])
    dig=sha256(appendix.read_bytes()).hexdigest()
    assert dig==a["sha256"], (dig,a["sha256"])
    W="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    with ZipFile(appendix) as z:
        imagehash=sha256(z.read(a["image_member"])).hexdigest()
        assert imagehash==a["image_sha256"]
        docx=ET.fromstring(z.read("word/document.xml"))
    rows={}
    for tr in docx.iter(W+"tr"):
        cells=["".join(t.text or "" for t in c.iter(W+"t")) for c in tr.findall(W+"tc")]
        if not cells:
            continue
        for ref,mark in {"Kwok et al [29]":"Self-Guided","Han et al [52]":"Self-Guided",
                          "Yuan et al [49]":"(ZBI)","Xie et al [46]":"24 weeks"}.items():
            if ref in cells[0]:
                rows[ref]=any(mark in c for c in cells[1:])
    assert len(rows)==4 and all(rows.values()), rows
    out["S13"]={"sha256":dig,"table_S2_anchors":rows,"guidance_figure_member":a["image_member"],
                "image_sha256":imagehash,"figure_membership_visual_read_requires_renderer":True}
out["web_sources_as_recorded_in_manifest_not_tested_by_this_script"]=[
    {"id":j["id"],"method":j["verified_via"],"url":j["url"]} for j in L[1:] if j["id"] not in out]
print(json.dumps(out,ensure_ascii=False,indent=2))
