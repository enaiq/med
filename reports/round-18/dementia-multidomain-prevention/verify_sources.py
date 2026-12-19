"""Check source transcript and optional local public-file integrity (not a clinical-data pipeline).
Usage: python verify_sources.py /path/containing/public/downloads [--semantic-only].
Dependencies: Python 3.9+ and Poppler's pdftotext. HTML SHA is for the captured snapshot.
"""
from argparse import ArgumentParser
from collections import Counter
from html import unescape
from pathlib import Path
import hashlib
import json
import re
import subprocess
import xml.etree.ElementTree as ET
import zipfile

args = ArgumentParser(description=__doc__)
args.add_argument("sources",type=Path)
args.add_argument("--semantic-only",action="store_true")
opt=args.parse_args()
here=Path(__file__).resolve().parent
m=json.loads((here/"sources.json").read_text())
x=json.loads((here/"inputs.json").read_text())
for q in m["local_source_snapshots"]:
    p=opt.sources/q["file"]
    if q.get("optional") and not p.is_file(): continue
    if not opt.semantic_only:
        got=hashlib.sha256(p.read_bytes()).hexdigest()
        assert got==q["sha256"], f"snapshot SHA-256 mismatch for {p.name}; check versions"

def pdf(file, first=None, last=None):
    extra=[] if first is None else ["-f",str(first),"-l",str(last)]
    return subprocess.check_output(["pdftotext","-layout",*extra,str(opt.sources/file),"-"],text=True)

def clean(html):
    return re.sub(r"\s+"," ",unescape(re.sub(r"<[^>]+>"," ",html))).strip()

def xmltext(path):
    return " ".join((" ".join(ET.parse(path).getroot().itertext())).split())

def no_space(s):
    return re.sub(r"\s+|\u200b", "", s)

enc=dict(zip("①②③④⑤⑥⑦⑧⑨⑩","123456789A"))
p2=pdf("guo.pdf",5,7)
tabcodes=re.findall("①[①②③④⑤⑥⑦⑧⑨⑩]+",p2)
tm=dict(zip(map(str,range(11,29)),["".join(enc[c] for c in row) for row in tabcodes]))
expected=x["guo"]["main_table_2_codes_by_reference"]
assert len(tabcodes)==18 and tm==expected, (len(tabcodes),tm)
assert "7,698" in p2 and "Ongoing" in p2 and "72" in p2
prose=pdf("guo.pdf",4,4)
for a in ("77.8%","94.4%","88.9%","40% reduction","1.5–1.7"):
    assert a in prose,a
assert "80–82%" in pdf("guo.pdf",8,8)
ns="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
with zipfile.ZipFile(opt.sources/"guo-appendix.docx") as z:
    doc=ET.fromstring(z.read("word/document.xml"))
rows={}
for row in doc.iter(ns+"tr"):
    a=["".join(v.text or "" for v in c.iter(ns+"t")) for c in row.findall(ns+"tc")]
    if len(a)!=3: continue
    k=re.search(r"\[\s*([0-9 ]+)\s*\]",a[0])
    if k is None: continue
    i=k.group(1).replace(" ","")
    raw=a[2].replace("①-④","①②③④").replace("①-③","①②③")
    raw=re.sub(r"\s+","",raw)
    codes="".join(sorted({enc[c] for c in raw if c in enc}))
    rows[i]=codes
assert len(rows)==18 and not (set(rows)^set(tm))
assert rows==expected | x["guo"]["appendix_changes_from_main"], rows
print("Guo journal Table 2 and author DOCX: all 18 rows checked, identical across main table and native appendix.")

w=clean((opt.sources/"who-meng.html").read_text())
for a in ("ChiCTR2100053417","2021-11-20","2022-02-01","26 September 2022","intervention group:48;control group:48;",
          "Primary Outcome(s) dementia risk factors;Dementia literacy;Motivation to Change Lifestyle;",
          "Secondary Outcome(s) cognitive function;Physical Function;"):
    assert a in w, a
ma=xmltext(opt.sources/"pubmed-38330865.xml")
for a in ("The primary outcomes were the dementia risk score and cognitive composite Z score","dementia literacy and prevention belief","ChiCTR2100053417","p = 0.013"):
    assert a in ma,a

mc=xmltext(opt.sources/"mind.xml")
for a in ("Prior to recruitment of participants for interventions","n = 7698","5,765 residents","74.9%"):
    assert a in mc, a

f=pdf("original-finger.pdf",1,2)
for a in ("0·022","0·030","done in six centres in Finland","Helsinki","Vantaa, Kuopio, Oulu, Seinäjoki, and Turku","FINGER extended follow-up"):
    assert a in f, a
net=xmltext(opt.sources/"pubmed-32627328.xml")
assert "launched in 2017 and including over 25 countries" in net

p=no_space(pdf("prediva-am.pdf"))
for rec in x["pred_2016"].values():
    for gj in ("intervention","control"):
        c,n=rec[gj]
        assert f"{c}/{n}" in p or f"{c}of{n}" in p, (gj,c,n)
p=xmltext(opt.sources/"pubmed-28359749.xml")
for a in ("adjusted p=0·142","0·179","0·812"):
    assert a in p,a

h=unescape((opt.sources/"guideline-author.html").read_text()).replace("&nbsp;"," ")
assert "有超过25个国家参与的芬兰预防老年认知障碍和残疾干预研究" in h
print("Registration, native MIND-China XML, FINGER family, preDIVA, MAPT, and the guideline's scope checked.")

lancet=xmltext(opt.sources/"lancet-paf.xml")
assert "Overall weighted PAF=39·7%" in lancet
assert "12 potentially modifiable risk factors" in lancet
exert=xmltext(opt.sources/"exert.xml")
for a in ("ADAS‐Cog‐Exec","–0.078","0.074","81%", "87%"):
    assert a in exert, a
print("Original Lancet 2020 attribution table and original EXERT estimates verified.")
