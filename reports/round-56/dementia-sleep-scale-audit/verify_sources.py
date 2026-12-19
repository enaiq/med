"""Check public PDF and registry/aggregate source bytes plus field anchors (stdlib, Poppler for PDFs)."""
import argparse
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess
import unicodedata
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET

class Text(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.parts=[]
    def handle_data(self, data):
        self.parts.append(data)

def block_text(blob):
    parser=Text()
    parser.feed(blob)
    return " ".join(parser.parts)

def normalize(s):
    s=unicodedata.normalize("NFKC",s).upper().translate(str.maketrans({"−":"-","\u0005":"-","\u2010":"-","\u2011":"-","\u2012":"-","\u2013":"-","\u2014":"-","×":"X"}))
    return re.sub(r"\s+","",s)

def extract(path, blob):
    if path.suffix==".pdf":
        assert blob.startswith(b"%PDF-"), "expected actual PDF bytes"
        pages=subprocess.run(["pdftotext","-layout",str(path),"-"],check=True,capture_output=True).stdout.decode("utf-8").split("\f")
        if pages and not pages[-1].strip(): pages.pop()
        return {"*":" ".join(pages),**{str(i):x for i,x in enumerate(pages,1)}},len(pages)
    if path.suffix==".xml":
        node=ET.fromstring(blob)
        return {"*":block_text(" ".join(node.itertext()))},None
    return {"*":block_text(blob.decode("utf-8",errors="replace"))},None

p=argparse.ArgumentParser()
p.add_argument("--download",action="store_true")
p.add_argument("cache",type=Path)
opts=p.parse_args()
if opts.download: opts.cache.mkdir(parents=True,exist_ok=True)
root=Path(__file__).resolve().parent
sources=json.loads((root/"sources.json").read_text())["sources"]
data=json.loads((root/"inputs.json").read_text())
for x in sources:
    # Full component pairs from both transcribed source tables, with original two printed decimals.
    if x["id"] in ("Li2025","Zhang2021"):
        page="4" if x["id"]=="Li2025" else "3"
        rows=list(data[x["id"]]["score_rows"].values())
        def pair(e): return f"{e[0]:.2f}±{e[1]:.2f}"
        x["checks"][page]+=list(dict.fromkeys(pair(p) for row in rows for p in row))
already={}
old=root/"source-check.json"
if old.exists() and old.stat().st_size:
    already={r["id"]:r["sha256"] for r in json.loads(old.read_text())["sources"] if "sha256" in r}
r=[]
for e in sources:
    file=opts.cache/e["file"]
    rec={"id":e["id"],"file":e["file"]}
    try:
        if opts.download and not file.exists():
            with urlopen(Request(e["url"],headers={"User-Agent":"Mozilla/5.0"}),timeout=45) as u:
                file.write_bytes(u.read())
        blob=file.read_bytes()
        page,n=extract(file,blob)
        page={k:normalize(v) for k,v in page.items()}
        sha=hashlib.sha256(blob).hexdigest()
        rec.update(byte_length=len(blob),sha256=sha,
                   page_count=n,anchor_count=sum(len(a) for a in e["checks"].values()),
                   missing_anchors=[{"page":k,"anchor":a} for k, arr in e["checks"].items()
                                    for a in arr if normalize(a) not in page.get(k,"")])
        if e["id"] in already and sha!=already[e["id"]]:
            rec["different_from_snapshot"]=True
    except Exception as exc:
        rec["error"]=str(exc)
    r.append(rec)
print(json.dumps({"sources":r},indent=2,ensure_ascii=False))
raise SystemExit(any(x.get("missing_anchors") or x.get("error") for x in r))
