"""Check public PDF and registry/aggregate source bytes plus field anchors (stdlib, Poppler for PDFs)."""
import argparse
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess
import tempfile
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
    if path.suffix==".tif":
        assert blob[:4] in (b"II*\0",b"MM\0*"), "expected TIFF bytes"
        return {"*":""},None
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
manifest=json.loads((root/"sources.json").read_text())
sources=manifest["sources"]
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
        rec["matches_original_download_bytes"]=sha==e["sha256"]
    except Exception as exc:
        rec["error"]=str(exc)
    r.append(rec)
fig=manifest["figure_reference"]
with tempfile.TemporaryDirectory(dir=opts.cache) as tmp:
    stem=Path(tmp)/"mainfigure"
    try:
        subprocess.run(["pdfimages","-f","3","-l","3",str(opts.cache/"cog.pdf"),str(stem)],check=True,capture_output=True)
        ppm=(Path(tmp)/fig["output_file"]).read_bytes()
        image={"sha256":hashlib.sha256(ppm).hexdigest(),"size_header":ppm.splitlines()[1].decode("ascii")}
        image["matches"]=image["sha256"]==fig["sha256"] and image["size_header"]==fig["header_size"]
    except Exception as e:
        image={"error":str(e),"matches":False}
print(json.dumps({"sources":r,"main_figure_ppm":image},indent=2,ensure_ascii=False))
raise SystemExit(any(x.get("missing_anchors") or x.get("error") or not x.get("matches_original_download_bytes") for x in r) or not image["matches"])
