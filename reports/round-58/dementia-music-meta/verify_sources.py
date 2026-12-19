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
    s=unicodedata.normalize("NFKC",s).upper().translate(str.maketrans({"\u200a":"","\u200b":"","−":"-","\u0005":"-","\u2010":"-","\u2011":"-","\u2012":"-","\u2013":"-","\u2014":"-","×":"X"}))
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
    if path.suffix==".json":
        return {"*":json.dumps(json.loads(blob),ensure_ascii=False,separators=(",",":"))},None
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
images=[]
with tempfile.TemporaryDirectory(dir=opts.cache) as tmp:
    stem=Path(tmp)/"pic"
    try:
        subprocess.run(["pdfimages","-all",str(opts.cache/"china.pdf"),str(stem)],check=True,capture_output=True)
        for fig in manifest["figures"]:
            rendered=Path(tmp)/fig["image_name"]
            sha=hashlib.sha256(rendered.read_bytes()).hexdigest()
            images.append({"figure":fig["figure"],"sha256":sha,"matches":sha==fig["sha256"]})
    except Exception as e:
        images.append({"error":str(e),"matches":False})

net=dict(manifest["nma_network_image"])
with tempfile.TemporaryDirectory(dir=opts.cache) as tmp:
    try:
        stem=Path(tmp)/"nma-figure3"
        subprocess.run(["pdfimages","-f","8","-l","8",str(opts.cache/"nma.pdf"),str(stem)],check=True,capture_output=True)
        rec=(Path(tmp)/net["name"]).read_bytes()
        measured=hashlib.sha256(rec).hexdigest()
        measured_dims=[int(x) for x in rec.splitlines()[1].split()]
        net.update({"recomputed_sha256":measured,"dimensions":measured_dims,
                    "matches_original":net["sha256"]==measured and net["width_height"]==measured_dims})
    except Exception as e:
        net.update({"error":str(e),"matches_original":False})

def nma_source_table(path):
    root=ET.parse(path).getroot()
    table=root.find(".//table-wrap[@id='tab2']")
    rows=[]
    for row in table.findall(".//tbody/tr"):
        a=["".join(ch.itertext()).strip() for ch in row]
        rows.append((a[0],[int(x) for x in a[2].split("/")],a[5:7],a[8]))
    mmse=[a for a in rows if a[2]==["I","VI"] and "①" in a[3]]
    all_adas=[a for a in rows if "③" in a[3]]
    any_adas=[a for a in all_adas if "I" in a[2]]
    nma_age={}
    for row in table.findall(".//tbody/tr"):
        a=["".join(ch.itertext()).strip() for ch in row]
        if a[0].startswith(("Flo","Jung","Gomez-gallego","Cheour","Innes")):
            nma_age[a[0]]={"country":a[1],"arm_sizes":a[2],"age_fields":a[3:5],"days_or_weeks":a[7],"outcome_codes":a[8]}
    end={"row_count":len(rows),"nominal_total":sum(sum(a[1]) for a in rows),
         "music_routine_mmse_rows":len(mmse),"nominal_music_routine_mmse_slots":sum(sum(a[1]) for a in mmse),
         "music_either_arm_ADAS_rows":len(any_adas),"target_actual_fields":nma_age}
    end["ADAS_any_comparison_codes_from_table2"]=sorted({y for row in all_adas for y in row[2]})
    end["matches"]=list(end.values())[:5]==[52,3409,12,650,0] and end["ADAS_any_comparison_codes_from_table2"]==["III","IV","V","VI"]
    return end
try:
    nma=nma_source_table(opts.cache/"nma.xml")
except Exception as e:
    nma={"error":str(e),"matches":False}
print(json.dumps({"sources":r,"forest_embedded_JPEGs":images,"Wu_Frontiers_NLM_table2":nma,"Wu_network_embedded_PPM":net},indent=2,ensure_ascii=False))
raise SystemExit(any(x.get("missing_anchors") or x.get("error") or not x.get("matches_original_download_bytes") for x in r) or not nma["matches"] or not net["matches_original"] or any(not i["matches"] for i in images))
