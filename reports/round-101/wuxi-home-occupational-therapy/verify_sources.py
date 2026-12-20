#!/usr/bin/env python3
import argparse
import hashlib
import json
from pathlib import Path
import re
import struct
import subprocess
import unicodedata

manifest=json.loads(Path(__file__).with_name("sources.json").read_text())
ap=argparse.ArgumentParser(description="Check the public archived PDFs, PNG and trial registry bytes.")
ap.add_argument("--directory",type=Path,required=True)
args=ap.parse_args()

def norm(s):
    s=unicodedata.normalize("NFKC",s).translate(str.maketrans({"−":"-","—":"-","–":"-","－":"-","〜":"~"}))
    return re.sub(r"\s+","",s).casefold()
def run(*a): return subprocess.check_output(a).decode()
def field(z,k):
    for part in k.split("."): z=z[part]
    return z

result={}
for record in manifest["archives"]:
    p=args.directory/record["name"]
    raw=p.read_bytes()
    h=hashlib.sha256(raw).hexdigest()
    entry={"sha256":h,"same_sha256":h==record["sha256"],"format":record["format"],"errors":[]}
    if not entry["same_sha256"]: entry["errors"].append("bytes")
    if record["format"]=="PDF":
        pages=int(re.search(r"^Pages:\s+(\d+)",run("pdfinfo",str(p)),re.M).group(1))
        entry["n_pages"]=pages
        if pages!=record["pages"]: entry["errors"].append("page count")
        checks={}
        for n,terms in record["markers"].items():
            texts=[norm(run("pdftotext",mode,"-f",n,"-l",n,str(p),"-")) for mode in ("-layout","-raw")]
            absent=[term for term in terms if not any(norm(term) in text for text in texts)]
            checks[n]={"n_tokens":len(terms),"absent":absent}
            if absent: entry["errors"].append("PDF page "+n)
        entry["checks"]=checks
    elif record["format"]=="JSON":
        j=json.loads(raw)
        entry["checked_json_fields"]={k:field(j,k) for k in record["json_fields"]}
        if entry["checked_json_fields"]!=record["json_fields"]: entry["errors"].append("JSON fields")
    elif record["format"]=="PNG":
        entry["size"]=list(struct.unpack(">II",raw[16:24]))
        if raw[:8]!=b"\x89PNG\r\n\x1a\n" or entry["size"]!=record["size"]: entry["errors"].append("PNG size")
    result[p.name]=entry
print(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2))
if any(d["errors"] for d in result.values()): raise SystemExit(1)
