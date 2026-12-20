#!/usr/bin/env python3
"""Verify public PDF versions and page text; figure glyphs are checked visually."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import unicodedata

manifest = json.loads(Path(__file__).with_name("sources.json").read_text())
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--directory",type=Path,required=True)
args = ap.parse_args()

def canon(x):
    x = unicodedata.normalize("NFKC", x)
    x = x.translate(str.maketrans({"·":".","–":"-","−":"-","—":"-","‑":"-"}))
    return re.sub(r"\s+","", x).casefold()

def cmd(*args):
    return subprocess.run(list(args), check=True, stdout=subprocess.PIPE).stdout.decode("utf-8")

out = {}
for entry in manifest["archive"]:
    f = args.directory / entry["name"]
    digest = hashlib.sha256(f.read_bytes()).hexdigest()
    n = int(re.search(r"^Pages:\s+(\d+)",cmd("pdfinfo",str(f)),re.M).group(1))
    pages = {}
    for p, checks in entry["pages_text_all"].items():
        s = canon(cmd("pdftotext", "-f",p,"-l",p,"-layout",str(f),"-"))
        missing = [key for key in checks if canon(key) not in s]
        pages[p] = {"checks":len(checks),"missing":missing}
    out[f.name] = {"sha256":digest, "same_sha256":digest==entry["sha256"],
       "pdf_pages":n,"same_pdf_page_count":n==entry["pdf_pages"],"page_text":pages}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
if not all(d["same_sha256"] and d["same_pdf_page_count"] and not any(p["missing"] for p in d["page_text"].values()) for d in out.values()):
    raise SystemExit(1)
