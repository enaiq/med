#!/usr/bin/env python3
"""Verify public evidence anchors and record served-byte hashes; Poppler and Python stdlib."""
import argparse
import hashlib
import html
import json
import re
import subprocess
import unicodedata
import xml.etree.ElementTree as ET
from html.parser import HTMLParser
from pathlib import Path

def norm(s):
    s = unicodedata.normalize("NFKC", html.unescape(s)).casefold()
    for c in ("‑","‐","–","−"):
        s = s.replace(c,"-")
    return re.sub(r"[\s\u00ad\u200b]+", "", s.replace("􀆰","."))

class Page(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.out=[]
    def handle_data(self, s):
        self.out.append(s)
    def get(self, text):
        self.feed(text)
        return " ".join(self.out)

def readcheck(path, kind, check):
    if kind == "pdf":
        pg = str(check["page"])
        return "\n".join(subprocess.run(["pdftotext",style,"-f",pg,"-l",pg,str(path),"-"],
                            capture_output=True, check=True, text=True).stdout for style in ("-raw","-layout"))
    if kind == "xml":
        return " ".join(ET.parse(path).getroot().itertext())
    s = path.read_text(encoding="utf-8")
    if kind == "html":
        return Page().get(s)
    if kind == "jats_html":
        block = re.search(r'xmlData:("(?:[^"\\]|\\.)*")', s)
        assert block, path
        root = ET.fromstring(json.loads(block[1]))
        scope = check["scope"]
        x = root.find('.//ref[@id="' + scope + '"]') if scope.startswith("R") else root.find(".//" + scope)
        assert x is not None, (path,scope)
        return " ".join(x.itertext())
    raise ValueError(kind)

def out(folder, catalogue_folder, manifest):
    records = {}
    for s in manifest["sources"]:
        kind = s["type"]
        f = (catalogue_folder if kind == "catalogue" else folder) / s["filename"]
        h = hashlib.sha256(f.read_bytes()).hexdigest()
        if kind == "catalogue":
            whole = norm(f.read_text(encoding="utf-8"))
            found = [q for q in manifest["catalogue_queries"] if norm(q) in whole]
            records[s["id"]] = {"source_type":kind, "sha256":h, "catalogue_hits":found, "catalogue_queries_tested":len(manifest["catalogue_queries"])}
            continue
        checks={}
        for q in s["checks"]:
            text = norm(readcheck(f,kind,q))
            missing = [t for t in q["tokens"] if norm(t) not in text]
            if missing:
                raise SystemExit(f"{s['id']} {q['name']}: missing anchors {missing}")
            checks[q["name"]] = len(q["tokens"])
        records[s["id"]] = {"source_type":kind, "sha256":h, "source_anchors":checks}
    return records

if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("originals",type=Path)
    cli.add_argument("--catalogues",type=Path)
    a=cli.parse_args()
    data=json.loads(Path(__file__).with_name("sources.json").read_text(encoding="utf-8"))
    print(json.dumps(out(a.originals,a.catalogues or a.originals,data),ensure_ascii=False,sort_keys=True,indent=2))
