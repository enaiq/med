#!/usr/bin/env python3
"""Run against a folder containing original open documents under sources.json filenames."""
import argparse
import hashlib
import html
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess
import unicodedata
import xml.etree.ElementTree as ET

class ReadHTML(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.parts=[]
        self.skip=0
    def handle_starttag(self,tag,attrs):
        if tag in {"script","style"}:
            self.skip+=1
        if tag=="meta":
            d=dict(attrs)
            if d.get("name") in {"description","citation_title"} and "content" in d:
                self.parts.append(d["content"])
    def handle_endtag(self,tag):
        if tag in {"script","style"}:
            self.skip=max(0,self.skip-1)
    def handle_data(self,data):
        if not self.skip:
            self.parts.append(data)

def normalize(s):
    s=unicodedata.normalize("NFKC",html.unescape(s))
    s=s.replace("‐","-").replace("‑","-").replace("−","-").replace("～","~")
    return re.sub(r"[\s\u00ad\u200b]+","",s).casefold()

def body(f,fmt,q):
    if fmt=="pdf":
        p=str(q["page"])
        return "\n".join(subprocess.run(["pdftotext",mode,"-f",p,"-l",p,str(f),"-"],
                                  capture_output=True,check=True,text=True).stdout for mode in ["-raw","-layout"])
    if fmt=="html":
        g=ReadHTML()
        g.feed(f.read_text(encoding="utf-8"))
        return " ".join(g.parts)
    if fmt=="xml":
        return " ".join(ET.parse(f).getroot().itertext())
    raise ValueError(fmt)

def run(folder,manifest):
    out={}
    for row in manifest["citation_origins"]:
        f=folder/row["local_filename"]
        by_check={}
        for q in row["checks"]:
            b=normalize(body(f,row["format"],q))
            absent=[t for t in q["tokens"] if normalize(t) not in b]
            if absent:
                raise SystemExit(f"{row['id']} / {q['id']}: missing anchors {absent}")
            by_check[q["id"]]=len(q["tokens"])
        out[row["id"]]={"sha256":hashlib.sha256(f.read_bytes()).hexdigest(),"source_checks":by_check,
                       "source_type":row["format"]}
    return out

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("originals",type=Path)
    args=p.parse_args()
    m=json.loads(Path(__file__).with_name("sources.json").read_text(encoding="utf-8"))
    print(json.dumps(run(args.originals,m),ensure_ascii=False,indent=2,sort_keys=True))
