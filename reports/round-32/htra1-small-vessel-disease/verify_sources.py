#!/usr/bin/env python3
"""Verify published aggregate fields and record byte SHA-256; Poppler plus Python stdlib."""
import argparse
import hashlib, html, json, re, subprocess, unicodedata, xml.etree.ElementTree as ET
from html.parser import HTMLParser
from pathlib import Path

def norm(s):
    x=unicodedata.normalize("NFKC",html.unescape(s)).casefold()
    x=x.replace("􀆰",".").replace("‑","-").replace("‐","-").replace("–","-").replace("‑","-")
    return re.sub(r"[\s\u00ad\u200b]+","",x)

class HumanText(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.out=[]
    def handle_data(self,t):
        self.out.append(t)
    def handle_starttag(self,t,a):
        d=dict(a)
        if t=="meta" and d.get("name","").startswith("citation_"):
            self.out.append(d.get("content",""))

def read_check(f,kind,q):
    if kind=="pdf":
        p=str(q["page"])
        return "\n".join(subprocess.run(["pdftotext",style,"-f",p,"-l",p,str(f),"-"],
                                capture_output=True,check=True,text=True).stdout for style in ["-raw","-layout"])
    if kind=="xml":
        e=ET.parse(f).getroot()
        if "table" in q:
            label=q["table"].rstrip(".").casefold()
            found=[x for x in e.findall(".//table-wrap") if x.findtext("label","").rstrip(".").casefold()==label]
            assert len(found)==1,(label,len(found))
            e=found[0]
        return " ".join(e.itertext())
    if kind=="html":
        p=HumanText()
        s=f.read_text(encoding="utf-8")
        p.feed(s)
        return " ".join(p.out)+"\n"+s
    raise ValueError(kind)

def out(folder,manifest):
    records={}
    for s in manifest["sources"]:
        f=folder/s["filename"]
        checks={}
        for q in s["checks"]:
            x=norm(read_check(f,s["type"],q))
            missing=[t for t in q["tokens"] if norm(t) not in x]
            if missing:
                raise SystemExit(f"{s['id']} {q['name']}: missing anchors {missing}")
            checks[q["name"]]=len(q["tokens"])
        records[s["id"]]={"source_anchors":checks,"sha256":hashlib.sha256(f.read_bytes()).hexdigest(),"source_type":s["type"]}
    return records

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("originals",type=Path)
    a=p.parse_args()
    data=json.loads(Path(__file__).with_name("sources.json").read_text(encoding="utf-8"))
    print(json.dumps(out(a.originals,data),ensure_ascii=False,sort_keys=True,indent=2))
