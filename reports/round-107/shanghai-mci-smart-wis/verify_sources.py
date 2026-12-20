#!/usr/bin/env python3
"""Digest-pinned official artifacts; no individual clinical records are inputs."""
import argparse
import base64
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree
from zipfile import ZipFile

HERE=Path(__file__).resolve().parent


def norm(s):
    s=s.replace("ﬁ","fi").replace("ﬀ","ff").replace("ﬂ","fl").replace("\u00ad","")
    return re.sub(r"\s+"," ",s).strip()


def has(text, markers):
    actual=norm(text)
    for marker in markers:
        assert marker in actual, (marker,actual[:145])


def docx_text(path):
    name="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    with ZipFile(path) as f:
        tree=ElementTree.fromstring(f.read("word/document.xml"))
    return ["".join(t.text or "" for t in p.iter(name+"t")) for p in tree.iter(name+"p")]


class OutcomeFields(HTMLParser):
    # Retain only public fields needed here, excluding registry contact details.
    def __init__(self, labels):
        super().__init__()
        self.labels=labels
        self.in_scope=None
        self.found={}
    def handle_starttag(self, tag, attrs):
        if tag=="span":
            key=dict(attrs).get("id")
            if key in self.labels:
                self.in_scope=key
                self.found.setdefault(key,"")
    def handle_endtag(self, tag):
        if self.in_scope and tag=="span":
            self.in_scope=None
    def handle_data(self, data):
        if self.in_scope:
            self.found[self.in_scope]+=data+" "


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache-dir",type=Path,required=True)
    a=p.parse_args()
    sources=json.loads((HERE/"sources.json").read_text())
    results={}
    for s in sources["sources"]:
        path=a.cache_dir/s["file"]
        data=path.read_bytes()
        digest=hashlib.sha256(data).hexdigest()
        assert digest==s["sha256"],s["file"]
        out={"sha256":digest,"bytes":len(data)}
        kind=s["kind"]
        if kind=="pdf":
            assert data.startswith(b"%PDF")
            txt=subprocess.run(["pdftotext","-layout",str(path),"-"],
                               check=True,capture_output=True).stdout.decode()
            pages=txt.split("\f")
            for page,markers in s["page_markers"].items():
                has(pages[int(page)-1],markers)
            out["verified_physical_pages"]=sorted(map(int,s["page_markers"]))
            if "image_pages" in s:
                out["locators_for_visual_review"]=s["image_pages"]
        elif kind=="docx":
            paragraph=docx_text(path)
            for index,markers in s["paragraph_markers"].items():
                has(paragraph[int(index)-1],markers)
            out["verified_paragraphs"]=sorted(map(int,s["paragraph_markers"]))
        elif kind=="bioc":
            doc=[d for x in json.loads(data) for d in x["documents"]]
            content=[p["text"] for d in doc for p in d["passages"] if "text" in p]
            for group in s["passage_markers"]:
                assert any(all(m in norm(t) for m in group) for t in content),group
            out["verified_passages"]=len(s["passage_markers"])
        elif kind=="registry":
            fields=OutcomeFields(s["field_markers"]); fields.feed(data.decode())
            for key,markers in s["field_markers"].items():
                has(fields.found[key],markers)
            out["verified_public_fields"]=sorted(s["field_markers"])
        elif kind=="github_tree":
            tree=json.loads(data)
            assert tree["sha"]==s["git_tree"] and not tree["truncated"]
            out["reported_paths"]=[v["path"] for v in tree["tree"]]
            assert out["reported_paths"]==["README.md"]
        elif kind=="github_readme":
            blob=json.loads(data)
            assert blob["sha"]==s["git_blob"] and blob["encoding"]=="base64"
            has(base64.b64decode(blob["content"]).decode(),s["markers"])
            out["readme_listed_scripts"]=s["markers"]
        results[s["file"]]=out
    print(json.dumps(results,indent=2,sort_keys=True,ensure_ascii=False))


if __name__=="__main__":
    main()
