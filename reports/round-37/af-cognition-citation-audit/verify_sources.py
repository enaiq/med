#!/usr/bin/env python3
"""Match publisher PDF, HTML table and guide citation anchors; Python stdlib and Poppler."""
import argparse
from collections import defaultdict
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
    s=unicodedata.normalize("NFKC",html.unescape(s)).casefold()
    for c in ("‑","‐","–","−"):
        s=s.replace(c,"-")
    return re.sub(r"[\s\u00ad\u200b]+","",s.replace("􀆰","."))

class Section(HTMLParser):
    def __init__(self,tag,id=None):
        super().__init__(convert_charrefs=True)
        self.tag,self.id=tag,id
        self.level=0
        self.out=[]
        self.match=0
    def handle_starttag(self,tag,attrs):
        if tag==self.tag:
            if self.level:
                self.level+=1
            elif self.id is None or dict(attrs).get("id")==self.id:
                self.level=1
                self.match+=1
    def handle_endtag(self,tag):
        if tag==self.tag and self.level:
            self.level-=1
    def handle_data(self,s):
        if self.level:
            self.out.append(s)
    def cut(self,s):
        self.feed(s)
        assert self.match,(self.tag,self.id)
        return " ".join(self.out)

def checktext(f,kind,check):
    if kind=="pdf":
        p=str(check["page"])
        return "\n".join(subprocess.run(["pdftotext",style,"-f",p,"-l",p,str(f),"-"],
                            check=True,capture_output=True,text=True).stdout for style in ("-raw","-layout"))
    if kind=="registry":
        d=json.loads(f.read_text())["protocolSection"]
        return json.dumps({"identity":d["identificationModule"]["nctId"],"posted":d["statusModule"]["studyFirstPostDateStruct"],"primary":d["outcomesModule"]["primaryOutcomes"],"design":d["designModule"],"arms":d.get("armsInterventionsModule",{})},ensure_ascii=False)
    if kind=="xml":
        return " ".join(ET.parse(f).getroot().itertext())
    s=f.read_text(encoding="utf-8")
    if kind=="html_all":
        return Section("html").cut(s)
    if kind=="html_table":
        return Section("table").cut(s)
    if kind=="html_div":
        return Section("div",check["scope"]).cut(s)
    if kind=="jats_html":
        m=re.search(r'xmlData:("(?:[^"\\]|\\.)*")',s)
        assert m,f
        root=ET.fromstring(json.loads(m[1]))
        node=root.find('.//ref[@id="'+check["scope"]+'"]')
        assert node is not None,check["scope"]
        return " ".join(node.itertext())
    raise ValueError(kind)

def audit(folder,cf,manifest):
    ans={}
    for s in manifest["sources"]:
        kind=s["type"]
        f=(cf if kind=="catalogue" else folder)/s["filename"]
        record={"sha256":hashlib.sha256(f.read_bytes()).hexdigest(),"source_type":kind}
        if kind=="catalogue":
            whole=norm(f.read_text(encoding="utf-8"))
            queries=manifest["catalogue_queries"]
            record["matched_queries"]=[q for q in queries if norm(q) in whole]
            record["queries_tested"]=len(queries)
        elif kind=="crossref":
            d=json.loads(f.read_text())["message"]
            assert d["DOI"].casefold()==s["doi"].casefold()
            record["registered_update_to"]=d.get("update-to",[])
            record["registered_updates"]=d.get("updates",[])
            record["registered_relations"]=d.get("relation",{})
        else:
            anchors={}
            for q in s["checks"]:
                t=norm(checktext(f,kind,q))
                missed=[v for v in q["tokens"] if norm(v) not in t]
                assert not missed,(s["id"],q["name"],missed)
                anchors[q["name"]]=len(q["tokens"])
            record["source_anchors"]=anchors
            if s.get("audit_all_jats_dois"):
                j=re.search(r'xmlData:("(?:[^"\\]|\\.)*")',f.read_text())
                allrefs=ET.fromstring(json.loads(j[1])).findall(".//ref")
                matches=defaultdict(list)
                for ref in allrefs:
                    merged=re.sub(r"\s+","","".join(ref.itertext()))
                    hit=re.search(r"DOI:(10\..+?)\.$",merged,re.I)
                    if hit:
                        matches[hit[1].casefold()].append(ref.get("id"))
                record["JATS_Doi_scan"]={"reference_count":len(allrefs),"DOI_strings_with_standard_format":sum(map(len,matches.values())),"repeated_DOIs":{k:v for k,v in matches.items() if len(v)>1}}

        ans[s["id"]]=record
    return ans

if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("originals",type=Path)
    cli.add_argument("--catalogues",type=Path)
    a=cli.parse_args()
    manifest=json.loads(Path(__file__).with_name("sources.json").read_text())
    print(json.dumps(audit(a.originals,a.catalogues or a.originals,manifest),ensure_ascii=False,sort_keys=True,indent=2))
