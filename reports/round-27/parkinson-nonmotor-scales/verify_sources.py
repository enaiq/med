#!/usr/bin/env python3
"""Re-extract release inputs from public originals (pdftotext + stdlib)."""
import argparse, hashlib, html, json, re, subprocess, tempfile, urllib.request
from pathlib import Path
from html.parser import HTMLParser
from contextlib import nullcontext
from xml.etree import ElementTree as ET
ROOT=Path(__file__).resolve().parent
S=json.loads((ROOT/"sources.json").read_text(encoding="utf-8"))
D=json.loads((ROOT/"inputs.json").read_text(encoding="utf-8"))
def txt(el): return " ".join("".join(el.itertext()).split())
class PageText(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True); self.chunks=[]
    def handle_data(self,data): self.chunks.append(data)
def raw_text(path):
    client=PageText(); client.feed(path.read_text(encoding="utf-8")); client.close()
    return " ".join(client.chunks)
def pdf(path,first,last):
    return subprocess.check_output(["pdftotext","-layout","-f",str(first),"-l",str(last),str(path),"-"],text=True)
def pairs(s):
    a=re.findall(r"(\d+)\s*\(([\d.]+)%?\)",s)
    return [[int(k),p] for k,p in a]
def check_supp(path):
    d=D["ou"]; s1=pdf(path,5,6); s2=pdf(path,7,8); s3=pdf(path,9,10)
    labels=[("levodopa","levodopa"),("dopamine receptor","dopamine agonist"),("antidepressant","antidepressant")]
    assert list(map(int,re.search(r"Number of samples\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)",s1).groups()))==d["visit_n"]
    means=[re.search(r"^(?:\s*)NMSS score,[^\n]*$",s1,re.M).group()]
    assert re.findall(r"(\d+\.\d)\s+\(",means[0])==d["s1_nmss_mean"]
    n_by_status=list(map(int,re.search(r"Number of samples\s+"+r"\s+".join([r"(\d+)"]*8),s2).groups()))
    assert [n_by_status[i:i+2] for i in range(0,8,2)]==d["s2_sex_n"]
    for j,(l1,l2) in enumerate(labels):
      row1=next(x for x in s1.splitlines() if "Use of "+l1 in x)
      assert pairs(row1)==[x[j] for x in d["s1"]],row1
      row2=next(x for x in s2.splitlines() if "Use of "+l2 in x)
      p=pairs(row2)
      assert [x[0] for x in p]==sum([x[j] for x in d["s2_counts"]],[])
      assert [x[1] for x in p]==sum([x[j] for x in d["s2_pcts"]],[])
    rows=re.findall(r"Group\s+(\d)\s+\(n=(\d+)\)([^\n]*)",s3)
    assert len(rows)==12
    for i,(g,n,s) in enumerate(rows):
      a,b=divmod(i,4)
      assert int(g)==b+1 and int(n)==d["s3_group_n"][a][b]
      vals=re.findall(r"(\d+)(?:\s+\(([\d.]+)\))?",s)
      assert [int(k) for k,p in vals]==sum(d["s3_counts"][a][b],[])
      assert [float(p or "0") for k,p in vals]==sum(d["s3_pct"][a][b],[])
    assert "patients used drugs at visit 1 but did not at visit 2" in " ".join(s3.split())
def verify(name,path):
    if name=="ou-supp.pdf":
      check_supp(path)
    elif name=="a8282608.xml":
      r=ET.parse(path)
      d=D["ou"]; vals=[]
      for row in r.findall(".//table-wrap[@id='Tab1']//tr"):
        cl=[txt(c) for c in row]
        if cl and cl[0]=="NMSS total score": vals=[cl[i].replace("−","-") for i in (1,5)]
      assert vals==d["t1_total_row"]
      assert any("19297081" in txt(e) for e in r.findall(".//ref") if e.findtext("label","").strip(".")=="36")
      assert "dopamine agonist" in " ".join(txt(e) for e in r.findall(".//p"))
    elif name=="shen.html":
      t=re.sub(r"\s+","",raw_text(path))
      d=D["shen"]
      for a,b in [d["overall"],d["controls"],*d["groups"]]:
        assert t.count(a+"±"+b)>=2
      for token in ("170例","102名","168例(98.8%)","80人(78.4%)","NMSQuest"):
        assert token in t
      for p in d["item_pct"]: assert t.count(p+"%")>=2
    elif name=="chen-psych.xml":
      r=ET.parse(path); m=D["mds"]
      b=r.find(".//pub-date[@pub-type='epub']")
      assert "-".join(b.findtext(e).zfill(2) for e in ("year","month","day"))==m["frontiers_epub"]
      t=[txt(row) for tb in r.findall(".//table-wrap") for row in tb.findall(".//tr") if txt(row).startswith("MDS-NMS")]
      assert len(t)==2 and t[0].endswith(m["frontiers_alpha"]+m["frontiers_translations_cell"])
      assert m["frontiers_chinese_validation_cell"] in t[1]
    elif name=="chaudhuri.xml":
      r=ET.parse(path); m=D["mds"]
      t=[list(row) for row in r.findall(".//table-wrap[@id='T3']//tr")]
      assert [txt(a[-1]) for a in t[1:14]]==m["original_alphas"]
      assert txt(t[-1][-1])==m["original_nmf_alpha"]
    elif name=="mds-nms.html":
      t=" ".join(raw_text(path).split())
      x=re.search(r"Available Translations:(.+?)In Progress:",t)
      assert x and "Simplified Chinese" in x[1]
    elif name=="mds-quest.html":
      t=" ".join(raw_text(path).split()).lower()
      assert "patient-based screening tool" in t and "severity of symptoms" in t and "effect of treatment" in t
    elif name=="mds-nms-chinese.pdf":
      t=" ".join(pdf(path,1,1).split())
      assert "Official MDS Simplified Chinese Translation" in t
      m=subprocess.check_output(["pdfinfo","-meta",str(path)],text=True)
      assert "<xmp:CreateDate>2025-05-21T14:55:28-05:00</xmp:CreateDate>" in m
      assert "<xmp:ModifyDate>2025-05-21T14:55:28-05:00</xmp:ModifyDate>" in m
    elif name=="nmsquest-original.pdf":
      t=" ".join(pdf(path,1,4).split()).lower()
      assert "comprising 30" in t and "yes" in t and "no" in t
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("local",nargs="?",type=Path,help="directory of original files; skip to retrieve URLs in sources.json")
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="med-r27-") if not args.local else nullcontext() as tmp:
      tmp=Path(tmp) if tmp else args.local
      checked=[]
      for x in S["assets"]:
        p=tmp/x["name"]
        if not p.exists():
          if args.local: raise FileNotFoundError(p)
          rq=urllib.request.Request(x["url"],headers={"User-Agent":"Mozilla/5.0"})
          p.write_bytes(urllib.request.urlopen(rq,timeout=25).read())
        h=hashlib.sha256(p.read_bytes()).hexdigest()
        if x.get("exact_bytes"): assert h==x["sha256"],x["name"]
        verify(x["name"],p)
        checked.append(dict(name=x["name"],sha256=h,matches_pinned_bytes=h==x["sha256"]))
      print(json.dumps({"assets":checked,"source_fields_reproduced":True},ensure_ascii=False,indent=2))
if __name__=="__main__": main()
