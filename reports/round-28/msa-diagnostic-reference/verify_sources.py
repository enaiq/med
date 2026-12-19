#!/usr/bin/env python3
"""Check primary tables and figure cells against pinned originals.

Dependencies for visual assets: Poppler pdftotext, ImageMagick convert, Tesseract English.
"""
from contextlib import nullcontext
from html.parser import HTMLParser
from pathlib import Path
from xml.etree import ElementTree as E
import argparse, hashlib, json, re, subprocess, tempfile, urllib.request
HERE=Path(__file__).resolve().parent
S=json.loads((HERE/"sources.json").read_text())
D=json.loads((HERE/"inputs.json").read_text())
def xmltxt(el): return " ".join("".join(el.itertext()).split())
class Page(HTMLParser):
    def __init__(self): super().__init__(convert_charrefs=True); self.lines=[]
    def handle_data(self,data): self.lines.append(data)
def htmltext(p):
    a=Page(); a.feed(p.read_text(encoding="utf-8")); a.close(); return " ".join(" ".join(a.lines).split())
def pdftext(p,n):
    return subprocess.check_output(["pdftotext","-layout","-f",str(n),"-l",str(n),str(p),"-"],text=True)
def zhang(r):
    tab=lambda key:r.findall(".//table-wrap[@id='"+key+"']//tr")
    y={}; key=None
    numbers=lambda r:re.findall(r"\d+(?:\.\d+)?",r)
    for t in tab("T2")[1:]:
      cl=[xmltxt(c) for c in t]
      if len(cl)==1: key=cl[0]; y[key]={}
      else: y[key][cl[0].split(",")[0]]={"2008":numbers(cl[1]),"2022":numbers(cl[2]),"p":cl[3].rstrip("*")}
    assert y==D["table2"]
    a=[]
    for t in tab("T1"):
      cl=[xmltxt(c) for c in t]
      if len(cl)==4 and cl[0].startswith(("Atrophy","“Hot")):
        a.append(dict(marker=cl[0],published=[[int(x.split()[0]),re.search(r'\(([\d.]+)%\)',x)[1]] for x in cl[1:]]))
    assert a==D["table1"]["mri"]
    t=[xmltxt(e) for e in r.findall(".//p")]
    assert any("≥20/10 mmHg blood pressure (BP) drop being replaced with the ≥30/15 mmHg BP drop" in x for x in t)
    assert any("≥20/10 mmHg BP drop replaced the ≥30/15" in x for x in t)
    assert any("specificity: 73%" in x for x in t)
    for key in ["T3","T4"]:
      assert any("Possible MSA (final diagnosis)" in xmltxt(e) for e in tab(key))
def wenning(r):
    names=["mds29005-tbl-0001","mds29005-tbl-0002","mds29005-tbl-0003"]
    tests=[("≥100 mL", "Neurogenic OH (≥20/10"),(">100 mL",),(">100 mL",)]
    for name, tests0 in zip(names,tests):
      text=xmltxt(r.find(".//table-wrap[@id='"+name+"']"))
      assert all(x in text for x in tests0),(name, text[:200])
    assert any("sensitivity: 46% and specificity: 76%" in xmltxt(e) for e in r.findall(".//p"))
def fig(p):
    names=["probable msa","possible msa","pd","psp","dlb"]
    out=[]
    im=subprocess.check_output(["convert",str(p),"-resize","300%","-colorspace","Gray","png:-"])
    whole=subprocess.check_output(["tesseract","stdin","stdout","--psm","11"],input=im,stderr=subprocess.DEVNULL).decode()
    top_tokens=[int(x) for x in re.findall(r"\bn[=~]\s*(\d+)",whole)]
    assert top_tokens[:5]==D["flow"]["totals"],top_tokens
    for crop in ("155x65+17+574","160x65+181+574","166x65+348+574","172x80+529+566"):
      im=subprocess.check_output(["convert",str(p),"-crop",crop,"+repage","-resize","300%","-colorspace","Gray","png:-"])
      raw=subprocess.check_output(["tesseract","stdin","stdout","--psm","6"],input=im,stderr=subprocess.DEVNULL).decode().lower()
      cell=[]
      for n in names:
        m=re.search("^"+re.escape(n)+r"\s+\(n=([0-9l!i]+)\)",raw,re.M)
        cell.append(int(m[1].translate(str.maketrans("l!i","111"))) if m else 0)
      out.append(cell)
    assert out==D["flow"]["cells"],out
def verify(n,p):
    if n=="zhang.xml": zhang(E.parse(p))
    elif n=="wenning.xml": wenning(E.parse(p))
    elif n=="zhang-flow.jpg": fig(p)
    elif n=="cma-full.pdf":
      cp=[re.sub(r"\s+","",pdftext(p,k)) for k in (6,7,10)]
      assert "表2" in cp[0] and "残余尿≥100ml" in cp[0] and "残余尿量超过100ml" in cp[0]
      assert "降≥20mmHg" in cp[1] and "血压下降≥30/15mmHg" in cp[1]
      assert "表3" in cp[2] and "残余尿≥100ml" in cp[2]
    elif n=="cma24.pdf":
      x=re.sub(r"\s+","",pdftext(p,3))
      assert "3min或10min内收缩" in x and "压下降程度超过20mmHg" in x
      t=re.sub(r"\s+","",pdftext(p,11))
      assert "[20]WenningGK" in t and "10.1002/mds.29005" in t
    elif n=="cma23.html":
      x=p.read_text(encoding="utf-8"); assert "多系统萎缩诊断标准中国专家共识" in x and re.search(r'citation_doi[^>]+10\.3760/cma\.j\.cn113694-20220629-00511',x)
    elif n=="fanciulli.html":
      x=htmltext(p)
      assert "70 patients with PD and 39 with Parkinson-variant MSA" in x
      start=x.index("Autonomic feature OH 20/10 OH 30/15")
      r=re.findall(r"(\d+)\s*\(\d+\s*–\s*\d+\)",x[start:start+1250])[:28]
      assert len(r)==28
      d=D["fanciulli"]
      for c,k in enumerate(("oh20_10","oh30_15")):
        assert [int(r[c+i*7]) for i in range(4)]==d[k],r
def main():
    p=argparse.ArgumentParser()
    p.add_argument("originals",nargs="?",type=Path)
    args=p.parse_args()
    with (nullcontext(args.originals) if args.originals else tempfile.TemporaryDirectory(prefix="med-r28-")) as tmp:
      tmp=Path(tmp); checks=[]
      for e in S["assets"]:
        fn=tmp/e["name"]
        if not fn.exists():
          if args.originals: raise FileNotFoundError(fn)
          req=urllib.request.Request(e["url"],headers={"User-Agent":"Mozilla/5.0"})
          with urllib.request.urlopen(req,timeout=100) as resp: fn.write_bytes(resp.read())
        h=hashlib.sha256(fn.read_bytes()).hexdigest()
        if e.get("exact_bytes"): assert h==e["sha256"],e["name"]
        verify(e["name"],fn)
        checks.append(dict(name=e["name"],sha256=h,matches_pinned_bytes=h==e["sha256"]))
      print(json.dumps({"assets":checks,"source_fields_reproduced":True},ensure_ascii=False,indent=2))
if __name__=="__main__":main()
