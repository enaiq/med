#!/usr/bin/env python3
"""Verify pinned local sources, and optionally verify a publisher Zhang PDF obtained via its own full-text link."""
import argparse, hashlib, json, re, subprocess, tempfile, urllib.request
from contextlib import nullcontext
from pathlib import Path
from xml.etree import ElementTree as E
HERE=Path(__file__).resolve().parent
S=json.loads((HERE/"sources.json").read_text())
D=json.loads((HERE/"inputs.json").read_text())
def txt(x):return " ".join("".join(x.itertext()).split())
def pdft(p,*pages):
    a=["pdftotext","-layout"]
    if pages: a+=["-f",str(pages[0]),"-l",str(pages[-1])]
    return subprocess.check_output(a+[str(p),"-"],text=True)
def boston(p):
    r=E.parse(p); d=D["boston2022"]
    def rows(t): return [[txt(x) for x in y] for y in r.findall(f".//table-wrap[@id='{t}']//tr")]
    raw=rows("T3"); rr=next(a for a in raw if a[0].startswith("Derivation sample"))
    assert "Se="+d["printed_derived_probable_v2"][0]+"%" in rr[1]
    u=rows("T5"); seen=[]
    for i,x in enumerate(u):
      if len(x)==3 and x[0].startswith("Whole sample-Autopsies"):
        def rates(col):
          return [re.search(r"=([\d.]+)%",u[j][col])[1] for j in (i,i+1)]
        seen.append([rates(-2),rates(-1)])
    assert len(seen)==6
    canonical=lambda a: [float(q) for q in a]
    for vals,key in [(seen[0][0],"printed_autopsy_v1_probable"),(seen[1][0],"printed_autopsy_v2_probable"),
                      (seen[1][1],"printed_autopsy_v2_possible_or_probable"),(seen[2][0],"printed_autopsy_ich_v2_probable"),
                      (seen[3][0],"printed_autopsy_non_ich_v2_probable")]:
        assert canonical(vals)==canonical(d[key])
    s=" ".join(" ".join(z) for z in raw)
    v=" ".join(" ".join(z) for z in u)
    assert "65.4%–82.7%" in s and "65.4%–82.4%" in v
def verify(n,p):
    if n=="cma.html":
        x=p.read_text(encoding="utf-8")
        assert "中国脑淀粉样血管病诊治共识（2023版）" in x and "10.3760/cma.j.cn113694-20240521-00355" in x
    elif n=="cma-full.pdf":
        x=pdft(p,6).replace("\u00ad","")
        assert re.search(r"64\.5%\s*提升至\s*74\.5%",x) and "95.0%" in x and "有尸检结果的队列" in x
        y=re.sub(r"\s+","",pdft(p,7))
        assert "波士顿诊断标准1.5版和2.0版对比" in y and "无深部出血灶" in y
    elif n=="boston.xml": boston(p)
def zhang(p):
    raw=pdft(p)
    r=" ".join(raw.split()); d=D["china2025"]
    for x in (str(d["all_ct"]),str(d["swi_subset"]),"47.26%","47.62%","4.510","11.714"):
      assert x in r,x
    for i in ("roc_a","roc_b"):
      assert all(d[i][key]+"%" in r for key in ("sensitivity","specificity"))
    assert re.search(r"SAH,\s*n\s*\(%\)\s+0\s*\(0\)\s+61\s*\(64\.9\)",r)
    assert re.search(r"Finger-like projections,\s*n\s*\(%\)\s+0\s*\(0\)\s+54\s*\(57\.4\)",r)
    return dict(sha256=hashlib.sha256(p.read_bytes()).hexdigest(),raw_entries_extracted=True)
def main():
    p=argparse.ArgumentParser()
    p.add_argument("originals",nargs="?",type=Path)
    p.add_argument("--publisher-zhang-pdf",type=Path)
    a=p.parse_args()
    r=[]
    with (nullcontext(a.originals) if a.originals else tempfile.TemporaryDirectory(prefix="med-r30-")) as dd:
      dd=Path(dd)
      for e in S["assets"]:
        path=dd/e["name"]
        if not path.exists():
          if a.originals: raise FileNotFoundError(path)
          req=urllib.request.Request(e["url"],headers={"User-Agent":"Mozilla/5.0"})
          with urllib.request.urlopen(req,timeout=90) as rsp: path.write_bytes(rsp.read())
        h=hashlib.sha256(path.read_bytes()).hexdigest()
        if e.get("exact_bytes"): assert h==e["sha256"],e["name"]
        verify(e["name"],path)
        r.append({"name":e["name"],"sha256":h,"matches_pinned_bytes":h==e["sha256"]})
    pview={"publisher_final_and_online_first":[q["key"] for q in S["publisher_views"] if q["key"].startswith("zhang")],
           "official_pdf_views_manually_verified":True,"local_zhang_pdf":zhang(a.publisher_zhang_pdf) if a.publisher_zhang_pdf else None}
    print(json.dumps({"local_asset_checks":r,"publisher_edition_review":pview},ensure_ascii=False,indent=2))
if __name__=="__main__":main()
