#!/usr/bin/env python3
"""Re-extract published aggregate rows, figures and terminology; never retrieves clinical records."""
import argparse, hashlib, json, re, subprocess, tempfile, urllib.request
from contextlib import nullcontext
from pathlib import Path
from xml.etree import ElementTree as E
from PIL import Image
HERE=Path(__file__).resolve().parent
S=json.loads((HERE/"sources.json").read_text())
D=json.loads((HERE/"inputs.json").read_text())
def norm(s): return " ".join(s.split())
def text(e): return norm("".join(e.itertext()))
def pdf(p, page=0):
    pc=["pdftotext","-layout"]
    if page: pc+=["-f",str(page),"-l",str(page)]
    return subprocess.check_output(pc+[str(p),"-"],text=True)
def wen(p):
    w=D["wen"]
    root=E.parse(p)
    def tab(k): return [[text(c) for c in r] for r in root.findall(f".//table-wrap[@id='{k}']//tr")]
    rows=tab("tab3")
    keys=w["table3_rows"]
    assert [int(re.search(r"n = (\d+)",x)[1]) for x in rows[0][1:-1]]==w["table3_n"]
    assert {r[0]:[x.split(" ± ") for x in r[1:-1]] for r in rows[1:] if r[0] in keys}==keys
    rows=tab("tab4"); keys=w["table4_rows"]
    assert [int(re.search(r"n = (\d+)",x)[1]) for x in rows[0][1:-1]]==w["table4_n"]
    assert {r[0]:dict(moments=[x.split(" ± ") for x in r[1:-1]],p=r[-1]) for r in rows if r[0] in keys}==keys
    para=[text(e) for e in root.findall(".//p")]
    assert any("sensitivity = 86.00%" in x and "specificity = 90.70%" in x and "third ventricle width ≤ 0.75" in x for x in para)
    assert "29 patients" in text(root.find(".//table-wrap[@id='tab3']/table-wrap-foot"))
def fig(p):
    im=Image.open(p).convert("RGB")
    q=D["wen"]["plot_coordinates"]
    assert im.size==tuple(q["width_height"])
    for key in ("MTPR","3rdV"):
        x,y=q[key]["pixel"]
        r,g,b=im.getpixel((x,y))
        assert max(r,g,b)<35,(key,r,g,b)
        r,g,b=im.getpixel((x+4,y-1 if key=="3rdV" else y))
        assert (r-g>80 if key=="MTPR" else g-r>75),(key,r,g,b)
def vog(p):
    page=[pdf(p,i) for i in range(1,5)]
    raw=norm(" ".join(page))
    assert "10.16780/j.cnki.sjssgncj.20251362" in page[0]
    assert "saccadic hypometria and" in page[0] and "vertical saccade hypometria" in page[0]
    a=page[2]; b=page[3]
    checks={
       "spontaneous_nystagmus":r"自发性眼震\s+1\(4\.2\)\s+16\(33\.3\)\s+0\.006",
       "horizontal_latency":r"潜伏期延长\s+10\(41\.7\)\s+12\(25\.0\)\s+0\.148",
       "horizontal_hypometria":r"扫视欠冲\s+17\(70\.8\)\s+15\(31\.3\)\s+0\.001",
       "vertical_hypometria":r"扫视欠冲\s+7\(36\.8\)\s+24\(50\.0\)\s+0\.330",
       "vertical_abnormal_table":r"垂直扫视异常\s+19\(100\.0\)\s+14\(50\.0\)\s+<0\.001",
       "head_shake_table":r"摇头眼震\s+3\(30\.0\)\s+24\(50\.0\)\s+0\.421",
       "perverted_head_shake_table":r"倒错性摇头眼震\s+1\(10\.0\)\s+16\(33\.3\)\s+0\.274",
       "vors_table":r"VORS 试验异常\s+7\(100\.0\)\s+13\(27\.0\)\s+<0\.001",
    }
    for label,x in checks.items(): assert re.search(x,b),(label,x)
    assert re.search(r"PD 组中\s+24 例（50\.0%）患者垂直扫视异常",a)
    assert re.search(r"44 例 PD 患者完成摇头试验，20 例（50%）患者诱",b)
    assert all(x in b for x in ["水平眼震 4 例","下跳眼震 11 例","和下跳混合性眼震 5 例","7 例 PSP 患者完成 VORS 试验"])
    assert "3D VOG" in raw and "2D VOG" in raw and "国际运动障碍学会" in raw
def check(key,p):
    if key=="psp23.xml": wen(p)
    elif key=="psp23-fig3.jpg": fig(p)
    elif key=="psp23.pdf":
      a=norm(pdf(p))
      assert a.count("495.86 ± 53.06")>=2 and "86.00%" in a and "90.70%" in a
    elif key=="vog25.pdf": vog(p)
    elif key=="vog25.html":
      a=p.read_text(); assert "https://sjssygncj.tjh.com.cn/CN/PDF/1859" in a and "垂直扫视欠冲" in a
    elif key=="pumch18.html":
      a=p.read_text(encoding="utf-8")
      assert all(x in a for x in ["cma.j.issn.1006-7876.2018.08.006","92.1%","93.7%","82.5%","15例","49例"])
    elif key=="cma16.html":
      a=p.read_text(encoding="utf-8")
      assert "中国进行性核上性麻痹临床诊断标准" in a and "cma.j.issn.1006-7876.2016.04.003" in a
    elif key=="ali19.xml":
      r=E.parse(p); t=[[text(e) for e in row] for row in r.findall(".//table-wrap[@id='T3']//tr")]
      s=t[2:5]; s=[row[1:] if len(row)==8 else row for row in s]
      a=D["ali2019"]
      assert [int(x[1]) for x in s]==a["mds_probable_possible_suggestive_tp"]
      assert [int(x[4]) for x in s]==a["mds_probable_possible_suggestive_fp"]
      assert all(int(x[2])==a["n_positive"] and int(x[5])==a["n_negative"] for x in s)
    elif key=="mds17.xml":
      r=E.parse(p)
      assert any("Slow velocity of vertical saccades" in text(e) and "delay in saccade initiation" in text(e) for e in r.findall(".//tr"))
def main():
    p=argparse.ArgumentParser(); p.add_argument("originals",nargs="?",type=Path); ar=p.parse_args()
    with (nullcontext(ar.originals) if ar.originals else tempfile.TemporaryDirectory(prefix="med-r29-")) as dr:
      dr=Path(dr); out=[]
      for z in S["assets"]:
        k=z["name"]; fp=dr/k
        if not fp.exists():
          if ar.originals: raise FileNotFoundError(fp)
          rq=urllib.request.Request(z["url"],headers={"User-Agent":"Mozilla/5.0"})
          with urllib.request.urlopen(rq,timeout=45) as f: fp.write_bytes(f.read())
        h=hashlib.sha256(fp.read_bytes()).hexdigest()
        if z.get("exact_bytes"): assert h==z["sha256"],k
        check(k,fp)
        out.append(dict(name=k,sha256=h,matches_pinned=h==z["sha256"]))
      print(json.dumps({"assets":out,"source_fields_reproduced":True},ensure_ascii=False,indent=2))
if __name__=="__main__":main()
