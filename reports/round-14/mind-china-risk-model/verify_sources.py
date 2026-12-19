#!/usr/bin/env python3
"""Optional source backcheck: Poppler + Pillow; does not download documents."""
import hashlib
import json
import subprocess
import sys
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET
from PIL import Image

BASE = Path(__file__).parent
P = json.loads((BASE/"inputs.json").read_text(encoding="utf-8"))["pixels"]
S = json.loads((BASE/"sources.json").read_text(encoding="utf-8"))

def chk(base,row):
    p=base/row["filename"]
    assert hashlib.sha256(p.read_bytes()).hexdigest()==row["sha256"], p

def near(p, x, y, cutoff=170):
    xi=int(round(x))
    values=[p.getpixel((xx,yy)) for xx in range(xi-1,xi+2) for yy in range(y-1,y+2)]
    assert min(values) < cutoff, (x,y,values)

def fig(p,z, prob_axis):
    im=Image.open(p).convert("L")
    assert list(im.size)==z["size"]
    for key,line in (("age",["65","95"]),("points",["0","100"]),("total",["0","220"])):
        for k in line:
            near(im,z[key][k],z[key]["ticks_y"])
    for x,y in z["contrasts"].values():
        near(im,x,y)
    for _,x in z[prob_axis]["marks"]:
        near(im,x,z[prob_axis]["ticks_y"])

def app(p,z):
    im=Image.open(p).convert("L")
    assert list(im.size)==z["size"]
    for k in ("survival_0_x", "survival_1_x"):
        near(im,z[k],z["survival_ticks_y"])
    near(im,z["survival_point_x"],z["point_visible_y"],100)

def main():
    if len(sys.argv)!=2:
        raise SystemExit("Usage: python verify_sources.py path/to/source-dir")
    d=Path(sys.argv[1]).resolve()
    for row in S["artifacts"]:
        if row["filename"] in ("paper.pdf","tables.docx","S2.tif","patent.pdf"):
            chk(d,row)
    for c in dict.fromkeys(row["command"] for row in S["pdf_extraction"]):
        subprocess.run(c.split(),cwd=d,check=True)
    for row in S["pdf_extraction"]:
        chk(d,row)
    fig(d/"F5-000.jpg",P["fig5"],"four_year_event")
    fig(d/"Fpat-001.jpg",P["patent_fig4"],"three_year_survival")
    app(d/"S2.tif",P["sup_fig_s2"])
    app(d/"Fpat-004.jpg",P["patent_fig5"])
    text=subprocess.check_output(["pdftotext","-layout",d/"paper.pdf","-"],text=True)
    for expr in ["1.69 (1.13–2.53)", "0.49 (0.30–0.80)", "2.21 (1.42–3.45)", "3.08 (1.79–5.28)","0.79", "p < 0.001"]:
        assert expr in text,expr
    with zipfile.ZipFile(d/"tables.docx") as f:
        root=ET.fromstring(f.read("word/document.xml"))
    W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    tables=root.findall(".//"+W+"tbl")
    def table_txt(t):
        return "\n".join("".join(e.text or "" for e in cell.iter(W+"t")) for cell in t.iter(W+"tc"))
    for expr in ["0.94", "2.25(1.50-3.37)", "0.582", "3.26 (2.28-4.97)"]:
        assert expr in table_txt(tables[2]),expr
    for expr in ["0.83","2.29 (1.53-3.44)","0.42 (0.28-0.62)"]:
        assert expr in table_txt(tables[4]),expr
    print("Original PDF/DOCX/TIFF SHA256, PDF image extraction, plot anchors, and selected source-table cells: OK")

if __name__=="__main__":
    main()
