"""核原始资产。用法 python verify_sources.py 资产目录；需 Poppler、Pillow。"""
import hashlib
import json
import re
from decimal import Decimal
from html.parser import HTMLParser
from pathlib import Path
from statistics import median
import subprocess
import sys
import xml.etree.ElementTree as ET
from zipfile import ZipFile

from PIL import Image

HERE = Path(__file__).resolve().parent
I = json.loads((HERE / "inputs.json").read_text())
R = I["ren_2022"]
J = I["jia_2018"]
ASSETS = Path(sys.argv[1])
D = Decimal
sources = json.loads((HERE / "sources.json").read_text())
for src in filter(lambda o: "filename" in o, sources):
    loc = ASSETS / src["filename"]
    assert hashlib.sha256(loc.read_bytes()).hexdigest() == src["sha256"], loc


def page(filename, a, b=None):
    return subprocess.check_output([
        "pdftotext", "-layout", "-f", str(a), "-l", str(b or a), str(ASSETS / filename), "-"
    ], encoding="utf-8")


j4 = page("jia.pdf",4)
for _, c, prop in J["table_1"]["age"] + J["table_1"]["site"]:
    assert re.search(rf"\b{c}\s+{re.escape(prop)}\b", j4), (c,prop)
assert all(k in j4 for k in ["8.75","19,144.36","167.74","54.53","26.20","87.01"])
j5 = page("jia.pdf",5)
for _,_,n,mean in J["table_2_n_and_mean"]:
    p = format(D(mean),".2f")
    assert re.search(rf"\b{n}\s+{re.escape(p)}\b", j5), (n,p)
assert "2.54 trillion" in j5 and "9.12 trillion" in j5
assert "2.11 trillion" in j5 and "7.45 trillion" in j5

ren = ET.parse(ASSETS/"ren.xml")
t2, t3, t4, t5, t6 = [
    ren.find(f".//table-wrap[@id='T{j}']") for j in (2,3,4,5,6)
]


def clean(el):
    return " ".join("".join(el.itertext()).split()).replace("−", "-")


def tr(el):
    return [[clean(col) for col in a] for a in el.findall(".//tbody/tr")]


bodies = [tr(t) for t in (t2,t3,t4,t5,t6)]
assert ["MCI, treated"] + R["treated_mci_point_lower_upper"] + ["Gamma",""] in bodies[0]
assert ["AD, untreated"] + R["annual_untreated_ad_cost_main"] + ["Gamma","Jia et al., 2018"] in bodies[0]
for share, row in zip(R["cost_shares_pct"], bodies[0][5:8]):
    assert row[1] == share+"%"
assert any(row[2:5] == R["scenario4_severe_ad_point_lower_upper"] for row in bodies[1])
renbody = clean(ren.find(".//body"))
assert "6.3725 CNY" in renbody and "34,106 USD" in renbody
assert "68% of the scatters" in renbody and "approximately 77%" in renbody
for row in R["model_displayed_rows"]:
    p = [row[k] for k in ("c_screen","q_screen","delta_c","delta_q","icer")]
    c = [row[k] for k in ("c_compare","q_compare")]
    table = bodies[2] if row["id"] == "base" else bodies[4]
    assert any(t[1:6] == p for t in table), (row["id"],p)
    assert any(t[1:3] == c for t in table), (row["id"],c)
    if "nmb" in row:
        assert any(t[3] == row["nmb"] for t in bodies[3])
r56 = page("ren.pdf",5,6)
r8 = page("ren.pdf",8)
assert all(w in r56 for w in ("8469.9","467.8","779.6","128.29","2685.34"))
assert all(w in r8 for w in ("25782.84","24434.55","348.29","18132.96","24969.14","210.37","58145.74"))

with ZipFile(ASSETS/"ren-s1.docx") as z:
    wx = ET.fromstring(z.read("word/document.xml"))
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    tables = wx.findall(".//w:tbl",ns)
    s2 = [
        ["".join(c.itertext()).strip() for c in r.findall("./w:tc",ns)]
        for r in tables[1].findall("./w:tr",ns)
    ]
    s3 = [
        ["".join(c.itertext()).strip() for c in r.findall("./w:tc",ns)]
        for r in tables[2].findall("./w:tr",ns)
    ]
    assert len(s3) == 6
    assert "USD" in s3[0][1] and "USD" in s3[0][2] and "USD" in s3[0][3]
    assert s2[-1][1:4] == R["diagnostic_s2_point_lower_upper"]
    for pub, given in zip(s3[1:-1],R["supplement_s3_values"]["rows"]):
        assert pub[1:4] == given[1:4]
    assert s3[-1][1:4] == R["supplement_s3_values"]["point_lower_upper"]

fig = R["fig_4_pixels"]
im = Image.open(ASSETS/"ren-f004.jpg").convert("RGB")
assert list(im.size) == fig["jpeg_size"]
x1, x3 = fig["x_markers"]
w1, w3 = map(D,R["figures_3_4_wtp_usd"])
ws = (R["methods_wtp_usd"][0],str(w1),R["methods_wtp_usd"][1],str(w3))
for w, printed_y in zip(ws,fig["orange_median_y"]):
    x = round(x1+(D(w)-w1)*(x3-x1)/(w3-w1))
    ys = []
    for col in range(x-4,x+5):
        for y in range(89,426):
            r,g,b = im.getpixel((col,y))
            if r >= 115 and r-g >= 30 and g-b >= 30 and r-b >= 70:
                ys.append(y)
    assert ys and D(median(ys)) == D(printed_y), (w,ys)

blue = re.sub(r"\s+","",page("blue2024.pdf",6))
for k in ("1.7万亿美元","考虑照料等间接费用","2.8万亿美元","19144.36美元","1677.4亿美元","870.1亿美元"):
    assert k in blue,k
who_p37 = re.sub(r"\s+"," ",page("who-mirror.pdf",37))
who_p39 = page("who-mirror.pdf",39)
assert "1.7 trillion US$ in 2030" in who_p37 and "almost 2.8 trillion US$ in 2030" in who_p37
assert re.search(r"651.4\s+49.6\s+1313.4",who_p39)
class HTMLText(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.parts = []

    def handle_data(self, data):
        self.parts.append(data)


for fname, tok in {
    "nbs2020.html":"72447元",
    "nbs2021.html":"80976元",
    "whocn.html":"护理费用的增加",
    "ccmu.html":"我国AD经济负担将达到2.54亿美元",
}.items():
    parser = HTMLText()
    parser.feed((ASSETS/fname).read_text(errors="replace"))
    assert tok in re.sub(r"\s+","", "".join(parser.parts)), (fname,tok)
print("核对完成：", sum("filename" in a for a in sources),
      "件原始资产的指纹，原稿及补件重点单元格与图4橙色曲线可重建。")
