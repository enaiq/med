"""逐件核验图与原文；python verify_sources.py 原件目录。"""
import hashlib
import json
import re
from html.parser import HTMLParser
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
SOURCE=Path(sys.argv[1])
sources=json.loads((HERE/"sources.json").read_text())
for s in sources:
    if "filename" in s:
        got=hashlib.sha256((SOURCE/s["filename"]).read_bytes()).hexdigest()
        assert got==s["sha256"],s["id"]


def pdf(f,a,b=None):
    txt=subprocess.check_output(["pdftotext","-layout","-f",str(a),"-l",str(b or a),
                                 str(SOURCE/f),"-"],encoding="utf-8")
    return txt.translate(str.maketrans({"−":"-","–":"-","±":"±"}))


am3=pdf("am-author.pdf",3)
am12=pdf("am-author.pdf",1,2)
raw=re.sub(r"\s+"," ",am12)
assert all(x in raw for x in ("57.76","44.70","27.54","118 patients","remaining 134"))
for row in [
    r"NGT\s+-0.498\s+0.608\s+0.95\s+0.937\s+\.024",
    r"Haemoglobin\s+-0.121\s+1.129\s+1.003\s+1.270\s+\.044",
    r"0.668\s+1.949\s+1.169\s+3.251\s+\.011",
    r"40.3\s+±\s+40.4\s+>180",
    r"5.56\s+±\s+2.42\s+3.61\s+±\s+2.0"
]:
    assert re.search(row,am3),row
z2=pdf("zhang.pdf",2)
z3=pdf("zhang.pdf",3)
assert all(x in z2 for x in ("145","126-164","symptom"))
for row in [
    r"26\s+\(19.8\)\s+7\s+\(10.8\)\s+19\s+\(28.8\)",
    r"17.53\s+±\s+5.44\s+18.65\s+±\s+4.44\s+16.44\s+±\s+6.11",
    r"\(A\) The survival curve of the total sample.*\(C\) concomitant type 2 DM"
]:
    assert re.search(row,z3,re.S),row
p=subprocess.check_output([sys.executable,str(HERE/"extract_curve.py"),str(SOURCE/"zhang.pdf")])
assert json.loads(p)==json.loads((HERE/"curve-pixels.json").read_text())
guide=(SOURCE/"guide2011.html").read_text()
decode=re.sub(r"\\u([a-fA-F0-9]{4})",lambda m:chr(int(m.group(1),16)),guide).replace(r'\"','"')
assert "近6个月内死亡概率越大" in decode
assert re.search(r'近6个月内死亡概率越大.{0,90}rid="#R21"',decode)
assert re.search(r'<ref id="R21".{0,1200}Their last 6 months.{0,900}>597<',decode,re.S)


class HtmlText(HTMLParser):
    def __init__(self):
        super().__init__()
        self.parts=[]
    def handle_data(self,data):
        self.parts.append(data)


g=HtmlText()
g.feed((SOURCE/"guide2014.html").read_text(errors="replace"))
t=re.sub(r"\s+","","".join(g.parts))
assert "压疮、坠床等[39]" in t and "[39]AminoffBZ" in t
assert "近6个月内死亡概率越大" not in t
print("原件/指纹、2011/2014引文、两篇原稿表格和上海原嵌图复算通过。")
