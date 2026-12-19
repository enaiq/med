from pathlib import Path
from xml.etree import ElementTree as E
import argparse, hashlib, html, json, re, subprocess, tempfile, unicodedata
p=argparse.ArgumentParser()
p.add_argument("--source-dir",required=True,type=Path)
p.add_argument("--strict-bytes",action="store_true")
p.add_argument("--ocr",action="store_true",help="also run tesseract on the three embedded image objects")
args=p.parse_args()
base=Path(__file__).resolve().parent
d=args.source_dir
man=json.loads((base/"sources.json").read_text())
data=json.loads((base/"inputs.json").read_text())
out={}
for m in man:
    b=(d/m["file"]).read_bytes()
    sha=hashlib.sha256(b).hexdigest()
    match=len(b)==m["bytes"] and sha==m["sha256"]
    if args.strict_bytes: assert match,m["file"]
    out[m["file"]]={"size":len(b),"sha256":sha,"exact_snapshot":match}
def get(f):
    b=(d/f).read_bytes()
    try: return b.decode("utf-8")
    except UnicodeDecodeError: return b.decode("gb18030",errors="replace")
def normalized(t):
    t=unicodedata.normalize("NFKC", t)
    t=t.replace(chr(92)+"u002F","/").replace("\ue010",".").replace("ꎬ",",").replace("ꎮ",".").replace("−","-")
    return re.sub(r'\s+', '',t)
def strip_tag(t):
    return html.unescape(re.sub(r"</?[A-Za-z!][^>]*>"," ",t))
fails=[]
def check(t,*keys):
    t=normalized(t)
    for s in keys:
        if normalized(s) not in t: fails.append(s)
def pdf(f,i):
    return subprocess.check_output(["pdftotext","-layout","-f",str(i),"-l",str(i),str(d/f),"-"],stderr=subprocess.DEVNULL).decode()
meta,p1=pdf("meta2017.pdf",4),pdf("meta2017.pdf",1)
han=pdf("han2016.pdf",3)
check(meta,"纳入文献分析","疗程3个月合并效","0.43","疗程6个月合并效应量","0.57","0.27","1.27","0.10","0.32")
check(p1,"曾佩佩","黎红丹","刘泰","临床有效性及预防痴呆","6及12个月")
check(strip_tag(get("meta2017.html")),"MMSE)分值24~27分","1.72%","17.6%","35 34", "3 ①②③")
check(han,"20.14±3.20","22.17±2.49","22.55±3.54","20.05±3.12","25.11±3.08","26.41±3.79","5.765","0.987","15.260","4.227")
check(strip_tag(get("dong2012.html")),"1.72%","5.17%","9.09%","14.55%","58例","55例","差异均有统计学意义(P<0.05)")
check(strip_tag(get("xia2013.html")),"夏迅","n=123","n=122","降低AD转化率")
check(get("mci2018-full.html"),"大规模随机","轻微作用","10.1212/01.wnl.0000303814.13509.db")
check(get("ad2018.html"),"6.1年","10.1001/jama.2009.1913")
dodge=strip_tag(get("dodge2008-full.html"))
check(dodge,"134 subjects randomized","remaining 118 participants","60 subjects","58 subjects","14 cases among placebo group and 7 cases among GBE group",
      "3 among placebo group and 1 among GBE group","95% CI: 0.17 to 1.08, p = 0.066",
      "95% CI 0.12 to 0.89","42 months","p = 0.05","p = 0.04")
pms=E.fromstring(get("upstream-pm.xml"))
g=next(x for x in pms.findall(".//PubmedArticle") if x.findtext(".//PMID")=="22959217")
gr=" ".join("".join(t.itertext()) for t in g.findall(".//AbstractText")).replace("·",".")
check(gr,"randomly allocated 2854","1406 received","1414 received","61 participants","73 participants","0.60-1.18","p=0.306","NCT00276510")
G=E.fromstring(get("gem2008.xml")).find(".//table-wrap[@id='T2']")
check(" ".join(G.itertext()),"277","246","257","220","256","226","112","87","1.12","1.16","1.13")
v=E.fromstring(get("gem2009.xml"))
check(" ".join(v.itertext()),"3069","rates of decline","6.1 years")
for f,key,n in (("gem-reg.json","NCT00010803",3069),("guidage-reg.json","NCT00276510",2878)):
    a=json.loads(get(f))["protocolSection"]
    assert a["identificationModule"]["nctId"]==key
    assert a["designModule"]["enrollmentInfo"]["count"]==n
print_fig=subprocess.check_output(["pdfimages","-f","4","-l","5","-list",str(d/"meta2017.pdf")]).decode()
sizes=[(int(a),int(b),int(c)) for a,b,c in re.findall(r"^\s*(\d+)\s+\d+\s+image\s+(\d+)\s+(\d+)",print_fig,re.M)]
assert sizes==[(4,1830,1174),(5,1830,771),(5,1830,893)],sizes
if args.ocr:
    with tempfile.TemporaryDirectory() as td:
        name=str(Path(td)/"fig")
        subprocess.run(["pdfimages","-f","4","-l","5","-png",str(d/"meta2017.pdf"),name],check=True)
        for i,keys in enumerate([("26.41","25.11","3.08","1.30"),("0.43","0.57","235","181"),("0.27","0.32","101","241","237")]):
            o=subprocess.check_output(["tesseract",f"{name}-{i:03d}.png","stdout","--psm","6"],stderr=subprocess.DEVNULL).decode()
            check(o,*keys)
assert not fails, fails
print(json.dumps({"source_bytes":out,"embedded_forest_figures_pdf_page_and_dimensions":sizes,
      "primary_text_anchors_matched":True,"forest_ocr_anchor_checks":args.ocr},ensure_ascii=False,indent=2))
