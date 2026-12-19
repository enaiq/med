from pathlib import Path
from xml.etree import ElementTree as E
import argparse, hashlib, html, json, re, subprocess, unicodedata
p=argparse.ArgumentParser()
p.add_argument("--source-dir",type=Path,required=True)
p.add_argument("--strict-bytes",action="store_true")
a=p.parse_args(); root=a.source_dir
base=Path(__file__).resolve().parent
D=json.loads((base/"inputs.json").read_text())
manifest=json.loads((base/"sources.json").read_text())
verified={}
for m in manifest:
    b=(root/m["file"]).read_bytes(); sha=hashlib.sha256(b).hexdigest()
    same=sha==m["sha256"] and len(b)==m["bytes"]
    if a.strict_bytes: assert same,m["file"]
    verified[m["file"]]=dict(bytes=len(b),sha256=sha,exact_snapshot=same)
def get(name):
    return (root/name).read_text(errors="replace")
def xml(name):
    return E.parse(root/name)
def text(elem):
    return " ".join("".join(elem.itertext()).split())
def strip(t):
    return html.unescape(re.sub(r"</?[A-Za-z!][^>]*>"," ",t))
def norm(t):
    t=unicodedata.normalize("NFKC",t).lower()
    for k in "−–‑—":
        t=t.replace(k,"-")
    return re.sub(r"\s+","",t)
failed=[]
def must(t,*frag):
    t=norm(t)
    for s in frag:
        if norm(s) not in t: failed.append(s)
def pdf(name,p1=None,p2=None):
    args=["-f",str(p1),"-l",str(p2)] if p1 else []
    return subprocess.check_output(["pdftotext",*args,"-layout",str(root/name),"-"],stderr=subprocess.DEVNULL).decode()
q=xml("craft2012.xml").find(".//table-wrap[@id='T2']")
must(text(q),"Least Squares Mean Log-Transformed Scores","Mean (SE)",
     "2 mo 3.72 (0.03) 3.78 (0.03) 3.78 (0.03)","4 mo 3.68 (0.04) 3.77 (0.03) 3.76 (0.03)",
     "6 mo 2.14 (0.14) 2.18 (0.12) 2.21 (0.12)")
r=text(xml("claxton2013.xml").getroot())
must(r,"Methods have been detailed in a previous publication","A total of 104 older adults enrolled",
     "Intranasal insulin therapy for Alzheimer disease and amnestic mild cognitive impairment")
met=strip(get("meta-frontiers.html"))
must(met,"SMD = 0.26","0.05–0.47","P = 0.01","random effect model","Review Manager (Revman, version 5.3)")
must(pdf("meta-frontiers.pdf",9,9),"0.26","0.05 to 0.47","P = 0.01","FIGURE 6","FIGURE 7")
b=subprocess.check_output(["pdfimages","-f","8","-l","9","-list",str(root/"meta-frontiers.pdf")]).decode()
dims=[tuple(map(int,x)) for x in re.findall(r"^\s*(\d+)\s+\d+\s+image\s+(\d+)\s+(\d+)",b,re.M)]
assert dims==[(8,1417,1260),(8,1890,670),(9,1890,383),(9,1890,1400)],dims
H=strip(get("sniff-jama.html"))
must(H,"432 adults were screened, and 144 adults were excluded; 289 participants were randomized","354 participants","114 of whom",
    "Before database lock","0.0258 points","−1.771 to 1.822","−2.81 points",
    "Baseline ADAS-cog-12 score, mean (SD) 24.73 (7.56) 25.91 (8.28)",
    "Baseline ADL-MCI score, mean (SD) 39.77 (7.07) 39.17 (7.77)",
    "24.84 (2.72) 24.79 (2.75)")
reg=json.loads(get("sniff-reg.json"))["protocolSection"]
assert reg["identificationModule"]["nctId"]=="NCT01767909"
assert reg["designModule"]["enrollmentInfo"]["count"]==240
assert "12 months" in reg["outcomesModule"]["primaryOutcomes"][0]["timeFrame"]
M=strip(get("mri-springer.html"))
must(M,"78 participants were screened","40 participants","p=0.064","p=0.042",
     "r=−0.397, p=0.001","r=0.368, p=0.092","r=0.409, p=0.061",
     "Pearson")
# For the official PDF, consecutive r and P values lie in two interleaved columns.
m=pdf("mri-springer.pdf")
must(m,"r=-0.397","p=0.001; r=-0.734","r=0.368, p=0.092","r=0.409, p=0.061","0.064","0.042")
n=pdf("csf-nature.pdf")
must(n,"38 participants","placebo n = 20; insulin n = 18","0.032","0.049","0.048","0.093")
C=strip(get("china-rhhz-q.html"))
must(C,"防止认知功能的恶化","IFN-γ、eotaxin和IL-2水平增加","10.14283/jpad.2021.14","10.1038/s41598-022-05165-3")
must(get("china-official.html"),"20220278","胰岛素鼻腔给药治疗阿尔茨海默病研究进展")
assert not failed,failed
print(json.dumps({"source_bytes":verified,
 "embedded_publisher_forest_image_objects_page_width_height":dims,
 "direct_source_fields_verified":["three primary baseline measure fingerprints",
  "two early log-model SE fingerprints", "participant duplication lineage",
  "JAMA planned outcomes and analysis populations", "localized Chinese citations",
  "MRI Pearson printed pairs", "CSF trend and cohort"],
 "forest_rows_input_review":"manual visual read of frozen publisher PDF pages 8 and 9; no OCR assumption"},ensure_ascii=False,indent=2))
