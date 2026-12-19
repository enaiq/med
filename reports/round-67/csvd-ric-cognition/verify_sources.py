from pathlib import Path
from xml.etree import ElementTree as E
import argparse, hashlib, json, re
P=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument("--source-dir",required=True,type=Path)
parser.add_argument("--strict-bytes",action="store_true")
args=parser.parse_args()
d=args.source_dir
manifest=json.loads((P/"sources.json").read_text())
hash_map={}
for input_file in manifest:
    b=(d/input_file["file"]).read_bytes()
    sha=hashlib.sha256(b).hexdigest()
    match=sha==input_file["sha256"] and len(b)==input_file["bytes"]
    if args.strict_bytes: assert match,input_file["file"]
    hash_map[input_file["file"]]={"size":len(b),"sha256":sha,"exact_snapshot":match}
s=lambda e:" ".join("".join(e.itertext()).split())
c=E.parse(d/"liao2019.xml")
r=lambda id:[[s(q) for q in t] for t in c.findall(f'.//table-wrap[@id="{id}"]//tr')]
q1=r("Tab1"); q2=r("Tab2"); q3=r("Tab3")
cats=[]
for t in q1:
    if len(t)!=4 or not re.fullmatch(r'\d+ \([\d.]+\)',t[1]) or not t[3]:
        continue
    if not t[3].endswith("b"):continue
    if re.match(r'(〉|≤)',t[0]): continue
    cats.append({"name":t[0],"ric_count":int(t[1].split()[0]),"sham_count":int(t[2].split()[0]),
                 "p_as_printed":t[3].removesuffix("b")})
cc=[{"measure":q[0],"p":q[3]} for q in q3 if len(q)==4 and q[3] and q[0] in
    {"HVLT1","HVLT2","HVLT3","COWAT","TMT-A","TMT-B","SDMT","JLO"}]
n=json.loads((d/"nct03022149.json").read_text())["protocolSection"]
o=json.loads((d/"nct01658306.json").read_text())["protocolSection"]
al=E.parse(d/"alhashimi2024.xml")
alt=[[s(q) for q in tr] for tr in al.findall('.//table-wrap[@id="Tab4"]//tr')]
y={"liao2019":{"categorical_baseline":cats,"baseline_table1":q1,"paired_table2":q2,"between_adjusted_table3":q3,
               "n_randomized":[20,22],"n_analysed":[18,19],"n_abstract":37,"screened":72,"registry_actual":n["designModule"]["enrollmentInfo"],
               "registry_primary":[a["measure"].rsplit("-",1)[-1] for a in n["outcomesModule"]["primaryOutcomes"]],"cognitive_ANCOVA":cc},
    "wang2017":{"both_trials_registration":o["identificationModule"]["nctId"],
        "registry_actual":o["designModule"]["enrollmentInfo"],"registry_primary":o["outcomesModule"]["primaryOutcomes"][0]["measure"],
        "original_randomized":36,"original_analysed":[14,16],"mi_2016_n":17,
        "effect_CI_cognition":[["MMSE","-0.123","-0.932","0.686","0.757"],
            ["MoCA global","0.864","-0.348","2.075","0.155"],
            ["MoCA visuospatial executive","0.449","0.036","0.933","0.048"],
            ["MoCA Naming","0.067","-0.075","0.208","0.343"],
            ["MoCA Delayed recall","0.187","-0.557","0.931","0.611"],
            ["MoCA Attention","-0.020","-0.459","0.419","0.926"],
            ["MoCA Language","0.115","-0.379","0.609","0.637"],
            ["MoCA Abstract","0.193","-0.335","0.722","0.459"],
            ["MoCA Orientation","-0.010","-0.206","0.187","0.921"]]},
    "systematic_review_2024":{"CSVD_table4":[{"author":q[0],"population":q[1],"Pulsatility Index":q[6]} for q in alt if q and q[0] in ["Mi","Wang","Liao","Zhou"]],
                            "reported_n_Mi_Wang":[17,36]},
    "official_cma2021":{"reference_Wang":49,"reference_Mi":50,"recommendation_duration_mo":12}}

import subprocess
def pdf_text(name,first=None,last=None):
    pg=["-f",str(first),"-l",str(last)] if first else []
    return subprocess.check_output(["pdftotext",*pg,"-layout",str(d/name),"-"],stderr=subprocess.DEVNULL).decode()
hpdf=pdf_text("he2020.pdf",2,2)
sect=hpdf[hpdf.index("表 2 2 组"):].replace("－","-").replace("−","-")
fline=lambda prefix:[t.strip() for t in sect.splitlines() if t.strip().startswith(prefix)]
qafter=fline("实验组");qtt=fline("t值");qpp=fline("P值")
st=sect.splitlines()
qcontr=[]
for i,r0 in enumerate(st):
    if r0.strip().startswith("对照组"):
        j=next(t for t in range(i+1,len(st)) if st[t].strip().startswith("实验组"))
        qcontr.append(" ".join(st[i:j]))
pa=r"(-?\d+\.\d+)\s*±\s*(\d+\.\d+)"
as_num=lambda z:re.findall(r"-?\d+\.\d+",z)
he=[]
names=[["MMSE","MoCA"],["HAMD-17","ADL","Fazekas"]]
for j,fams in enumerate(names):
    rr=re.findall(pa,qafter[j]);co=re.findall(pa,qcontr[j]);tt=as_num(qtt[j]);pv=as_num(qpp[j])
    assert len(rr)==len(co)==len(tt)==len(pv)==2*len(fams)
    for i,k in enumerate(fams):
        he.append({"measure":k,"control_time":[list(v) for v in co[2*i:2*i+2]],
                   "active_time":[list(v) for v in rr[2*i:2*i+2]],
                   "t_value":tt[2*i:2*i+2],"P":pv[2*i:2*i+2]})
y["he2020"]={"n_control":52,"n_active":51,"new_strokes":[14,12],"reported_pearson_chi2":"0.157",
             "reported_chi2_P":"0.692","clinical_table2":he}
aq=pdf_text("wang2017.pdf",5,6).replace("−","-").replace("－","-").replace("–","-")
pattern=re.compile(r"^\s*(.*?)\s+(-?\d+\.\d+)\s*±\s*\d+\.\d+\s+(-?\d+\.\d+)\s*±\s*\d+\.\d+\s+(-?\d+\.\d+)\s*\((-?\d+\.\d+)\s+to\s+(-?\d+\.\d+)\)\s+(\d+\.\d+)",re.M)
y["wang2017"]["full_pdf_numeric_CI_rows"]=[dict(zip(("name","arm_RIC","arm_control","effect","lo","hi","p"),t)) for t in pattern.findall(aq)]
norm=lambda x: " ".join(x.replace("−","-").replace("－","-").split())
failed=[]
def contains(t,*parts):
    t=norm(t)
    for v in parts:
        if norm(v) not in t: failed.append(repr(v))
za=(d/"consensus2021.html").read_text()
zs=re.sub(r"</?[^>]*>"," ",za)
contains(zs,"已有两项临床研究","在该研究基础上","0.639","0.191","0.048","伴有或不伴有", "12")
contains(za.replace(chr(92)+"u002F","/"),"10.1161/STROKEAHA.117.017691","10.1159/000447536")
contains(hpdf,"2.2 2 组神经功能比较","评分较治疗前好转","24.86","22.64")
contains(pdf_text("he2020.pdf",3,3),"14 例（26.92%）","12 例（23.53%）","P=0.692")
contains((d/"he2020.html").read_text(),"肢体远隔缺血预适应")
wp1=pdf_text("wang2017.pdf",1,1)
wp4=pdf_text("wang2017.pdf",4,4)
contains(wp1,"NCT01658306")
contains(pdf_text("wang2017.pdf"),"36","14","16")
aht=[s(t) for t in al.findall(".//p")]
assert any("Four studies have investigated" in x and "small vessel disease" in x for x in aht)
assert any("n = 17 and n = 36, respectively" in x for x in aht)
contains(pdf_text("alhashimi2024.pdf",13,13),"n = 17 and n = 36,","respectively) [83, 84]")
refs=o["referencesModule"]["references"]
assert {"27351719","29042490"} <= {v["pmid"] for v in refs}
mi=E.parse(d/"mi2016-pubmed.xml")
contains(s(mi.getroot()),"NCT01658306","Seventeen")
contains(pdf_text("liao2019.pdf",5,5),"0.651","147.47","252.79")
contains(pdf_text("liao2019.pdf",6,6),"131.88","244.61")
contains(pdf_text("liao2019.pdf",7,7),"JLO","0.013")
contains(s(c.getroot()),"03022149","72","42","20","22"); assert n["identificationModule"]["nctId"]=="NCT03022149"
assert not failed,failed
assert y==json.loads((P/"inputs.json").read_text())
print(json.dumps({"source_bytes":hash_map,"clinical_inputs_reproduced":True,"source_assertions":["He table, participant orientation, and statement","Wang registration and 37 CI rows","Mi registry and n","CMA cite-link and passage","Alhashimi narrative and Table 4","Liao Tables 1–3 XML plus official print PDF","official trial registry JSONs"]},ensure_ascii=False,indent=2))
