#!/usr/bin/env python3
"""Verify cached/downloaded first-party evidence and embedded aggregate cells."""
import argparse, hashlib, io, json, re, string
from pathlib import Path, PurePosixPath
from urllib.request import Request,urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

H=Path(__file__).resolve().parent
meta=json.loads((H/'sources.json').read_text())
X=json.loads((H/'inputs.json').read_text())
p=argparse.ArgumentParser()
p.add_argument('cache',type=Path,help='folder containing original source files')
p.add_argument('--download',action='store_true',help='retrieve missing hashed files from sources.json')
a=p.parse_args()
if a.download:a.cache.mkdir(parents=True,exist_ok=True)

def sha(b):return hashlib.sha256(b).hexdigest()
def flat(e):return ' '.join(''.join(e.itertext()).split())
def cells(root,id):
    t=root.find(f".//table-wrap[@id='{id}']")
    return [[flat(c) for c in r] for r in t.findall(".//tr")]
def docx_tables(f):
    with ZipFile(f) as z:
        root=ET.fromstring(z.read('word/document.xml'))
    w='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
    return [[[flat(c) for c in r.findall(w+'tc')] for r in t.findall(w+'tr')] for t in root.findall('.//'+w+'tbl')]
def wax(xlsx, sheetname):
    with ZipFile(io.BytesIO(xlsx)) as zi:
        sheet=next(s for s in ET.fromstring(zi.read("xl/workbook.xml")).findall(".//{*}sheet") if s.get("name")==sheetname)
        rid=next(v for k,v in sheet.attrib.items() if k.endswith('}id'))
        tgt=next(r.get('Target') for r in ET.fromstring(zi.read("xl/_rels/workbook.xml.rels")) if r.get('Id')==rid)
        path=str(PurePosixPath('xl',tgt)) if not tgt.startswith('/') else tgt[1:]
        e=ET.fromstring(zi.read(path))
    return {c.get('r'):c.findtext('{*}v') for c in e.findall('.//{*}c')}

out={"source_hashes":{},"structured_source_anchors":[],"embedded_workbooks":[]}
got={}
for s in meta["sources"]:
    if "sha256" not in s:continue
    f=a.cache/s["file"]
    if a.download and not f.exists():
        with urlopen(Request(s["original"],headers={'User-Agent':'Mozilla/5.0'}),timeout=35) as r:f.write_bytes(r.read())
    d=f.read_bytes();h=sha(d)
    assert h==s["sha256"],(s["id"],h,s["sha256"])
    got[s["id"]]=f
    out["source_hashes"][s["id"]]=h

cn=got["cn19"].read_text()
for token in ['10年随访的结果均显示接受训练的认知域有显著提升','Rebok','jgs.12607']:
    assert token in cn,token
out["structured_source_anchors"].append("cn19 original HTML: ten-year statement and [14] citation")
r=ET.parse(got["r14_xml"]).getroot()
z=cells(r,'T2')
assert any('58.5% (p<.05)' in j for j in z)
assert any('59.5%' in flat(j) for j in r.findall('.//body//p'))
out["structured_source_anchors"].append("r14 JATS T2 and Results: 58.5% vs 59.5% printed")
r=ET.parse(got["ed17_xml"]).getroot()
t1=cells(r,'tbl1');t2=cells(r,'tbl2');t3=cells(r,'tbl3')
keys=[("women","Female","Female"),("white","White","White"),("married","Married","Married"),("smoker","Smoking","Smoking"),("alcohol_never","Nondrinker","None"),("alcohol_1","Light drinker","Light"),("alcohol_2","Heavy drinker","Heavy"),("diabetes","Diabetes","Diabetes"),("myocardial_infarction","Myocardial infarction","Myocardial infarction"),("angina","Angina","Angina"),("congestive_heart_failure","CHF","CHF"),("stroke","Stroke","Stroke"),("hypertension","Hypertension","Hypertension")]
def row(t,key):return next(i for i in t if i and i[0]==key)
for k,j,l in keys:
    ra,rb=row(t1,j),row(t2,l)
    assert [int(ra[i].split()[0]) for i in [4,1,2,3]]==X["ed17_T1_T2_baseline_counts"][k][0]
    assert [int(rb[i].split()[0]) for i in [1,2]]==X["ed17_T1_T2_baseline_counts"][k][1]
assert row(t1,'Loss to follow-up')[-1]=='13 (2.9)'
assert row(t2,'Female')[1]=='1885 (76.8)'
assert row(t3,'Speed')[1]=='639 (25.3)'
out["structured_source_anchors"].append("ed17 JATS tbl1–3: all 13 row counts in transcription, 1885 (76.8), loss, and 639")
dt=docx_tables(got["ed17s"])
assert len(dt)==3
assert [int(row(dt[0],x)[1]) for x in ['0-7 initial sessions','No booster','4 or fewer booster sessions','5-8 booster sessions']]==[84,246,144,228]
sind=next(i for i,x in enumerate(dt[0]) if x[0]=='Speed training')
sp=[x for x in dt[0][sind+1:] if x[0] in ['0-7 initial sessions','No booster','4 or fewer booster sessions','5-8 booster sessions']]
assert [int(j[1]) for j in sp]==X["ed17_S1_speed_n_sessions_0to7_8plus_noB_8plus_le4B_8plus_5to8B"]
assert [int(j[2].split()[0]) for j in sp]==X["ed17_S1_speed_events_same_order"]
assert '631' in row(dt[2],"Speed training with 8+ initial sessions")
assert [int(j[2]) for j in dt[1][1:9]]==[260,54,111,142,148,187,228,332]
out["structured_source_anchors"].append("ed17 official DOCX tables S1–S3: arm sessions, union sizes and N=631")
r=ET.parse(got["co26_xml"]).getroot()
ptext=' '.join(flat(el) for el in r.findall('.//body//p'))
assert re.search(r'speed N\s*=\s*449; memory N\s*=\s*456; reasoning N\s*=\s*465',ptext), 'eligibility'
assert re.search(r'adjusted HR:\s*0\.74,\s*95% CI:\s*0\.59 to 0\.93',ptext), 'HR'
zt=cells(r,'trc270197-tbl-0002')
assert row([j[1:] for j in zt if j], "Speed + Booster")[1:]==["105/264 (39.77)","0.74 (0.59,0.93)","0.75 (0.59,0.95)","0.81 (0.66,1.00) e"]
for i,lab in enumerate(["Speed","Memory","Reasoning"],1):
    z2=[j[1:] for j in zt if len(j)>2]
    expected=X["co26_T2_N_ineligible_B_assign_B_noassign"][i]
    ev=X["co26_T2_cases_ineligible_B_assign_B_noassign"][i]
    cand=[j for j in z2 if j[0] in (lab,lab+" + Booster",lab+" without booster")]
    assert [j[1].split()[0] for j in cand]==[f'{x}/{n}' for x,n in zip(ev,expected)]
out["structured_source_anchors"].append("co26 JATS §§2.5, 3.3 and Table 2: printed eligibility, adjustment label and arm counts")

with ZipFile(got["co26s3"]) as doc:
  for inp, ref in zip(X['co26_embedded_xlsx'],meta['embedded_workbooks']):
    b=doc.read(inp['file']); sha0=sha(b)
    assert sha0==ref['sha256']
    data=wax(b,inp['sheet'])
    by={}
    for span,want in inp['rows'].items():
        l,r=span.split(':')
        a1,b1=re.match(r'([A-Z]+)(\d+)',l).groups()
        a2,b2=re.match(r'([A-Z]+)(\d+)',r).groups()
        assert len(a1)==len(a2)==1 and b1==b2
        pos=[f'{k}{b1}' for k in string.ascii_uppercase[string.ascii_uppercase.index(a1):1+string.ascii_uppercase.index(a2)]]
        vv=[float(data[k]) for k in pos]
        assert vv==want,(span,vv,want)
        by[span]=vv
    out['embedded_workbooks'].append({'sha256':sha0,'file':inp['file'],'sheet':inp['sheet'],'verified_cached_numeric_cells':by})
print(json.dumps(out,ensure_ascii=False,indent=2))
