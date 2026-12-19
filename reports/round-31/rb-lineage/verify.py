#!/usr/bin/env python3
"""Verify assay counts, image tracks, age and tissue labels. Python>=3.10, numpy, lxml, Pillow, PyMuPDF."""
import argparse
from collections import Counter,defaultdict
import csv
import gzip
from hashlib import sha256
import io
from itertools import product
import json
from pathlib import Path
import re
from urllib.request import Request,urlopen

import fitz
from lxml import etree,html
import numpy as np
from PIL import Image

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--cache",type=Path,default=Path("rb-cache"))
p.add_argument("--out",type=Path,default=Path("results.json"))
p.add_argument("--offline",action="store_true")
p.add_argument("--review-dir",type=Path,help="Render publication page 94 and the primary Collin age table locally.")
a=p.parse_args()
a.cache.mkdir(parents=True,exist_ok=True)


def load(e):
    f=a.cache/e["local_name"]
    if not f.exists():
        if a.offline: raise FileNotFoundError(f)
        with urlopen(Request(e["url"],headers={"User-Agent":"Mozilla/5.0"}),timeout=60) as w:
            f.write_bytes(w.read())
    b=f.read_bytes()
    if sha256(b).hexdigest()!=e["sha256"]:raise ValueError("Source bytes changed: "+e["local_name"])
    return b


S={e["local_name"]:load(e) for e in json.loads(Path(__file__).with_name("sources.json").read_text())["sources"]}


def flat(i):
    return " ".join("".join(i.itertext()).split())


def jats(n):
    return etree.fromstring(S[n])


def matrix(n):
    m=defaultdict(list)
    with gzip.open(io.BytesIO(S[n]),"rt",encoding="utf-8",errors="replace") as f:
        for s in f:
            if s.startswith("!series_matrix_table_begin"):break
            if s.startswith(("!Series_","!Sample_")):
                z=next(csv.reader([s],delimiter="\t"));m[z[0]].append(z[1:])
        columns=next(csv.reader([next(f)],delimiter="\t"))
    assert columns[0]=="ID_REF" and columns[1:]==m["!Sample_geo_accession"][0]
    return m


refs={}
for f in ["110811","24673","58780"]:
    m=matrix("g"+f+".gz")
    refs[f]={"m":m,"n":len(m["!Sample_geo_accession"][0]),
             "source_type_counts":dict(Counter(m["!Sample_source_name_ch1"][0])),
             "platform":m["!Series_platform_id"][0][0]}

g110=refs["110811"];g246=refs["24673"];g587=refs["58780"]
assert g110["source_type_counts"]=={"Retinoblastoma":28,"Matched normal retina":3,"Matched retinocytoma":3}
assert g246["source_type_counts"]=={"Retinoblastoma -Chemotreated":6,"Retinoblastoma -NO Chemotreated":3,"Retina from healthy adult":2}
cd246=g246["m"]; adult=[i for i,k in enumerate(cd246["!Sample_source_name_ch1"][0]) if k=="Retina from healthy adult"]
assert all(cd246["!Sample_characteristics_ch1"][1][i]=="cell type: primary cultured cells" for i in adult)
adult_src=flat(jats("PMC3785389.xml").find("body"))
assert "2 normal adult retina samples" in adult_src and "2 cadaveric eyeball" in adult_src
r587=g587["m"]
titles=r587["!Sample_title"][0]
tumor=[(i,t.split(" ",1)[0]) for i,t in enumerate(titles) if t.startswith("RB")]
grp=defaultdict(list)
for i,t in tumor:
    grp[re.sub(r"_REP[12]$","",t)].append(i)
rep=[v for v in grp.values() if len(v)>1]
assert len(tumor)==63 and len(grp)==59 and len(rep)==4
assert all(len(v)==2 and len(set(r587["!Sample_characteristics_ch1"][0][i] for i in v))==1
           and {titles[i].split(" ",1)[0].split("_")[-1] for i in v}=={"REP1","REP2"} for v in rep)
assert Counter(r587["!Sample_characteristics_ch1"][2])=={"tissue: retinoblastoma":63,"tissue: fetal retina":3}


def img(n):
    return np.asarray(Image.open(io.BytesIO(S[n])).convert("RGB"),dtype=np.int16)


f6=img("eye5880-6.jpg");f1=img("eye5880-1.jpg")
assert f6.shape[:2]==(1916,2677) and f1.shape[:2]==(3895,2774)
roi=[433,45,1941,860]
bin_edges=np.mean(f6[roi[1]:roi[3],roi[0]:roi[2]],axis=(0,2))
freq=np.abs(np.fft.rfft(bin_edges-bin_edges.mean()))
num=int(np.argmax(freq[1:])+1)
assert num==104
x6=np.rint(433+(np.arange(num)+.5)*(1941-433)/num).astype(int)
rgb6=f6[923,x6]
n6=int(sum((rgb6[:,1]-rgb6[:,0]>25)&(rgb6[:,1]-rgb6[:,2]>20)))
r6=int(sum((rgb6[:,0]-rgb6[:,1]>45)&(rgb6[:,0]-rgb6[:,2]>50)))
assert (n6,r6)==(8,96)
# Read two annotations in Figure 1C independently of the Figure 6 status strip.
x1=np.rint(529+(np.arange(num)+.5)*(2113-529)/num).astype(int)
labels=["GSE110811","GSE24673","GSE58780"]
recovered=None
for dx,dy in product((-1,0,1),(-2,0,2)):
    v=f1[1800+dy,x1+dx]
    color=np.where(v[:,1]>160,2,np.where(v[:,2]<160,0,1))
    is_rb=f1[1768+dy,x1+dx][:,2]>140
    record={k:{"Normal":int(sum((color==ii)&~is_rb)),"RB":int(sum((color==ii)&is_rb))}
            for ii,k in enumerate(labels)}
    if recovered is None:recovered=record
    assert recovered==record
assert recovered=={"GSE110811":{"Normal":3,"RB":28},"GSE24673":{"Normal":2,"RB":9},"GSE58780":{"Normal":3,"RB":59}}

eye=fitz.open(stream=S["eye5880.pdf"],filetype="pdf")
ec=" ".join(" ".join(q.get_text() for q in eye[:5]).split())
assert "GSE24673" in ec and "96" in ec and "正常胎儿视网膜" in ec
col=fitz.open(stream=S["PMC8132003.pdf"],filetype="pdf")
if a.review_dir:
    a.review_dir.mkdir(parents=True,exist_ok=True)
    for k,d,ii in [('yke-p94',eye,2),('collin-cases',col,2)]:
        d[ii].get_pixmap(matrix=fitz.Matrix(1.8,1.8)).save(a.review_dir/(k+'.png'))

ch=html.fromstring(S["cjb-j.html"])
s=" ".join(ch.text_content().split())
for phrase in ["患病4个月的RB肿瘤癌旁组织(GSM5065164)","患病2年的RB肿瘤实质部分(GSM5065167)",
               "3 626个细胞来自RB肿瘤组织","3 044个细胞","共581个细胞","1 635个来自RB癌旁组织",
               "2年的肿瘤组织中含量最多的是穆勒胶质细胞(Muller Glia)，占比39.5%",
               "2年的肿瘤组织中含量最高的细胞类型是G2细胞亚群(占比49.7%)"]:
    assert phrase in s,phrase
q=S["g166173.quick"].decode()
records={}
for b in q.split("^SAMPLE = ")[1:]:
    me=defaultdict(list)
    ll=b.splitlines()
    for row in ll:
        if row.startswith("!") and " = " in row:
            k,v=row.split(" = ",1);me[k].append(v)
    records[ll[0]]=me
assert len(records)==13
ss=[records["GSM506516"+str(i)] for i in (4,5,6,7)]
strata=[next(q.split(": ",1)[1] for q in o["!Sample_characteristics_ch1"] if q.startswith("developmental stage:")) for o in ss]
names=[o["!Sample_title"][0] for o in ss]
assert strata==["Retinoblastoma_4months"]*2+["Retinoblastoma_2years"]*2
assert ["Normal_Tissue" in n for n in names]==[True,False,True,False]
src=flat(jats("PMC8132003.xml").find("body"))
assert "4.5-month-old" in src and "34-month-old" in src and "from both donors" in src
assert "non-germline retinoblastoma" in src and "germline retinoblastoma at presentation" in src
design=[[1,0,0],[1,1,1]]
rank=int(np.linalg.matrix_rank(np.array(design)))
assert rank==2
data={
 "yan_ke_xue_bao_10.12419_25041401":{
   "figure6":{"dimensions":[2677,1916],"crop_xyxy":roi,"dominant_non_dc_columns":num,"status_center_y":923,"normal":n6,"RB":r6},
   "figure1c":{"dimensions":[2774,3895],"track_x_extent":[529,2113],"type_y":1768,"project_y":1800,
               "matched_sampling_variants":9,"class_counts_by_source":recovered},
   "geo_source_rows":{k:refs[k]["n"] for k in refs},
   "normal_sources":{"fetal_GSE58780":3,"matched_normal_GSE110811":3,"adult_GSE24673":2},
   "g24673_tumor_treatment_partition":[6,3],
   "g110811_excluded_retinocytoma":3,
   "g58780_tumor_array_rows":63,"g58780_normalized_tumor_material_labels":59,"g58780_repeated_two_array_groups":4,
 },
 "cjb_10.13345_j.cjb.220491":{
   "original_repository_age_aliases":["4months","4months","2years","2years"],
   "original_published_age_months_approx":[4.5,34],
   "original_stated_tumor_donors":2,"tumor_donors_per_comparison_group":[1,1],
   "source_rna_series_total":len(records),
   "design_intercept_reported_duration_indicator_donor_indicator":design,"design_rank":rank,
   "published_overall_cell_total":5260,"published_tumor_total":3626,
   "tumor_observations_by_group":[3044,581],"retinoblastoma_tumor_cells_from_components":3044+581,
   "listed_non_tumor_observations_by_group":[335,1300],"combined_from_four_components":3044+581+335+1300,
   "same_reported_group_two_top_labels":{"Muller_Glia":39.5,"G2":49.7},
 }}
a.out.write_text(json.dumps(data,sort_keys=True,ensure_ascii=False,indent=2)+"\n")
