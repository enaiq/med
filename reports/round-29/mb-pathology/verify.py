#!/usr/bin/env python3
"""Reproduce aggregate cohort counts and survival landmarks. Python>=3.10, openpyxl, numpy, scipy, Pillow, lxml, PyMuPDF."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
import io
import json
from math import sqrt
from pathlib import Path
import re
from urllib.request import Request,urlopen
import warnings

import fitz
from lxml import etree
import numpy as np
from openpyxl import load_workbook
from PIL import Image
from scipy.stats import chi2

ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument("--cache",type=Path,default=Path("mb-cache"))
ap.add_argument("--out",type=Path,default=Path("results.json"))
ap.add_argument("--offline",action="store_true")
ap.add_argument("--review-dir",type=Path,help="Optionally extract original embedded figures for local inspection.")
args=ap.parse_args()
args.cache.mkdir(parents=True,exist_ok=True)
man=json.loads(Path(__file__).with_name("sources.json").read_text())


def acquire(r):
    p=args.cache/r["local_name"]
    if not p.exists():
        if args.offline:
            raise FileNotFoundError(p)
        with urlopen(Request(r["url"],headers={"User-Agent":"Mozilla/5.0"}),timeout=45) as rr:
            p.write_bytes(rr.read())
    b=p.read_bytes()
    if sha256(b).hexdigest()!=r["sha256"]:
        raise ValueError(f"Check new source version: {r['local_name']}")
    return b


src={r["local_name"]:acquire(r) for r in man["sources"]}
liu=etree.fromstring(src["PMC12343238.xml"])
zhao=etree.fromstring(src["PMC11998180.xml"])
cccg=etree.fromstring(src["PMC8528264.xml"])


def flat(el):
    return " ".join("".join(el.itertext()).split())


def table(doc,label):
    tw=next(t for t in doc.findall(".//table-wrap") if flat(t.find("label")).casefold()==label.casefold())
    return [[flat(c) for c in tr] for tr in tw.findall(".//tr")]


def leading_num(x):
    return int(re.match(r"\d+",x).group())


body=flat(liu.find("body"))
assert "ratio of 253:128." in body
assert body.count("58.8% ± 5% for the high-risk group") == 2
tab=table(liu,"Table 1")
counts=lambda k:[leading_num(x) for x in next(q[1:] for q in tab if q[0]==k) if re.match(r"\d+\b",x)]
assert counts("Average risk") == [265,58,73,17,117]
assert counts("High risk") == [116,5,33,10,68]
assert counts("male")[:1]+counts("female")[:1] == [253,128]
assert [int(x.split("=")[1]) for x in tab[1]] == [381,63,106,27,185]

# Public supplements are used for aggregate checks only. Ignore case codes and all genomic fields.
needed=["risk","sex","mol ","PFS(Y)","recurrence","OS(Y)","outcome"]
study=[{k:r[k].strip() for k in needed} for r in csv.DictReader(io.StringIO(src["DataSheet1.csv"].decode("utf-8-sig")))]
assert len(study)==381 and all(set(r.values()) - {""} == set(r.values()) for r in study)
sex={g:sum(r["sex"]==g for r in study) for g in ["1","2"]}
risk={g:sum(r["risk"]==g for r in study) for g in ["0","1"]}
mol={g:sum(r["mol "]==g for r in study) for g in ["1","2","3","4"]}
r_mol={g:[sum(r["risk"]==g and r["mol "]==m for r in study) for m in ["1","2","3","4"]] for g in risk}
assert list(sex.values())==[253,128] and list(risk.values())==[265,116] and list(mol.values())==[63,106,27,185]
assert r_mol=={"0":[58,73,17,117],"1":[5,33,10,68]}


def km(rows,tvar,evar,horizon=5.0):
    t=np.array([float(q[tvar]) for q in rows])
    e=np.array([int(q[evar]) for q in rows])
    S=1.0
    greenwood=0.0
    assert set(e)=={0,1}
    for et in sorted(set(t[(e==1)&(t<=horizon)])):
        n=int(sum(t>=et))
        d=int(sum((t==et)&(e==1)))
        S *= 1.0-d/n
        greenwood += d/(n*(n-d))
    return {"n":len(rows),"events_all_times":int(e.sum()),"years_at_risk_0_to_8":[int(sum(t>=j)) for j in range(9)],
            "S_at_5":S,"greenwood_se_at_5":S*sqrt(greenwood)}


fig3_printed={
    "PFS":{"all":[381,348,307,254,210,171,108,49,5],"average":[265,255,232,198,167,140,91,40,3],
           "high":[116,93,75,55,42,31,17,9,2]},
    "OS":{"all":[381,370,348,290,236,191,121,53,5],"average":[265,260,250,218,182,150,98,43,3],
          "high":[116,103,91,72,54,41,23,10,2]},
}
surv={}
for ep,(t,e) in {"PFS":("PFS(Y)","recurrence"),"OS":("OS(Y)","outcome")}.items():
    d={k:km([r for r in study if q is None or r["risk"]==q],t,e) for k,q in (("all",None),("average","0"),("high","1"))}
    p=fig3_printed[ep]
    for k in ("average","high"):
        assert d[k]["years_at_risk_0_to_8"]==p[k]
    d["publication_at_risk"]=p
    d["all_minus_sum_of_published_subgroups"]=[x-y-z for x,y,z in zip(p["all"],p["average"],p["high"])]
    surv[ep]=d
assert round(100*surv["PFS"]["high"]["S_at_5"],1)==48.4
assert round(100*surv["OS"]["high"]["S_at_5"],1)==58.8
for endpoint,key,expected in [("PFS","average",(78.7,2.6)),("OS","average",(88.0,2.1)),("OS","high",(58.8,5.0))]:
    ss=surv[endpoint][key]
    assert tuple(round(100*ss[k],1) for k in ("S_at_5","greenwood_se_at_5"))==expected

# Digitize the local line at the 5-year mark in the published complete Figure 3.
raster=np.asarray(Image.open(io.BytesIO(src["fonc-15-1597123-g003.jpg"])).convert("RGB"),dtype=np.int16)
assert raster.shape==(1166,642,3)
trace={}
for ep, xvals, yrange, zeros in [("PFS",[540,541,542],[360,409],[460,307]),
                                  ("OS",[201,202],[930,985],[1052,899])]:
    ys=[]
    for x in xvals:
        r,g,b=raster[slice(*yrange),x].T
        yy=yrange[0]+np.flatnonzero((r-g>60)&(r-b>60))
        ys += yy.tolist()
    med=float(np.median(ys))
    trace[ep]={"near_five_year_pixel_columns":xvals,"y_search":yrange,"red_line_median_y":med,
               "y_at_0_and_1":zeros,"figure_probability_approx":(zeros[0]-med)/(zeros[0]-zeros[1])}
    assert abs(trace[ep]["figure_probability_approx"]-surv[ep]["high"]["S_at_5"])<0.012
flow_transcript=[61,111,30,178]
flow_shape=Image.open(io.BytesIO(src["fonc-15-1597123-g001.jpg"])).size
fig_shapes={"liu_flow_jpeg":list(flow_shape),"liu_surv_jpeg":[642,1166]}
p0=fitz.open(stream=src["PMC12343238.pdf"],filetype="pdf")
p1=fitz.open(stream=src["PMC11998180.pdf"],filetype="pdf")
assert any("58.8%" in p0[i].get_text() for i in range(2,4))
if args.review_dir:
    args.review_dir.mkdir(parents=True,exist_ok=True)
    for pdf,idx,name in [(p0,3,"liu-flow"),(p0,6,"liu-survival"),(p1,4,"zhao-fig1"),(p1,5,"zhao-roc"),
                         (p1,6,"zhao-fig3"),(p1,7,"zhao-fig4")]:
        x=pdf[idx].get_images()[0][0]
        data=pdf.extract_image(x)
        (args.review_dir/(name+"."+data["ext"])).write_bytes(data["image"])

# Recreate Zhao's published marginal tables from the original upstream clinical workbook.
with warnings.catch_warnings():
    warnings.simplefilter("ignore",UserWarning)
    book=load_workbook(io.BytesIO(src["cav-s1.xlsx"]),read_only=True,data_only=True)
    lines=iter(book["Sheet1"].iter_rows(min_row=2,max_col=9,values_only=True))
    header=next(lines)
    assert header==("Study_ID","Age","AgeGroup","Gender","histology","Met status (1 Met, 0 M0)","Dead","OS (years)","Subgroup")
    clin=[r[1:] for r in lines]
accept=[r for r in clin if all(v not in (None,"NA","") for v in r)]
assert len(clin)==763 and len(accept)==432
tu=table(zhao,"Table 1")
getpub=lambda labels:[leading_num(next(q[1] for q in tu if q[0]==lab)) for lab in labels]
sets={
 "age":(1,["0-3","4-10","10-17","18+"],["0–3","4–9","10–17","≥18"]),
 "sex":(2,["F","M"],["Female","Male"]),
 "histology":(3,["Classic","Desmoplastic","LCA","MBEN"],["CMB","DNMB","LCA","MBEN"]),
 "metastasis":(4,[0,1],["No","Yes"]),
 "subgroup":(7,["Group3","Group4","SHH","WNT"],["Group 3","Group 4","SHH","WNT"]),
}
marg={}
for name,(col,old,new) in sets.items():
    rec=[sum(q[col]==z for q in accept) for z in old]
    got=getpub(new)
    assert rec==got
    marg[name]={"source_bin_order":old,"publication_label_order":new,"count":rec}
age_counts=[sum(a<=float(r[0])<b for r in accept) for a,b in zip([0.,4.,10.,18.],[4.,10.,18.,100.])]
in_wrong=[r for r in accept if r[1]=="4-10" and 3<=float(r[0])<4]
assert len(in_wrong)==20 and age_counts==[82,204,105,41]
assert sum(float(r[0])==3 for r in in_wrong)==12
clinical_deaths=int(sum(r[5] for r in accept))
zroc=(0.564+0.800)/2.0
assert clinical_deaths==118 and round(53/94,3)==0.564 and 28/35==0.8
cc=table(cccg,"Table 1.")
ccvals={r[0]:leading_num(r[1]) for r in cc if r[0] in ["WNT","SHH","Group 3 or 4","MB, NOS"]}
assert list(ccvals.values())==[19,35,65,2]
res={"liu_2025":{"risk_coded_0_1":risk,"sex_codes_1_2":sex,"subtype_counts_codes_1_to_4":mol,
                 "risk_by_subtype":r_mol,"figure1_subtype_counts":flow_transcript,
                 "figure1_subtype_sum":sum(flow_transcript),
                 "survival":surv,"figure3_high_risk_raster_check":trace},
     "zhao_2025":{"source_complete_cases":len(accept),"source_total":len(clin),"table1_matches":marg,
                  "age_numeric_bins_0_4_10_18":age_counts,"age_3_through_under_4_in_4_to_9_label":len(in_wrong),
                  "exactly_age_3_in_4_to_9_label":sum(float(r[0])==3 for r in in_wrong),
                  "observed_deaths_complete_cohort":clinical_deaths,
                  "figure2B_ROC_positive_control":{"printed_specificity":0.564,"printed_sensitivity":0.800,
                    "triangle_trapezoids_auc":zroc,
                    "compatible_stratified_validation_confusion_counts_tn_tp":[53,28],
                    "compatible_validation_neg_pos_total":[94,35]}},
     "cccg_grouping_control":{"assayed":sum(ccvals.values()),"assigned":sum(ccvals.values())-ccvals["MB, NOS"],"by_label":ccvals},
     "figure_pixel_dimensions":fig_shapes}
args.out.write_text(json.dumps(res,ensure_ascii=False,sort_keys=True,indent=2)+"\n")
