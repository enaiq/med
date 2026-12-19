#!/usr/bin/env python3
"""Read the authoritative GasHisSDB comparison Table 6 from its published PDF."""
import argparse
import hashlib
import itertools
import json
import re
import subprocess
from pathlib import Path
from decimal import Decimal
import numpy as np
from scipy.optimize import linprog

p=argparse.ArgumentParser()
p.add_argument("publisher_pdf")
args=p.parse_args()
f=Path(args.publisher_pdf)
pdftext=subprocess.check_output(["pdftotext","-f","11","-l","11","-layout",str(f),"-"], text=True)
table=pdftext.split("TABLE 6",1)[1].split("The bold text",1)[0]
labels=[(m,int(e),d) for d in (160,120,80) for (m,e) in (
    ("VGG16",100),("Inception-V3",100),("ResNet50",100),("ViT",100),("ViT",400 if d==160 else 500)
)]
rows=[]
buff={}
for l in table.splitlines():
    parts=re.search(r"\b(Abnormal|Normal)\s+(\d+\.\d)\s+(\d+\.\d)\s+(\d+\.\d)\s+(\d+\.\d)\s*$",l)
    if parts:
        buff[parts[1]]=list(parts.groups()[1:])
        if parts[1]=="Normal":
            assert set(buff)=={"Abnormal","Normal","Accuracy"},buff
            rows.append(buff); buff={}
    elif "Abnormal" in buff:
        m=re.search(r"(\d+\.\d{2})\s*$",l)
        if m: buff["Accuracy"]=m[1]
assert len(rows)==len(labels)==15
for j,r in enumerate(rows):
    assert len(r)==3
coef={
"Acc":((1,0,0,1),(1,1,1,1)),
"AbPre":((1,0,0,0),(1,0,1,0)),
"AbRec":((1,0,0,0),(1,1,0,0)),
"AbSpe":((0,0,0,1),(0,0,1,1)),
"AbF1":((2,0,0,0),(2,1,1,0)),
"NoPre":((0,0,0,1),(0,1,0,1)),
"NoRec":((0,0,0,1),(0,0,1,1)),
"NoSpe":((1,0,0,0),(1,1,0,0)),
"NoF1":((0,0,0,2),(0,1,1,2)),
}
def metric_names(r):
    v={"Acc":r["Accuracy"]}
    for k,z in zip(("Ab","No"),("Abnormal","Normal")):
        v.update({k+n:s for n,s in zip(("Pre","Rec","Spe","F1"),r[z])})
    return v
def interval(s):
    d=Decimal(s); half=Decimal(5).scaleb(d.as_tuple().exponent-1)
    return (d-half)/100,(d+half)/100
def feasible(v,excluded):
    A=[]
    for key,s in v.items():
        if key in excluded: continue
        n,d=(np.array(x,dtype=float) for x in coef[key])
        l,h=(float(x) for x in interval(s))
        A.extend((n-h*d,l*d-n))
    return linprog(np.zeros(4), A_ub=A,b_ub=np.zeros(len(A)),
                   A_eq=[[1,1,1,1]],b_eq=[1],bounds=[(0,1)]*4,method="highs").success
out=[]
for r,(m,e,d) in zip(rows,labels):
    v=metric_names(r)
    all_f=feasible(v,())
    cor=[]
    for a,b in (("AbRec","NoSpe"),("AbSpe","NoRec")):
        l,h=interval(v[a]); l2,h2=interval(v[b])
        cor.append({"fields":[a,b],"displayed_difference_pp":str(abs(Decimal(v[a])-Decimal(v[b]))),
                    "minimum_closed_rounding_interval_gap_pp":str(max(0,l-h2 if l>h2 else l2-h if l2>h else 0)*100)})
    repairs=[]
    if not all_f:
        for k in (1,2,3,4):
            repairs=[x for x in itertools.combinations(v,k) if feasible(v,x)]
            if repairs: break
    out.append({"model":m,"epochs":e,"patch_size":d,"printed_percent":v,
                "complement_checks":cor,
                "feasible_as_one_pooled_binary_confusion_matrix_after_rounding":all_f,
                "minimum_relaxation_field_sets_up_to_4":repairs})
print(json.dumps({
  "primary_doi":"10.3389/fmed.2022.1072109","table":"Table 6, PDF page 11",
  "pdf_sha256":hashlib.sha256(f.read_bytes()).hexdigest(),
  "complement_any_pair_mismatch_rows":sum(any(Decimal(q["minimum_closed_rounding_interval_gap_pp"])>0 for q in x["complement_checks"]) for x in out),
  "single_pooled_matrix_feasible_rows":sum(x["feasible_as_one_pooled_binary_confusion_matrix_after_rounding"] for x in out),
  "rows":out},indent=2,sort_keys=True))
