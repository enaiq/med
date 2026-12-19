#!/usr/bin/env python3
"""Multiplicity sensitivity for REMBRANDT deposited expression; not the published ComBat pipeline."""
import csv
import gzip
import hashlib
import io
import json
import math
import re
import urllib.request

import numpy as np
from scipy.stats import t

BASE="https://ftp.ncbi.nlm.nih.gov/geo/series/"
K={"GSE108474":"6fc61e4c7355f9451ac7e40a4e41f66373e0e9c3adf891789ac18e78a4d2abd3",
   "GSE68848":"cd0cd7e365dea0ce4ee17e082013b59578c4fd3809621d4a54446dd7996e2ae0"}
PROBES={"200967_at":"PPIB","200968_s_at":"PPIB","204945_at":"PTPRN"}


def load(g, target):
    url=f"{BASE}{g[:-3]}nnn/{g}/matrix/{g}_series_matrix.txt.gz"
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"Mozilla/5.0"}),timeout=60) as f:
        b=f.read()
    assert hashlib.sha256(b).hexdigest()==K[g]
    m={}
    values={}
    with gzip.open(io.BytesIO(b),"rt",encoding="latin1") as f:
        for line in f:
            if line.startswith("!Sample_"):
                q=next(csv.reader([line],delimiter="\t"))
                m.setdefault(q[0][8:],[]).append(q[1:])
            if line.startswith("!series_matrix_table_begin"):break
        for line in f:
            if line.startswith("!series_matrix_table_end"):break
            h=line.split("\t",1)[0].strip('"')
            if h in target:
                q=next(csv.reader([line],delimiter="\t"))
                values[h]=[float(z) if z and z.lower() not in {"null","na","nan"} else float("nan") for z in q[1:]]
    cs={}
    for i,k in enumerate(m["geo_accession"][0]):
        a=next(z[i] for z in m["supplementary_file"] if z[i].lower().endswith(".cel.gz"))
        key=re.sub(r"^GSM\d+_","",a.split("/")[-1],flags=re.I).upper()
        desc=" ".join(z[i] for z in m.get("description",[]))
        status=" ".join(z[i] for z in m["characteristics_ch1"])
        cls="gbm" if re.search(r"glioblastoma|\bGBM\b",status,re.I) else (
            "normal" if re.search(r"non.tumor|disease: normal\b",status,re.I) else "other")
        cs[key]=(k,cls,"duplicate specimen: no data in matrix." in desc.lower(),
                 {h:v[i] for h,v in values.items()})
    return cs


def welch(cases,ctrl):
    a,b=np.asarray(cases),np.asarray(ctrl)
    d=a.mean()-b.mean()
    u=a.var(ddof=1)/len(a);v=b.var(ddof=1)/len(b)
    se=math.sqrt(u+v); df=(u+v)**2/(u*u/(len(a)-1)+v*v/(len(b)-1))
    delta=t.ppf(.975,df)*se
    return {"case_n":len(a),"normal_n":len(b),"GBM_minus_normal":float(d),
            "naive_Welch_SE":se,"naive_Welch_P":float(2*t.sf(abs(d/se),df)),
            "naive_95_CI":[float(d-delta),float(d+delta)]}


if __name__=="__main__":
    newest=load("GSE108474",set(PROBES))
    old=load("GSE68848",set(PROBES))
    unique_all={k:s for k,s in old.items() if s[1] in {"gbm","normal"}}
    shared_eligible={k:newest[k] for k in newest
                     if newest[k][1] in {"gbm","normal"} and not newest[k][2]}
    assert len(unique_all)==256 and len(shared_eligible)==249
    assert set(shared_eligible).issubset(unique_all)
    assert all(newest[k][1]==old[k][1] for k in shared_eligible)
    output={}
    for p,g in PROBES.items():
        r={}
        for cls in ("gbm","normal"):
            unique=[s[3][p] for _,s in unique_all.items() if s[1]==cls]
            duplicate=unique+[old[k][3][p] for k in shared_eligible if old[k][1]==cls]
            assert np.isfinite(duplicate).all()
            r[cls]=(unique,duplicate)
        u=welch(r["gbm"][0],r["normal"][0]);v=welch(r["gbm"][1],r["normal"][1])
        output[p]={"gene":g,"unique":u,"identity_duplicates_as_if_independent":v,
                   "naive_SE_ratio_duplicates_over_unique":v["naive_Welch_SE"]/u["naive_Welch_SE"]}
    print(json.dumps(output,indent=2,sort_keys=True,allow_nan=False))
