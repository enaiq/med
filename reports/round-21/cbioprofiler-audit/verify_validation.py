#!/usr/bin/env python3
"""External validation replay. Requires R and its archived survivalROC 1.0.3."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import sha256
from io import BytesIO,TextIOWrapper
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import fitz
import numpy as np
import pandas as pd

from verify_meta import PMC, read, SOURCE_INFO

REV="6a7129734e1940cf151ba09194f0b0d6f91420fc"
REG={
 "article.pdf":(PMC+"/PMC11464420.1.pdf","8193f7b489b90e16792c2f835e51f0f6a9f0bed7d97361f3bb22935ffc7c5336"),
 "supp.zip":SOURCE_INFO["supp.zip"],
 "cbioprof-paper.zip":(f"https://codeload.github.com/liuxiaoping2020/CBioProfiler/zip/{REV}","b4b0bcedc9b8b31402059c0a2434715f21437947d58e1677b2f53c35df4ed458"),
 "GSE31210_matrix.gz":("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE31nnn/GSE31210/matrix/GSE31210_series_matrix.txt.gz",
    "6d74024711fcb64ce6a6db3565682045e140b60ecdc8c214302e25b8f92847fb"),
 "TCGA_CDR.tsv":("https://pancanatlas.xenahubs.net/download/Survival_SupplementalTable_S1_20171025_xena_sp",
    "a5e704158bb5c51cded8a368accd999dfb259d428e88bbb0c4386078c5df9617"),
 "TCGA_LUAD_clinical.tsv":("https://tcga.xenahubs.net/download/TCGA.LUAD.sampleMap%2FLUAD_clinicalMatrix",
    "0e7a7fa7773a44326d2270160201b059c50c8a0c75359359a8639772497db59a"),
}

def maps(b):
    S={}
    with ZipFile(BytesIO(b)) as z:
        for k in (5,6):
            v=pd.read_excel(BytesIO(z.read(f"Table S{k}-done.xlsx")),header=None)
            v=v.loc[v[1].astype(str).str.startswith("Subtype "),:]
            v.columns=["key","g"]
            v["Subtype"]=v["g"].str[-1].astype(int)
            v["key"]=v.key.str.replace(".", "-", regex=False)
            assert v.key.is_unique
            S[k]=v[["key","Subtype"]]
    return S

def join(b):
    S=maps(b["supp.zip"])
    with TextIOWrapper(gzip.GzipFile(fileobj=BytesIO(b["GSE31210_matrix.gz"]))) as f:
        rows=[]
        for l in f:
            if l.startswith("!series_matrix_table_begin"):break
            if l.startswith("!Sample_geo_accession"): keys=[x.strip('"') for x in l.strip().split("\t")[1:]]
            if l.startswith("!Sample_characteristics_ch1"):
                a=[x.strip('"').split(": ",1) if ": " in x else ("",x.strip('"')) for x in l.rstrip("\n").split("\t")[1:]]
                rows.append(a)
    g=pd.DataFrame([dict([("key",k)]+[(key,val) for key,val in col if key]) for k,col in zip(keys,zip(*rows))])
    g=S[5].merge(g,on="key",how="left",validate="one_to_one")
    g["time"]=pd.to_numeric(g["days before death/censor"],errors="coerce")
    g["event"]=g.death.map(dict(dead=1,alive=0))
    g["RFS.time"]=pd.to_numeric(g["days before relapse/censor"],errors="coerce")
    g["RFS"]=g.relapse.map({"relapsed":1,"not relapsed":0})
    g["exclude"]=g["exclude for prognosis analysis due to incomplete resection or adjuvant therapy"].eq("exclude").astype(int)
    q=pd.read_csv(BytesIO(b["TCGA_CDR.tsv"]),sep="\t")
    q=q[q["cancer type abbreviation"]=="LUAD"].rename(columns={"_PATIENT":"key"})
    for c in ["OS","OS.time","PFI","PFI.time","DSS","DSS.time"]:
        assert (q.groupby("key")[c].nunique()<2).all()
    v=S[6].merge(q.drop_duplicates("key"),on="key",how="left",validate="one_to_one")
    old=pd.read_csv(BytesIO(b["TCGA_LUAD_clinical.tsv"]),sep="\t")
    old.rename(columns={"_PATIENT":"key"},inplace=True)
    old["primary"]=old.sampleID.str.endswith("-01")
    old=old.sort_values("primary",ascending=False).drop_duplicates("key")
    old["event_m"]=old.vital_status.map({"LIVING":0,"DECEASED":1})
    old["time_m"]=np.where(old.event_m.eq(1),old.days_to_death,old.days_to_last_followup)
    v=v.merge(old[["key","event_m","time_m"]],on="key",validate="one_to_one")
    assert len(g)==g["event"].notna().sum()==226
    assert len(v)==v["OS"].notna().sum()==497
    return g[["Subtype","time","event","RFS.time","RFS","exclude"]],v[["Subtype","OS","OS.time","PFI","PFI.time","DSS","DSS.time","time_m","event_m"]]

def figure(b,g,v):
    d=fitz.open(stream=b["article.pdf"],filetype="pdf")
    p=d[10]
    H=p.get_text("blocks")
    ext=[q[4] for q in H if 185<q[0]<190 and 259<q[1]<261][0]
    train=[q[4] for q in H if 60<q[0]<62 and 259<q[1]<261][0]
    isince=[q[4] for q in H if 199<q[0]<201 and 254<q[1]<255][0]
    assert "OS (day)" in isince
    assert "P = 0.0054" in p.get_text() and "P = 0.00014" in p.get_text()
    gt=np.array([int(i) for i in re.findall(r"\d+",train)]).reshape(4,5)
    vt=np.array([int(i) for i in re.findall(r"\d+",ext)]).reshape(4,6)
    def risk(d,k,t):
        return np.array([[sum(r[k]>=h) for h in t] for _,r in d.groupby("Subtype")])
    literal=risk(v,"OS.time",[0,50,100,150,200,250]); correct=risk(v,"OS.time",[i*30 for i in [0,50,100,150,200,250]])
    t=risk(g,"time",[0,1000,2000,3000,4000])
    # At a positive displayed tick h and printed n at risk, the
    # feasible days/tick scale is (time[n]/h, time[n-1]/h] in descending order.
    lower, upper = 0., float("inf")
    for subtype, rows in v.groupby("Subtype"):
        survival_days = np.sort(rows["OS.time"])[::-1]
        for h,n in zip([50,100,150,200,250],vt[subtype-1,1:]):
            if n < len(survival_days):
                lower=max(lower,survival_days[n]/h)
            if n:
                upper=min(upper,survival_days[n-1]/h)
    assert lower==29.98 and upper==30.02
    assert (vt==correct).all() and (gt==t).all() and (vt==literal).sum()==4
    return {"published_Fig7E_4x6":vt.tolist(),"from_public_CDR_same_days_literal_4x6":literal.tolist(),
            "from_public_CDR_30_day_month_4x6":correct.tolist(),"training_printed_and_reconstructed_days_4x5":gt.tolist(),
            "true_days_match":int((vt==literal).sum()),"scaled_match":int((vt==correct).sum()),
            "exact_common_days_per_unit_interval_lower_exclusive_upper_inclusive":[float(lower),float(upper)],
            "matched_n": {"training":len(g),"external":len(v)}}

def run(r,b,g,v):
    with TemporaryDirectory(prefix="cbio-verification-") as td:
        d=Path(td)
        g.to_csv(d/"g.tsv",sep="\t",index=False,na_rep="NA")
        v.to_csv(d/"v.tsv",sep="\t",index=False,na_rep="NA")
        zz=ZipFile(BytesIO(b["cbioprof-paper.zip"]))
        f=next(x for x in zz.namelist() if x.endswith("/inst/app/funcs.R"))
        fbytes=zz.read(f)
        (d/"src.R").write_bytes(fbytes)
        vt=Path(__file__).with_name("verify_validation.R")
        args=[str(d/t) for t in ["g.tsv","v.tsv","src.R","out.tsv"]]
        cmd=["Rscript",str(vt),*args] if r is None else [r,"--vanilla","--slave","-f",str(vt),"--args",*args]
        subprocess.run(cmd,check=True)
        result={}
        for line in (d/"out.tsv").read_text().splitlines():
            k,*a=line.split("\t")
            result[k]=[float(z) for z in a]
    assert [round(z,3) for z in result["training_fitted_NNE_GEO_day"]]==[.777,.671,.721,.755]
    return result

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path)
    p.add_argument("--r-exec",help="absolute path of the underlying R executable (default uses Rscript)")
    a=p.parse_args()
    with ThreadPoolExecutor(max_workers=4) as ex: b=dict(zip(REG,ex.map(lambda k:read(k,a.source_dir,REG),REG)))
    g,v=join(b)
    ans={"sources":{k:{"url":u,"sha256":h} for k,(u,h) in REG.items()},
         "figure7":figure(b,g,v),"reported_figure_S17_A":[.777,.671,.721,.755],
         "reported_figure_S17_B":[.574,.577,.581,.611],"verification_and_source_controls":run(a.r_exec,b,g,v)}
    print(json.dumps(ans,indent=2,ensure_ascii=False,sort_keys=True,allow_nan=False))

if __name__=="__main__":main()
