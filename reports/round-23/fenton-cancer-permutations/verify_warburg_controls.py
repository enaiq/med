#!/usr/bin/env python3
"""Warburg supplement S7, public T-series counts, and aggregate array control."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import gzip
from io import BytesIO,TextIOWrapper
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np
from openpyxl import load_workbook
from scipy.stats import t

from verify import PMC, SOURCES, read, txt

REG={
 "PMC6818181.1.xml":SOURCES["PMC6818181.1.xml"],
 "GEO-upstream.xml":(PMC+"/PMC3531908.1/PMC3531908.1.xml","f6144b69d0351534dca50024d43aa5283cd194f1740d9ba6968f6f71b280d216"),
 "mmc10.xlsx":(PMC+"/PMC6818181.1/mmc10.xlsx","6d0b3d045544a397b417d61ad55fa1f66dddc1667fc492a5d4da84f4fe6aa3bd"),
 "mmc9.docx":(PMC+"/PMC6818181.1/mmc9.docx","ad3c51bc719103f5d9f441f8b8a21d92821fbe41e0a5aa5eb7ad59323c72f6fa"),
 "GSE11292.gz":("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11292/matrix/GSE11292_series_matrix.txt.gz",
                  "16dff00d60274f7d984abf9ba70e24223fa2843c0a976e58aea09c1096c4aef7"),
 "GPL570.annot.gz":("https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
                  "d7cd44352127b1e34f3a720ebea86093ef255a38f1612a85a2962b71bde8f394"),
}
GENES=["ATP6V0B","SLC16A1","SLC4A2","SLC9A9","SLC26A6"]
W={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}

def matrix(src,annot,gene_lists):
    probes=defaultdict(list)
    with TextIOWrapper(gzip.GzipFile(fileobj=BytesIO(annot))) as z:
        for line in z:
            if line.startswith("ID\t"):
                assert line.split("\t")[2]=="Gene symbol"
                break
        for line in z:
            a=line.rstrip("\r\n").split("\t")
            if len(a)>=3:
                for g in a[2].split(" /// "):
                    if g in gene_lists:
                        probes[g].append(a[0])
    ids={n for q in probes.values() for n in q}
    X={}
    with TextIOWrapper(gzip.GzipFile(fileobj=BytesIO(src))) as f:
        for line in f:
            if line.startswith("!Sample_title"):
                titles=line.rstrip().replace('"',"").split("\t")[1:]
            if line.startswith("!Sample_data_processing"):
                proc=line
            if line.startswith("!series_matrix_table_begin"):
                break
        assert "MAS 5.0" in proc
        assert next(f).startswith('"ID_REF"')
        for line in f:
            a=line.split("\t",1)
            if len(a)==2 and (k:=a[0].strip('"')) in ids:
                X[k]=np.fromstring(a[1],sep="\t",dtype=float)
    index={}
    for j,s in enumerate(titles):
        if (m:=re.fullmatch(r"Human_(Treg|Teff)(_repeated)?_T(\d+)min",s)):
            index[m[1],bool(m[2]),int(m[3])]=j
    assert len(titles)==81 and len(index)==75
    return X,probes,index

def read_psm(blob):
    with ZipFile(BytesIO(blob)) as z:
        d=ET.fromstring(z.read("word/document.xml"))
    for r in d.findall(".//w:tr",W):
        row=["".join(x.text or "" for x in c.findall(".//w:t",W)) for c in r.findall("w:tc",W)]
        if row[0]=="Proteasome genes":
            psm=[x.strip() for x in row[1].split(",")]
            assert len(set(psm))==39
            return psm
    raise ValueError("Proteasome list not found")

def p_pearson(r,n):
    return 2*t.sf(r*np.sqrt((n-2)/(1-r*r)),n-2)

def tabular(b):
    w=load_workbook(BytesIO(b),data_only=True,read_only=True)
    rows=list(w.active.values)
    found=[]
    for k in range(4,49,3):
        if not rows[k][0]:
            continue
        for j in range(1,15):
            r,p,ci=(rows[k+i][j] for i in (0,1,2))
            if not isinstance(r,(int,float)) or not isinstance(p,(int,float)):
                continue
            if (m:=re.fullmatch(r"\[(-?[\d.]+),\s*(-?[\d.]+)\]",str(ci))):
                lo,hi=map(float,m.groups())
                if r<lo-.001 or r>hi+.001:
                    found.append({"worksheets_rows_Excel":[k+1,k+2,k+3],
                                  "Excel_column":chr(65+j),"cancer":rows[3][j],
                                  "pair":rows[k][0].replace("_Coefficient",""),
                                  "r":r,"p":p,"CI":[lo,hi]})
    assert [(v["cancer"],v["pair"]) for v in found]==[("LUAD","SLC26A6"),("KIRC","SLC9A2")]
    NPC=[(k,r) for k,r in enumerate(rows,1) if isinstance(r[0],str) and "GSE" in r[0]
            and isinstance(r[2],(int,float)) and isinstance(r[3],(int,float))]
    # BH across the complete finite NPC panel; provide denominators and all rows.
    pp=np.array([r[3] for _,r in NPC])
    idx=np.argsort(pp)
    q=np.zeros_like(pp); q[idx]=np.minimum.accumulate((pp[idx]*len(pp)/np.arange(1,len(pp)+1))[::-1])[::-1]
    q=np.minimum(q,1)
    detail={}
    for (line,row),adj in zip(NPC,q):
        name,g,r,p,ci=row[:5]
        if name.startswith("GSE11292"):
            possible=[n for n in range(5,101) if p_pearson(min(.99999,abs(r)+.0005),n)<=p<=
                      p_pearson(max(0.,abs(r)-.0005),n)]
            key="Treg" if "Regulatory" in name else "Teff"
            detail.setdefault(key,{})[g]={"row":line,"r":r,"p":p,"CI":ci,"BH_all_NPC_panel":float(adj),
                                        "n_compatible_with_normal_3_decimal_pearson":[int(n) for n in possible]}
    assert detail["Treg"]["ATP6V0B"]["n_compatible_with_normal_3_decimal_pearson"]==[31]
    assert detail["Teff"]["ATP6V0B"]["n_compatible_with_normal_3_decimal_pearson"]==[32]
    assert all(31 in v["n_compatible_with_normal_3_decimal_pearson"] for v in detail["Treg"].values())
    assert all(32 in v["n_compatible_with_normal_3_decimal_pearson"] for v in detail["Teff"].values())
    return {"cancer_point_estimate_outside_paired_interval":found,
            "NPC_finite_rows":len(NPC),
            "NPC_raw_under_point05":int(sum(pp<.05)),
            "NPC_BH_under_point05":int(sum(q<.05)),
            "nominal_pearson_sample_size_fingerprint":detail}

def aggregate(blobs):
    psm=read_psm(blobs["mmc9.docx"])
    X,probes,index=matrix(blobs["GSE11292.gz"],blobs["GPL570.annot.gz"],psm+GENES)
    out={}
    for name in ("Treg","Teff"):
        rows=[(mins,rep,j) for (kind,rep,mins),j in index.items() if kind==name]
        late=sorted((mins,rep,j) for mins,rep,j in rows if mins>=60)
        assert len(rows)==(37 if name=="Treg" else 38)
        st=[j for mins,rep,j in late]
        def values(name):
            p=max((p for p in probes[name] if p in X),key=lambda p:float(X[p].mean()))
            return np.log2(1+X[p][st])
        found_psm=[g for g in psm if any(p in X for p in probes[g])]
        avg=np.mean([values(g) for g in found_psm],axis=0)
        corr=lambda a,b:round(float(np.corrcoef(a,b)[0,1]),6)
        def design(kind):
            if kind=="batch_and_linear_time":
                minutes=np.array([m for m,_,_ in late])/360
                repeated=np.array([r for _,r,_ in late],dtype=float)
                return np.column_stack([np.ones(len(late)),minutes,repeated])
            if kind=="same_time_within_pair":
                # Compare experiment-series differences at matching existing times only.
                pos={m:{b:i for i,(m0,b,_) in enumerate(late) if m0==m} for m,_,_ in late}
                return [(row[False],row[True]) for row in pos.values() if len(row)==2]
        z=design("batch_and_linear_time")
        res=lambda a:a-z@np.linalg.lstsq(z,a,rcond=None)[0]
        pair=design("same_time_within_pair")
        diff=lambda a:np.array([a[j]-a[i] for i,j in pair])
        out[name]={"observed_experiment_time_arrays":len(rows),"early_0_to_40":sum(m<=40 for m,_,_ in rows),
           "late_60_to_360":len(late),"per_series_array_counts":[sum(r==t for _,r,_ in rows) for t in (False,True)],
           "missing_prespecified_minutes_each_series":[sorted(set(range(0,361,20))-{m for m,r,_ in rows if r==t})
                                                       for t in (False,True)],
           "PSM_features_used":len(found_psm),"same_time_matched_pairs_late":len(pair),
           "aggregate_probe_controls":{g:{"r_log_on_late":corr(values(g),avg),
                 "r_after_linear_time_and_replicate_indicators":corr(res(values(g)),res(avg)),
                 "r_between_experiment_differences_at_same_time":corr(diff(values(g)),diff(avg))} for g in GENES}}
    d=ET.fromstring(blobs["GEO-upstream.xml"])
    paras=[txt(p) for p in d.findall(".//body//p")]
    assert any("time point 120" in p and "interpolat" in p for p in paras)
    gp=ET.fromstring(blobs["PMC6818181.1.xml"])
    rr=gp.findall(".//ref")[39]
    assert "Cyclic AMP production and insulin releasing activity" in txt(rr)
    return {"underlying_GEO_total_arrays":81,"non_timeseries_ThGFP_and_ThGARP_total":6,
            "counts_and_aggregate_expression":out,
            "GPB_reference40_DOI":"10.1023/a:1022073819618",
            "GPB_reference40_pubmed":"https://pubmed.ncbi.nlm.nih.gov/12635849/",
            "PRKAA1_RefSeq_gene":"https://www.ncbi.nlm.nih.gov/gene/5562"}

def main():
    p=argparse.ArgumentParser();p.add_argument("--source-dir",type=Path);a=p.parse_args()
    with ThreadPoolExecutor(max_workers=6) as ex:
        b=dict(zip(REG,ex.map(lambda k:read(k,a.source_dir,REG),REG)))
    print(json.dumps({"sources":{k:{"url":u,"sha256":h} for k,(u,h) in REG.items()},
                      **tabular(b["mmc10.xlsx"]),**aggregate(b)},sort_keys=True,
                     indent=2,ensure_ascii=False,allow_nan=False))
if __name__=="__main__":main()
