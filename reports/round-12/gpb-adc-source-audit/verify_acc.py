#!/usr/bin/env python3
"""Check the Aichi ADC signature on its actual GEO log-ratio data scale."""
import argparse, collections, csv, gzip, hashlib, io, json, math, re
from pathlib import Path
from urllib.request import urlopen,Request
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import numpy as np
from scipy.stats import ttest_ind
from scipy.optimize import brentq

BASE="https://pmc-oa-opendata.s3.amazonaws.com/PMC8242334.1/"
PL="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL{}&targ=self&form=text&view=full"
GE="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{}/GSE{}/matrix/GSE{}_series_matrix.txt.gz"
NS={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
S2="d631b42e3df7eb967ecdff628881f547b9523996a49de3df8e73a5bc31915de5"
INPUTS={11969:(7015,"2dfecb44e1d49b1157d5fd3503dfceb1073511a8e7093668f2bc26c28b1dafce",
                 "572e5c4d252bb94516822a46771c762ed0fdab821148ba02702e5f49c4b0760e"),
        3141:(570,None,None),72094:(15048,None,None)}
def get(url,p,expected=None):
    if p and p.exists():b=p.read_bytes()
    else:
        with urlopen(Request(url,headers={"User-Agent":"Academic reproducibility audit/1.0"}),timeout=80) as r:b=r.read()
    x=hashlib.sha256(b).hexdigest()
    if expected and x!=expected:raise ValueError("Snapshot mismatch "+url)
    return b,x
def weights(s):
    with ZipFile(io.BytesIO(s)) as z:x=ET.fromstring(z.read("word/document.xml"))
    g={}
    for r in x.findall(".//w:tbl/w:tr",NS)[1:]:
        line=["".join(t.text or "" for t in c.findall(".//w:t",NS)) for c in r.findall("w:tc",NS)]
        if len(line)==3:g[line[0]]=int(line[2].replace("–","-"))
    assert len(g)==35 and sorted(g.values()).count(1)==26
    return g
def mapping(plat,ws):
    d={}; start=False
    for rec in io.TextIOWrapper(io.BytesIO(plat),errors="replace"):
        t=rec.rstrip("\r\n").split("\t")
        if start:
            if t[0]=="!platform_table_end":break
            if len(t)<=i:continue
            parts=set(re.split(r'\s+///\s+|[,;/]',t[i].strip()))
            m=set(ws)&parts
            if len(m)==1:d[t[0]]=m.pop()
        elif t[0]=="ID":
            i=next(j for j,v in enumerate(t) if v.upper().replace(" ","")=="GENESYMBOL")
            start=True
    return d
def load(gz,probes):
    cols={}; vals={}; n=None; start=False; desc=""
    with gzip.open(io.BytesIO(gz),"rt",errors="replace") as f:
        for ln in f:
            if start:
                if ln.startswith("!series_matrix_table_end"):break
                k=ln.split("\t",1)[0].strip('"')
                if k not in probes:continue
                xx=ln.rstrip("\r\n").split("\t")[1:]
                vals[k]=np.array([float(z.strip('"')) if z.strip('"').lower() not in ("null","na","nan","") else np.nan for z in xx])
                assert len(vals[k])==n
            elif ln.startswith("!series_matrix_table_begin"):start=True
            elif ln.startswith(("!Sample_data_processing","!Sample_characteristics_ch1","!Sample_geo_accession")):
                rec=next(csv.reader([ln],delimiter="\t"))
                if rec[0]=="!Sample_geo_accession":n=len(rec)-1
                if rec[0]=="!Sample_data_processing":desc=rec[1]
                if rec[0]=="!Sample_characteristics_ch1":
                    q=[x.partition(":") for x in rec[1:]]
                    key=next((v[0].lower().strip() for v in q if v[1]),None)
                    if key in ("histology","status","survival (days)"):cols[key]=[v[2].strip() for v in q]
    return vals,cols,n,desc
def cox(d,x,events):
    d=np.asarray(d)
    x=np.asarray(x)-np.mean(x)
    events=np.asarray(events)==1
    def inspect(beta):
        w=np.exp(x*beta); wx=w*x; wxx=wx*x
        score=0.; info=0.
        for t in np.unique(d[events]):
            e=events&(d==t); r=d>=t
            m=int(e.sum()); frac=np.arange(m)/m
            s0=w[r].sum()-frac*w[e].sum()
            s1=wx[r].sum()-frac*wx[e].sum()
            s2=wxx[r].sum()-frac*wxx[e].sum()
            score += x[e].sum()-(s1/s0).sum()
            info += ((s2/s0)-(s1/s0)**2).sum()
        return score,info
    b=brentq(lambda z:inspect(z)[0],-5,5)
    se=1/math.sqrt(inspect(b)[1])
    return {"n":len(x),"HR":math.exp(b),"CI95":[math.exp(b-1.95996398454*se),math.exp(b+1.95996398454*se)],
            "Wald_P":math.erfc(abs(b/se)/math.sqrt(2))}
def one(gse,ws,cache):
    gpl,pa,pb=INPUTS[gse]
    plat,sha1=get(PL.format(gpl),cache/f"GPL{gpl}.soft" if cache else None,pa)
    k=str(gse); url=GE.format(k[:-3]+"nnn",k,k)
    ge,sha2=get(url,cache/f"GSE{k}-mat.gz" if cache else None,pb)
    pm=mapping(plat,ws)
    matrix,ph,n,desc=load(ge,pm)
    genes=sorted({pm[x] for x in matrix})
    shows={g:[k for k in matrix if pm[k]==g] for g in genes}
    x={g:np.stack([matrix[k] for k in p]) for g,p in shows.items()}
    y={}; mixed=np.zeros(n,dtype=bool); negative=mixed.copy()
    for g,t in x.items():
        if t.shape[0]<2:continue
        ok=np.isfinite(t).all(axis=0)
        sign=ok & (t<0).any(axis=0) & (t>0).any(axis=0)
        neg=ok & (t<0).any(axis=0)
        mixed|=sign; negative|=neg
        d={"probe_rows":shows[g],"all_probe_values_finite_samples":int(ok.sum()),
           "samples_with_negative_probe_input":int(neg.sum()),"samples_with_mixed_signs":int(sign.sum())}
        if gse==11969 and sign.any():
            j=int(np.flatnonzero(sign)[0])
            d["first_mixed_matrix_column_1_based_including_ID_REF"]=j+2
            d["first_mixed_pair_values"]=list(t[:,j])
        y[g]=d
    out={"source_matrix_url":url,"matrix_sha256":sha2,"GPL_url":PL.format(gpl),"GPL_sha256":sha1,
         "matrix_processing_header":desc,"matrix_samples":n,"matched_exact_gene_symbols":len(x),
         "unmatched_exact_gene_symbols":sorted(set(ws)-set(x)),
         "samples_with_any_negative_multiprobe_input":int(negative.sum()),
         "samples_with_any_mixed_sign_multiprobe_input":int(mixed.sum()),"multiprobe_groups":y}
    if gse!=11969:return out
    gc=np.array(ph["histology"])
    out["samples_with_mixed_sign_by_histology"]=dict(collections.Counter(gc[mixed]))
    out["full_GEO_histology_counts"]=dict(collections.Counter(gc))
    inc=np.isin(gc,["AD","SQ","LA","Normal lung tissue"])
    adc=gc=="AD"
    t=np.array([float(z) if z not in ("","NA") else np.nan for z in ph["survival (days)"]])
    e=np.array([1 if z=="Dead" else 0 if z=="Alive" else np.nan for z in ph["status"]])
    outcome=adc&np.isfinite(t)&np.isfinite(e)
    names=["Normal lung tissue","SQ","LA"]
    def tests(a):
        row=np.array([ws[g] for g in genes])
        def scores(index):
            c=a[:,index]
            return row@((a-c.mean(axis=1,keepdims=True))/c.std(axis=1,ddof=1,keepdims=True))
        v=scores(inc)
        r=scores(adc)[outcome]
        return {"diagnostic_standardized_n":int(inc.sum()),
                "Welch_two_sided":[{"group":g,"n":int((gc==g).sum()),"ADC_minus_reference_mean":float(v[adc].mean()-v[gc==g].mean()),
                "p":float(ttest_ind(v[adc],v[gc==g],equal_var=False).pvalue)} for g in names],
                "cox_standardized_only_within_AD":cox(t[outcome],r,e[outcome])}
    log=np.array([x[g].mean(axis=0) for g in genes])
    out["arithmetic_log10_average_equals_log10_of_positive_ratio_geometric_mean"]=tests(log)
    out["sensitivity_geometric_mean_on_positive_ratios_then_z_without_log"]=tests(10**log)
    return out
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache-dir",type=Path)
    p.add_argument("--controls",action="store_true",help="Also validate positive-valued comparator datasets (larger downloads).")
    a=p.parse_args()
    bi,sha=get(BASE+"mmc7.docx",a.cache_dir/"da-s7.docx" if a.cache_dir else None,S2)
    W=weights(bi)
    print(json.dumps({"doi":"10.1016/j.gpb.2019.02.003","Table_S2_sha256":sha,
        "source":{str(k):one(k,W,a.cache_dir) for k in ([11969,3141,72094] if a.controls else [11969])}},indent=2))
if __name__=="__main__":main()
