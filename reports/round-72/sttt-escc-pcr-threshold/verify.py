#!/usr/bin/env python3
"""Audit public classification figures, cohort totals and the GSE45670 discovery."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from decimal import Decimal, ROUND_HALF_UP
import gzip
import hashlib
import io
import itertools
import json
from pathlib import Path
import re
import time
import urllib.request
import urllib.error
import xml.etree.ElementTree as ET
import zipfile
import numpy as np
import pandas as pd
from PIL import Image
from scipy import optimize, special, stats

B="https://pmc-oa-opendata.s3.amazonaws.com/"
P=B+"PMC7471268.1/"
N=B+"PMC7448795.1/"
F1="41392_2020_221_Fig1_HTML.jpg"
F2="41392_2020_221_Fig2_HTML.jpg"
F4="41392_2020_221_Fig4_HTML.jpg"
SP="41392_2020_221_MOESM1_ESM.docx"
M="GSE45670_series_matrix.txt.gz"
G="GPL570.annot.gz"
S={
 "PMC7471268.1.xml":(P+"PMC7471268.1.xml","68f87ff4407205c46e3c14e9c58d069ad753c9c34b13fe7025abac44a0215b3d"),
 "PMC7448795.1.xml":(N+"PMC7448795.1.xml","9c3ccf67561adf7022f107e941142aeca5299fc736d9b2ed0bd35669a4453984"),
 F1:(P+F1,"db5da1ecb9af9387a8748b7270b24dd00e729a6caa93af922720f9f717836503"),
 F2:(P+F2,"a15fffcde676b44313e87ac977407f8bc51346339b5aa069833fa4b593c60f0a"),
 F4:(P+F4,"610b74311f3e277f937fa273050214f86782074aeda4028ba34681eac51de089"),
 SP:(P+SP,"95aa1ae655a315f469579f8bdac61984737232e60c014fb25fa65107cd3ab4d2"),
 M:("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE45nnn/GSE45670/matrix/"+M,"2c18d12865956901ec52aa77adcd4efe456b8df0798db2ba3df37cc723acbbab"),
 G:("https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/"+G,"d7cd44352127b1e34f3a720ebea86093ef255a38f1612a85a2962b71bde8f394")
}

def get(k,folder):
    u,h=S[k]
    if folder is None:
        for i in range(3):
            try:
                req=urllib.request.Request(u,headers={"User-Agent":"Public academic audit of PMC7471268 and GSE45670"})
                with urllib.request.urlopen(req,timeout=55) as f: v=f.read()
                break
            except (urllib.error.URLError,TimeoutError):
                if i==2: raise
                time.sleep(i+1)
    else:
        v=(folder/k).read_bytes()
    w=hashlib.sha256(v).hexdigest()
    if w!=h: raise ValueError(f"{k}: {w} expected {h}")
    return v

def xt(q): return " ".join("".join(q.itertext()).split())
def rdig(x,n=10): return float(f"{x:.{n}g}")
def rounded(x,d): return Decimal(str(x)).quantize(Decimal(10)**-d,rounding=ROUND_HALF_UP)
def rates(tp,p,tn,n):return {"TP":tp,"P":p,"TN":tn,"N":n,"sensitivity":rdig(tp/p),"specificity":rdig(tn/n),"accuracy":rdig((tp+tn)/(p+n))}

def table(r,id):
    return [[xt(k) for k in a] for a in r.findall(f".//table-wrap[@id='{id}']//tr")]

def clinical(immune,lnc):
    a=table(immune,"Tab1");b=table(lnc,"ctm2156-tbl-0001")
    assert [r[0] for r in a if r[0] in ["pCR","<pCR"]]==["pCR","<pCR"]
    cur=next(k for k in a if k[0]=="pCR")
    other=next(k for k in a if k[0]=="<pCR")
    assert list(map(int,cur[1:]))==[11,11,23,24,17] and list(map(int,other[1:]))==[17,19,48,47,35]
    body=xt(immune.find(".//body"))
    assert "which contained 47 pCRs and 24 <pCRs" in body
    assert "Beijing validation cohort with 24 pCRs and 47 <pCRs" in body
    assert "we evaluated the performance of quadratic discriminant" in body
    assert "cut value of 0.694" in body
    lncbody=xt(lnc.find(".//body"))
    aa=[r for r in a[3:] if len(r)==6];bb=[r for r in b[3:] if len(r)==6]
    def norm(s):
        s=s.lower().replace("gender","sex").replace(" ","")
        return s
    assert [norm(v[0]) for v in aa]==[norm(v[0]) for v in bb]
    validations={}
    for k,idx in [("Guangzhou discovery",1),("Beijing discovery",2),("Zhengzhou_Anyang_external",5)]:
        validations[k]={"matches":sum(x[idx]==y[idx] for x,y in zip(aa,bb)),"number_of_compared_marginal_cells":len(aa)}
    p1,p2=table(immune,"Tab2"),table(lnc,"ctm2156-tbl-0002")
    def ext(t):
        idx=next(j for j,row in enumerate(t) if row[0]=="External validation cohort")
        return list((r[0],float(r[2])) for r in t[idx+1:idx+7])
    z1,z2=ext(p1),ext(p2)
    assert [v for _,v in z1]==[v for _,v in z2]
    x1=next(v for v in a if v[0]=="Well");x2=next(v for v in b if v[0]=="Well")
    bounds={"STTT_total_172_well":sum(map(int,x1[2:5])),"CTM_total_164_well":sum(map(int,x2[2:5]))}
    intervals=["March 2007 to August 2018","January 2008 to June 2017","February 2014 to April 2018"]
    dates={k:(k.lower() in body.lower(),k.lower() in lncbody.lower()) for k in intervals}
    denoms={"train":(23,48),"internal":(24,47),"pooled_beijing":(58,114),"external":(17,35)}
    scores={"train":(0.694,20,45),"internal":(-0.048,20,41),"pooled_beijing":(-2.275,53,78),"external":(-2.709,13,31)}
    return {"published_internal_pCR_nonpCR_in_results_paragraph":[47,24],
            "published_internal_pCR_nonpCR_main_table_methods_Fig4":[24,47],
            "internal_figure_2a_point_text":{"cutoff":-0.048,"specificity":.872,"sensitivity":.883},
            "internal_figure_2a_printed_point_sensitivity_numerators_over_24_matching":[k for k in range(25) if rounded(k/24,3)==Decimal(".883")],
            "thresholds_and_matrices":{k:{"cutoff":scores[k][0],**rates(scores[k][1],v[0],scores[k][2],v[1])} for k,v in denoms.items()},
            "companion_article_DOI":"10.1002/ctm2.156",
            "cross_article_same_reported_intervals":dates,
            "cross_article_baseline_cells_by_cohort":validations,
            "cross_article_external_baseline_P":dict(z1),
            "cross_article_beijing_well_differentiated_counts":bounds}

def figure(data_fig2):
    a=np.asarray(Image.open(io.BytesIO(data_fig2)).convert("RGB"),dtype=np.int16)
    assert a.shape[:2]==(798,778)
    # Upper ROC chart only: turquoise start/end and black cutoff marker.
    cc=(a[:,:,1]-a[:,:,0]>25)&(a[:,:,2]-a[:,:,0]>25)
    assert cc[225,323] and cc[226,324] and cc[29,519] and cc[30,519]
    d=np.argwhere(np.max(a[60:66,345:353],axis=2)<65)+[60,345]
    assert len(d)==3
    yy,xx=d.mean(axis=0)
    x0,x1,y0,y1=323.5,519.5,225.5,29.5
    coords=[rdig((xx-x0)/(x1-x0)),rdig((y0-yy)/(y0-y1))]
    assert abs(coords[0]-6/47)<.005 and abs(coords[1]-20/24)<.005
    # Left lower chart: each bar is ordered by the plotted relative score.
    # G-R chroma separates green pCR from pink non-pCR on the frozen images.
    scan=[]
    geo=[(60.25,274.),(60.7,273.5),(61.,274.),(60.5,274.)]
    for lo,hi in geo:
        mid=np.rint(lo+(np.arange(52)+.5)*(hi-lo)/52).astype(int)
        g=a[552:706,mid,1]-a[552:706,mid,0]
        ng=(g>12).sum(0);npink=(g<-18).sum(0)
        p=np.where(ng+npink==0,-1,(ng>npink).astype(int))
        known=[int((p==k).sum()) for k in [1,0,-1]]
        # Inferred only from the published aggregate number of pCRs.
        assert known[0]==17,(lo,hi,known)
        p[p<0]=0
        wins=int(sum((p[:i]==0).sum() for i in range(52) if p[i]==1))
        top=p[-17:]
        d={"x_axes_jpeg_pixel_candidates":[lo,hi],"visible_green_pink_unclassified":known,
           "ordered_pairs_pCR_higher_rank_than_other":wins,"rank_AUC_if_no_scores_tied":rdig(wins/(17*35)),
           "using_published_external_17_predicted_positive":{"true_positive":int(top.sum()),"false_positive":int(len(top)-top.sum())}}
        levels={}
        for row in range(584,590):
            hue=a[row,mid,1]-a[row,mid,0]
            levels[row]=[int((hue>=12).sum()),int((hue<=-18).sum())]
        assert set(map(tuple,levels.values()))=={(5,1)}
        d["fixed_training_score_threshold_pixel_rows_and_counts_TP_FP"]=levels
        scan.append(d)
    return {"internal_cut_point_ROC_false_positive_true_positive_visual":coords,
            "internal_cut_point_color_pixels_mean_x_y":[rdig(xx),rdig(yy)],
            "external_fixed_threshold_assuming_same_score_scale":{"training":.694,"external":-2.709,
                      "relative_to_external_cut":3.403,"relative_plot_zero_and_five_pixels":[622,571],
                      "fixed_cut_y_pixel_value":rdig(622-3.403*(622-571)/5),
                      "fixed_metrics":rates(5,17,34,35)},
            "external_rank_color_and_cut_checks":scan}

def sup_tables(blob):
    z=zipfile.ZipFile(io.BytesIO(blob))
    w="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    r=ET.fromstring(z.read("word/document.xml"))
    i=[]; out={}; blocks=0
    for t in r.findall(".//"+w+"tbl"):
        a=[["".join(k.text or "" for k in c.iter(w+"t")).strip() for c in row.findall(w+"tc")] for row in t.findall(w+"tr")]
        if "Official Symbol" in a[0]:
            out={x[0]:[float(v) for v in x[2:]] for x in a[1:]}
        if "Gene symbol" in a[0]:
            blocks+=1
            for row in a[1:]:
                for x,y in zip(row[0::2],row[1::2]):
                    if x.isdecimal(): i.append((int(x),y))
    assert len(out)==14
    nums=set(i for i,k in i); sym=set(k for i,k in i)
    l=sorted(set(range(1,max(nums)+1))-nums)
    assert l==list(range(2441,2461)) and len(nums)==len(sym)==len(i)==2675
    return i,out,{"number_of_tables":blocks,"numbered_gene_cells":len(i),"unique_names":len(sym),
        "unique_serial_numbers":len(nums),"first_last_serial":[min(nums),max(nums)],"missing_numbered_entries":l}

def read_matrix(blob):
    m=io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(blob)),encoding="utf8")
    fields={}
    for s in m:
        if s.startswith("!series_matrix_table_begin"): break
        if not s.startswith("!Sample_characteristics_ch1"):continue
        v=next(csv.reader([s],delimiter="\t"))[1:]
        h=v[0].split(": ",1)[0]
        fields[h]=np.array([x.split(": ",1)[1] for x in v])
    x=pd.read_csv(m,sep="\t",index_col=0,comment="!")
    assert x.shape==(54675,38)
    tumor=fields["pathological response to crp"]!="NA"
    y=fields["pathological response to crp"][tumor]=="pathological complete response"
    catalog={"all_samples":len(tumor),"tumor_count":int(tumor.sum()),"excluded_normals":int((~tumor).sum()),
        "pCR_and_nonpCR":[int(y.sum()),int((~y).sum())],
        "tumor_age_60_or_above":int((fields["age"][tumor].astype(int)>=60).sum()),
        "tumor_sex":dict(Counter(fields["gender"][tumor].tolist())),
        "tumor_TNM":dict(Counter(fields["tumor stage"][tumor].tolist()))}
    assert list(catalog["pCR_and_nonpCR"])==[11,17] and catalog["tumor_age_60_or_above"]==8
    assert catalog["tumor_sex"]=={"male":25,"female":3} and catalog["tumor_TNM"]=={"T2N1M0":8,"T3N1M0":20}
    return x,tumor,y,catalog

def qnorm(x):
    ix=np.argsort(x,axis=0,kind="stable"); s=np.take_along_axis(x,ix,axis=0)
    dist=s.mean(1); out=np.empty_like(x)
    for j in range(x.shape[1]):
        k=np.flatnonzero(np.r_[True,np.diff(s[:,j])!=0,True]); v=np.repeat(np.add.reduceat(dist,k[:-1])/np.diff(k),np.diff(k))
        out[ix[:,j],j]=v
    return out

def moderated(g,y):
    df=len(y)-2; p,q=g[:,y],g[:,~y]; eff=p.mean(1)-q.mean(1)
    var=((p-p.mean(1,keepdims=True))**2).sum(1)+((q-q.mean(1,keepdims=True))**2).sum(1)
    var/=df
    z=np.log(np.maximum(var,1e-5*np.median(var[var>0])))-special.digamma(df/2)+np.log(df/2)
    dz=z.var(ddof=1)-special.polygamma(1,df/2)
    if dz>0:
        df0=2*optimize.brentq(lambda u:special.polygamma(1,u)-dz,1e-10,1e6)
        s0=np.exp(z.mean()+special.digamma(df0/2)-np.log(df0/2))
        post=(df*var+df0*s0)/(df+df0)
    else:
        df0=np.inf; post=np.repeat(var.mean(),len(g))
    std=np.sqrt(post*(1/y.sum()+1/(~y).sum()))
    pv=2*stats.t.sf(abs(eff/std),min(df+df0,df*len(g)))
    return eff,pv,df0

def expression(matrix,tm,y,plat,list_symbols,record):
    f=io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(plat)),encoding="utf8",errors="replace")
    for x in f:
        if x.startswith("!platform_table_begin"):break
    g=pd.read_csv(f,sep="\t",usecols=["ID","Gene symbol"],index_col=0,dtype=str,keep_default_na=False)
    probes={p:i for i,p in enumerate(matrix.index)}
    intended={k for _,k in list_symbols}; M={}
    for p,s in g["Gene symbol"].items():
        if p in probes:
            for k in set(s.split("///")):
                k=k.strip()
                if k in intended:M.setdefault(k,[]).append(probes[p])
    names=sorted(M)
    xx=np.log2(matrix.to_numpy(dtype=float))
    out={}
    for name,t in [("quantile_with_28_tumor_only",qnorm(xx[:,tm])),("quantile_with_normals_in_normalization",qnorm(xx)[:,tm]),
                   ("log2_only_control",xx[:,tm])]:
        v=np.stack([t[M[k]].mean(0) for k in names])
        means=v.mean(1)
        branches={}
        for crit,cut in [("published_numeric_mean_8.473",8.473),("recomputed_symbol_mean",float(means.mean()))]:
            sel=means>=cut; u,p,df0=moderated(v[sel],y)
            nn=np.asarray(names)[sel]
            val={k:(float(u[j]),float(p[j])) for j,k in enumerate(nn)}
            hits={k for k,(u,p) in val.items() if abs(u)>1 and p<.05}
            branches[crit]={"cut":rdig(cut),"retained":int(sel.sum()),"passing_both_tests":len(hits),
               "also_in_table_S4":sorted(hits&record.keys()),"S4_items_not_recovered":sorted(record.keys()-hits),
               "only_in_current_replication":sorted(hits-record.keys()),"variance_prior_df":rdig(df0),
               "published_vs_recomputed_log2FC_and_P":{k:{"publication":[*z],"recomputed":[rdig(x) for x in val[k]] if k in val else None,
                    "current_mean_log2_expression":rdig(means[names.index(k)]) if k in M else None} for k,z in record.items()}}
        out[name]={"mapped_legacy_symbols":len(M),"branch_results":branches}
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--source-dir",type=Path);a=p.parse_args()
    with ThreadPoolExecutor(3) as pool:
        d=dict(zip(S,pool.map(lambda k:get(k,a.source_dir),S)))
    r=ET.fromstring(d["PMC7471268.1.xml"]); l=ET.fromstring(d["PMC7448795.1.xml"])
    xl="{http://www.w3.org/1999/xlink}href"
    for n,k in [(1,F1),(2,F2),(4,F4)]:
        assert r.find(f".//fig[@id='Fig{n}']/graphic").get(xl)==k
        Image.open(io.BytesIO(d[k])).verify()
    ids,lit,cs=sup_tables(d[SP]);x,m,y,w=read_matrix(d[M])
    out={"DOI":"10.1038/s41392-020-00221-8","sources_sha256":{k:h for k,(u,h) in S.items()},
         "clinical":clinical(r,l),"publication_raster":figure(d[F2]),"supplement_S3":cs,
         "GSE45670_aggregate_labels":w,"conditional_discovery_replication":expression(x,m,y,d[G],ids,lit)}
    print(json.dumps(out,ensure_ascii=False,indent=2))
if __name__=="__main__":main()
