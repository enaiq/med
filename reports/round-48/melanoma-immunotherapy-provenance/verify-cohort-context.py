#!/usr/bin/env python3
"""Audit the original published meta-analysis rows and linked cohort data in aggregate."""
import argparse,collections,csv,gzip,hashlib,io,json,math,re,zipfile
from pathlib import Path
import numpy as np
import openpyxl
from scipy.optimize import minimize_scalar
from scipy.stats import chi2,rankdata

pa=argparse.ArgumentParser()
pa.add_argument("input")
pa.add_argument("figrows")
a=pa.parse_args()
d=Path(a.input)

def hs(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def hash_bytes(b):return hashlib.sha256(b).hexdigest()
def geocol(n):
    with gzip.open(d/(n+".matrix.gz"),"rt",encoding="utf-8-sig") as f:
        out={}
        for l in f:
            if l.startswith("!series_matrix_table_begin"):break
            if l.startswith(("!Sample_","!Series_")):
                v=next(csv.reader([l],delimiter="\t"));out.setdefault(v[0],[]).append(v[1:])
    return out
def submatrix(n):
    cols=geocol(n)
    arr={}
    for i,g in enumerate(cols["!Sample_geo_accession"][0]):
        r={}
        for label in ("!Sample_title","!Sample_source_name_ch1"):
            if label in cols:r[label]=cols[label][0][i]
        for row in cols.get("!Sample_characteristics_ch1",[]):
            x=row[i]
            if ": " in x:
                k,v=x.split(": ",1);r[k.lower()]=v
        arr[g]=r
    return arr
def mghsoft(n):
    d1={}
    with gzip.open(d/(n+".soft.gz"),"rt",encoding="utf-8-sig") as f:
        for l in f:
            k,sep,v=l.strip().partition(" = ")
            if k=="^SAMPLE":p={};d1[v]=p
            if k=="!Sample_characteristics_ch1" and ": " in v:
                x,y=v.split(": ",1);p[x.casefold()]=y
    return d1
Z=1.959963984540054
def fixed(y,v,t=0):
    w=1/(v+t)
    b=float(np.dot(w,y)/sum(w))
    se=1/math.sqrt(sum(w))
    q=float(np.dot(w,(y-b)**2))
    return dict(hr=round(math.exp(b),10),ci=[round(math.exp(b-Z*se),10),round(math.exp(b+Z*se),10)],
         Q=round(q,10),weights=[round(float(x/sum(w)),10) for x in w],q_pvalue=round(float(chi2.sf(q,len(y)-1)),10))
def meta(rows):
    h=np.log([float(r["hr"]) for r in rows])
    v=(np.log([float(r["hi"]) for r in rows])-np.log([float(r["lo"]) for r in rows]))**2/(2*Z)**2
    def obj(t):
        w=1/(v+t)
        b=np.dot(w,h)/sum(w)
        return float(np.sum(np.log(v+t))+np.log(sum(w))+np.dot(w,(h-b)**2))
    cand=minimize_scalar(obj,bounds=(0,1),method="bounded",options={"xatol":1e-12})
    t=max(0,float(cand.x)) if obj(cand.x)<obj(0)-1e-13 else 0.0
    return {"fixed":fixed(h,v),"REML_tau2":round(t,9),"REML":fixed(h,v,t),
            "n_graph_rows":len(rows),"graph_n_sum":sum(int(r["unit_n"]) for r in rows)}
with open(a.figrows,newline="") as f:wrows=list(csv.DictReader(f))
with zipfile.ZipFile(d/"w-supp.docx") as f:
    s6=f.read("word/media/image6.tiff")
    doc=f.read("word/document.xml")
    rel=f.read("word/_rels/document.xml.rels")
    assert b'Figure S6' in doc and b'media/image6.tiff' in rel
pr=submatrix("GSE93157")
source_classes=collections.Counter(x["!Sample_source_name_ch1"] for x in pr.values())
prat={"tumor_label_counts":dict(source_classes),"n":len(pr),
    "count_pfs_metadata":sum("pfs" in x for x in pr.values()),
    "count_os_metadata":sum(any(k.startswith(("overall survival","os")) for k in x) for x in pr.values()),
    "maximum_wholly_nsclc_count":sum(v for k,v in source_classes.items() if "LUNG" in k),
    "published_prat_forest_n":37,"published_current_forest_is_final_pooled":int(wrows[-1]["unit_n"])==sum(int(r["unit_n"]) for r in wrows[:-1])}
wb=openpyxl.load_workbook(d/"nie-aux.xlsx",read_only=True,data_only=True)
sheet=wb["clinicopathological feature"].values
next(sheet);h=next(sheet);data=[dict(zip(h,x)) for x in sheet if x[0]]
aobj={k:submatrix(k) for k in ("GSE91061","GSE78220","GSE123728","GSE93157")}
aobj["GSE115821"]=mghsoft("GSE115821")
def person(r):
    n=r["series"];g=r["sampleID"]
    if n=="TCGA":return n,str(g)[:12]
    z=aobj[n][g]
    if n=="GSE91061":p=z["!Sample_title"].split("_",1)[0]
    elif n=="GSE78220":p=re.sub(r"^(Pt\d+)[AB]$",r"\1",z["patient id"])
    elif n=="GSE93157":p=z["!Sample_title"]
    else:p=z["patient id"]
    return n,p
def options(rows):
    y=np.array([v["response"]=="R" for v in rows],dtype=bool)
    s=np.asarray([float(v["immune_score"]) for v in rows])
    n1=int(y.sum());n0=len(y)-n1
    rx=rankdata(s)
    def c(v):return float(v)
    conf={k:[sum(v["response"]=="R" for v in rows if v["group"]==k),
        sum(v["group"]==k for v in rows)] for k in ("high","low")}
    return {"rows":len(rows),"patients_in_own_archive_namespaces":len({person(r) for r in rows}),
        "positive":n1,"negative":n0,"auc":round(c((sum(rx[y])-n1*(n1+1)/2)/(n1*n0)),12) if n1*n0 else None,
        "orr_numerator_and_denominator_by_author_threshold_group":conf}
split={}
for n in aobj:
    src=[r for r in data if r["series"]==n]
    keys=[person(r) for r in src]
    split[n]={"rows":len(src),"distinct_cases_within_dataset_keying":len(set(keys)),"matched_GEO_metadata":len(keys)}
valid=[r for r in data if r["pd1"]==1 and r["response"] in ("R","NR")]
pre0=[r for r in valid if r["biopoint"]=="Pre"]
on0=[r for r in valid if r["biopoint"]=="On"]
prekeys={person(r) for r in pre0}
onkeys={person(r) for r in on0}
new_on=[r for r in on0 if person(r) not in prekeys]
both_on=[r for r in on0 if person(r) in prekeys]
onlymonoctla=[r for r in valid if r["series"]=="GSE115821" and
              aobj["GSE115821"][r["sampleID"]]["antibody"]=="anti-CTLA-4"]
hugo_phase_mismatch=[r for r in valid if r["series"]=="GSE78220" and
              aobj["GSE78220"][r["sampleID"]]["biopsy time"]=="on-treatment" and r["biopoint"]=="Pre"]
nie={"source_hierarchy":split,"all_691_author_rows":len(data),"all_PD1_labeled_author_rows":sum(r["pd1"]==1 for r in data),
     "pre_pool":options(pre0),"on_pool":options(on0),"on_excluding_whole_pre_pool":options(new_on),
     "on_overlapping_whole_pre_pool":options(both_on),"shared_pre_on_cases":len(prekeys&onkeys),
     "source_anti_CTLA4_only_coded_PD1_yes":len(onlymonoctla),
     "source_Hugo_on_coded_pre":len(hugo_phase_mismatch)}
g={
"source_hashes": {n:hs(d/n) for n in ["w-supp.docx","w-fig6-final.jpg","nie-aux.xlsx","GSE91061.matrix.gz",
             "GSE78220.matrix.gz","GSE123728.matrix.gz","GSE115821.soft.gz","GSE93157.matrix.gz"]},
"wang_original_S6_embedded_image_sha256":hash_bytes(s6),
"wang_6_rows_including_already_pooled":meta(wrows),
"wang_5_single_cohort_rows_only":meta(wrows[:-1]),
"wang_4_single_cohorts_excluding_prat_endpoint_sensitivity":meta(wrows[:-2]),
"wang_prat_public_endpoint":prat,
"nie_original_workbook":nie}
print(json.dumps(g,indent=2,sort_keys=True,allow_nan=False))
