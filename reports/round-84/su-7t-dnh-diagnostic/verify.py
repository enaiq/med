#!/usr/bin/env python3
"""Published Su et al. aggregate cohort and ROC checks, no person-level data."""
import argparse, concurrent.futures, hashlib, io, json, math, re, urllib.request, zipfile
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from pathlib import Path
from xml.etree import ElementTree as ET

import fitz

W="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
GROUPS=("PD","Early-stage PD","Advanced PD","iRBD","MSA-P","MSA-C","PSP","HC")
DEV=dict(zip(GROUPS[1:],(62,54,31,53,52,34,60)))
POOL=dict(zip(GROUPS,(162,108,54,31,87,88,34,100)))
VAL={"Early-stage PD":46,"MSA-P":34,"MSA-C":36,"HC":40}
AGE={"Advanced PD":37,"MSA-P":40,"MSA-C":33,"PSP":28,"HC":45}
DEN={7:DEV,8:POOL,9:VAL,10:AGE}
CT=re.compile(r"^\s*(\d+)\s*\((\d+(?:\.\d+)?)\)")
NUM=re.compile(r"^\d+(?:\.\d+)?$")

def get_source(r, root):
    if root:raw=(root/r["name"]).read_bytes()
    else:
        req=urllib.request.Request(r["url"],headers={"User-Agent":"Mozilla/5.0"})
        with urllib.request.urlopen(req,timeout=50) as z:raw=z.read()
    h=hashlib.sha256(raw).hexdigest()
    assert h==r["sha256"] and len(raw)==r["bytes"],(r["id"],h,len(raw))
    return r["id"],raw

def tables(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        root=ET.fromstring(z.read("word/document.xml"))
    body=next(root.iter(W+"body"))
    def txt(t):
        return " ".join("".join(v.text or "" for v in q.iter(W+"t")) for q in t.iter(W+"p")).strip()
    d={}
    part=None; prose=[]
    for e in body:
        if e.tag==W+"p":
            z=txt(e)
            m=re.search(r"\bTable S(\d+)",z)
            if m and z.startswith("Table S"):part=int(m.group(1))
            prose.append(z)
        elif e.tag==W+"tbl":
            n=len(d)+1
            if n<=10: assert part==n,(part,n)
            d[n]=[[txt(c) for c in r.findall(W+"tc")] for r in e.findall(W+"tr")]
    assert list(d)==list(range(1,12))
    return d,prose

def printed_match(x,z):
    p=Fraction(z);eps=Fraction(1,2*10**len(z.partition(".")[2]))
    return abs(x-p)<=eps

def exact_hits(n,z):
    return [k for k in range(n+1) if printed_match(Fraction(100*k,n),z)]

def find_n(xml):
    j=ET.fromstring(xml)
    for t in j.iter("table-wrap"):
        title=t.findtext("label") or ""
        if title.strip()=="Table 2":
            rows=[[" ".join("".join(c.itertext()).split()) for c in r] for r in t.iter("tr")]
            return rows
    raise ValueError("Table 2 absent")

def table2(r):
    g=[*DEV,*VAL]
    n=[*DEV.values(),*VAL.values()]
    assert [int(re.search(r"\d+",q).group(0)) for q in r[2]]==n,r[2]
    assert r[1]==g,r[1]
    anomal=[]
    nums={}
    ctl=0
    for line in r[3:7]:
        k=line[0]
        nums[k]=[]
        for idx,v in enumerate(line[1:]):
            m=CT.match(v)
            assert m,(k,v)
            j,p=m.groups();j=int(j);h=Fraction(100*j,n[idx]);nums[k].append(j)
            if not printed_match(h,p):
                anomal.append({"column":g[idx],"split":"development" if idx<7 else "validation",
                     "n":n[idx],"method":k,"printed_count_percent":[j,p],"percent_at_printed_count":float(h),
                     "counts_consistent_with_printed_percent":exact_hits(n[idx],p)})
            else:ctl+=1
    return nums,anomal,ctl

def echo_counts(t,j):
    g=GROUPS[1:] if j==3 else GROUPS
    key=None;counts={};errors=[]; nc=DEV if j==3 else POOL
    for line in t:
        if not line[0].startswith("Echo "):
            key=line[0]
            continue
        if key not in ("Bilaterally detected, n (%)","Unilaterally detected, n (%)",
                       "Bilaterally normal, n (%)","Unilaterally normal, n (%)"):continue
        out={}
        for name,v in zip(g,line[1:]):
            m=CT.match(v)
            assert m,(key,line[0],v)
            x,p=m.groups();x=int(x)
            out[name]=x
            f=Fraction(100*x,nc[name])
            if not printed_match(f,p):errors.append((line[0],key,name,x,nc[name],p))
        counts.setdefault(line[0],{})[key]=out
    return counts,errors

def laterality(ts,po,sup_text):
    needle=[q for q in sup_text if q.startswith("A total of 71 patients")][0]
    assert "unilateral detectable DNH" in needle and "(21/25)" in needle
    gd=("PD","MSA-P","MSA-C","PSP")
    raw={k:int(re.search(r"\d+",x).group()) for k,x in zip(gd,ts[1][1:5])}
    allies={}
    for e,d in po.items():
        one=d["Unilaterally detected, n (%)"]; two=d["Bilaterally detected, n (%)"]
        allies[e]={k:{"at_least_one":one[k],"both":two[k],"exactly_one":one[k]-two[k]} for k in gd}
    return {"table_s6_group_counts":raw, "reference_echo_counts":allies,
            "max_exactly_one_per_group_over_single_echoes":{k:max(i[k]["exactly_one"] for i in allies.values()) for k in gd},
            "table_s6_echo2_unmatched_if_exclusive_count":{
                  k:raw[k]-allies["Echo 2"][k]["exactly_one"] for k in gd},
            "S6_reported_cross_side_PD_count":[21,25],"S6_reported_cross_side_total_count":[37,44]}

def metrics(tp,tn,n,m):
    a,b=Fraction(tp,n),Fraction(tn,m)
    return {"Sensitivity":100*a,"Specificity":100*b,
            "LR+":None if b==1 else a/(1-b), "LR-":None if b==0 else (1-a)/b,
            "PPV":None if tp+m-tn==0 else Fraction(100*tp,tp+m-tn),
            "NPV":None if tn+n-tp==0 else Fraction(100*tn,tn+n-tp),
            "Accuracy":Fraction(100*(tp+tn),n+m)}

def audit(t,j):
    gp=None;n_table=DEN[j]
    matches=0; problems=[]; selected={}; all_cumulative=[]
    for i,line in enumerate(t[1:],start=2):
        if line[0]:gp=line[0]
        if not (line[3] and NUM.match(line[3])):continue
        a,b=gp.split(" vs. ");n,m=n_table[a],n_table[b]
        z=["Sensitivity","Specificity","LR+","LR-","PPV","NPV","Accuracy"]
        if j==9:z=["Sensitivity","Specificity","PPV","NPV","Accuracy"]
        pv=dict(zip(z,line[3:3+len(z)]))
        tp=round(n*Fraction(pv["Sensitivity"])/100)
        tn=round(m*Fraction(pv["Specificity"])/100)
        val=metrics(tp,tn,n,m)
        bad=[]
        for k,label in pv.items():
            if label.startswith(">"):
                if val[k] is not None and val[k]<=Fraction(label[1:]):bad.append(k)
            elif NUM.match(label) and (val[k] is None or not printed_match(val[k],label)):
                bad.append(k)
        name=line[1].replace("\u00a0"," ")
        if any(name.startswith(m) for m in ("6-point","2-point")):
            kind="6" if name.startswith("6-point") else ("2area" if "area of hyperintensity" in name else "swallow")
            c=int(line[2])
            all_cumulative+= [(kind,a,c,tp),(kind,b,c,m-tn)]
        rec={"table":j,"row_one_based_with_header":i,"group":gp,"rule":name,"sample_n_positive_negative":[n,m],
             "integer_TP_TN": [tp,tn], "printed":pv,
             "recalculated":{k:None if p is None else float(p) for k,p in val.items()},"not_matching":bad}
        if bad:problems.append(rec)
        else:matches+=1
        if j==9 or (j in (7,8) and gp=="Early-stage PD vs. MSA-C" and name.startswith("6-point")):
            selected[(gp,name)]=rec
    return {"matching":matches,"all_rows_checked":matches+len(problems),"differences":problems,
            "selected":list(selected.values())},all_cumulative

def compatibility(all_cumulative):
    acc={}; conf=[]
    for j,L in all_cumulative.items():
        acc[j]={}
        for m,g,k,c in L:
            d=acc[j].setdefault((m,g),{})
            if k in d and d[k]!=c:conf.append([j,m,g,k,d[k],c])
            d[k]=c
    for j in acc:
        for (m,g),d in acc[j].items():
            l=sorted(d.items())
            for u,v in zip(l,l[1:]):
                if u[1]>v[1]:conf.append([j,m,g,u,v])
    pooled=[]
    for g in acc[9].keys()&acc[8].keys()&acc[7].keys():
        for k in acc[9][g].keys()&acc[8][g].keys()&acc[7][g].keys():
            a,b,p=(acc[i][g][k] for i in (7,9,8))
            pooled.append({"method_group_cutoff":[*g,k],"dev_holdout_pool":[a,b,p],
                           "matches": a+b==p})
    def cnt(x,g,k):return acc[x][("2area",g)][k]
    # Example of AUC displayed as 1.000 even when ties are present.
    tied=[]
    for j,g,np0,nn0 in [(7,"Early-stage PD",62,60),(8,"Early-stage PD",108,100)]:
        a=cnt(j,g,1)-cnt(j,g,0);b=cnt(j,"HC",1)-cnt(j,"HC",0)
        assert cnt(j,g,1)==np0 and cnt(j,"HC",0)==0
        auc=1-Fraction(a*b,2*np0*nn0)
        tied.append({"cohort_id":j,"patients_with_area_score_1":a,"controls_with_area_score_1":b,"auc":float(auc)})
    return {"same_score_counts_nonmonotone_or_conflicting":conf,
            "additive_at_same_cutoffs_where_reported":sorted(pooled,key=lambda z:str(z["method_group_cutoff"])),
            "area_rank_AUC_rounding_positive_control":tied}

def main():
    p=argparse.ArgumentParser();p.add_argument("--source-dir",type=Path);args=p.parse_args()
    refs=json.loads(Path(__file__).with_name("sources.json").read_text(encoding="utf8"))
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as exc:
        raw=dict(exc.map(lambda d:get_source(d,args.source_dir),refs["files"]))
    tbl,txt=tables(raw["sup"])
    with fitz.open(stream=raw["pdf"],filetype="pdf") as d:
        s=" ".join(" ".join(page.get_text().split()) for page in d)
        assert "21/25" in s and "502 participants" in s
    main2,main_errors,mc=table2(find_n(raw["xml"]))
    ec3,ec3e=echo_counts(tbl[3],3);ec4,ec4e=echo_counts(tbl[4],4)
    k="Unilaterally normal, n (%)"
    x,y=(e[k]["MSA-C"] for e in (ec3["Echo 2"],ec4["Echo 2"]))
    check={}
    c=[]
    for j in (7,8,9,10):
        check[str(j)],c0=audit(tbl[j],j);c.append((j,c0))
    out={"official_table2_count_checks":{"matched":mc,"mismatches":main_errors,
              "MSA_C_unilaterally_normal_echo2":{"dev_S3":x,"pooled_S4":y,"implied_validation_from_pool":y-x,
              "main_printed_validation_count":main2[k][9]}},
         "supplement_count_percent_checks":{"S3_mismatches":ec3e,"S4_mismatches":ec4e},
         "laterality":laterality(tbl[6],ec4,txt),"binary_metric_checks":check,"fixed_cutoff_controls":compatibility(dict(c)),
         "advanced_PD_98_2_double_rounding_control":str((Decimal(5300)/Decimal(54)).quantize(Decimal(".01"),rounding=ROUND_HALF_UP).quantize(Decimal(".1"),rounding=ROUND_HALF_UP))}
    print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))

if __name__=="__main__":main()
