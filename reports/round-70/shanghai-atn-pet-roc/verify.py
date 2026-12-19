#!/usr/bin/env python3
"""Audit the published aggregate ROC tables and digitize published category bars."""
import argparse
from collections import defaultdict
from decimal import Decimal, ROUND_HALF_UP
import hashlib
import io
import itertools
import json
import math
from pathlib import Path
import re
import time
import urllib.request
import urllib.error
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
from PIL import Image
from scipy.stats import binomtest,t
from scipy.optimize import milp,LinearConstraint,Bounds

BASE="https://pmc-oa-opendata.s3.amazonaws.com/PMC10308642.1/"
NAMES=["PMC10308642.1.xml","40035_2023_365_Fig2_HTML.jpg","40035_2023_365_MOESM1_ESM.docx"]
SHA={
 NAMES[0]:"759c1903171b2ebf0b7799e4bd041c5efbcbd14cd89d9cb4b2b147c2afd2e1c3",
 NAMES[1]:"930791fff3def3faaf378bf382bfa73d7f189cc6ab60ecb8e20c073128abbc9b",
 NAMES[2]:"e540e4641b0fae5eccf099c9bd8b5af1bbb740aa1dbbff442195074b6dbcd483",
}
TIFF="word/media/image3.tif"
TIFF_SHA="fa95d216ae8b489f428668e55ed6e085d1283cd9b48cc966424c8eda3ad57213"
GROUPS=["all","reference_positive","reference_negative"]
F2=[
 ("Global","p-tau181",(96,352),[45,80,115],["81.0","82.2","78.7"]),
 ("MTL","p-tau181",(96,352),[275,310,345],["83.2","82.2","85.1"]),
 ("NEO-T","p-tau181",(539,795),[275,310,345],["86.7","86.6","87.2"]),
 ("FDG","p-tau181",(96,352),[515,550,585],["73.0","72.2","74.5"]),
]
S3=[
 ("Global","MTL",(600,1930),[350,517,688],["81.0","76.6","89.3"]),
 ("Global","NEO-T",(2560,3920),[350,517,688],["85.4","82.2","91.5"]),
 ("Global","FDG",(600,1930),[1604,1775,1940],["67.2","63.3","74.4"]),
 ("MTL","NEO-T",(2560,3920),[1604,1775,1940],["94.9","93.3","97.8"]),
 ("MTL","FDG",(600,1930),[2843,3010,3188],["75.2","74.4","76.6"]),
 ("NEO-T","FDG",(2560,3920),[2843,3010,3188],["74.5","72.3","80.8"]),
]
PALETTE=np.array([[255,192,128],[247,171,233],[145,191,250],[160,255,161]],dtype=np.int32)

def read(name, local):
    if local is not None:
        d=(local/name).read_bytes()
    else:
        for attempt in range(3):
            try:
                req=urllib.request.Request(BASE+name,headers={"User-Agent":"Public academic replication of PMC10308642"})
                with urllib.request.urlopen(req,timeout=85) as r:
                    d=r.read()
                break
            except (urllib.error.URLError,TimeoutError):
                if attempt==2: raise
                time.sleep(attempt+1)
    h=hashlib.sha256(d).hexdigest()
    if h!=SHA[name]:
        raise ValueError(f"{name}: {h}, expected {SHA[name]}")
    return d

def xt(e): return " ".join("".join(e.itertext()).split())
def rdig(x,n=9): return float(f"{x:.{n}g}")
def table(root, id):
    return [[xt(c) for c in row] for row in root.findall(f".//table-wrap[@id='{id}']//tr")]

def pct10(k,n): return (2000*k+n)//(2*n)
def printed_pct10(s): return int(Decimal(s)*10)
def fractions(s, upper, full=False):
    return [[k,n] for n in ([upper] if full else range(1,upper+1))
                 for k in range(n+1) if pct10(k,n)==printed_pct10(s)]
def rounded_percent(k,n):
    return str((Decimal(100)*Decimal(k)/Decimal(n)).quantize(Decimal(".1"), rounding=ROUND_HALF_UP))

def tbl3(root, pos, neg):
    a=table(root,"Tab3")
    assert a[0][3:]==["Sensitivity (%)","Specificity (%)","Optimal cutoff"]
    out={}
    names=["Global","MTL","NEO-T","FDG","plasma AB42/40","p-tau181","t-tau","NfL"]
    for name,(label,auc,p,sens,spec,cut) in zip(names, (r for r in a if len(r)==6 and r[0])):
        center,lo,hi=map(float,re.fullmatch(r"([\d.]+) \(([\d.]+)[–-]([\d.]+)\)",auc).groups())
        # Existence of a 2-digit rounded symmetric interval on the raw scale, with [0,1] clipping.
        # Here printed endpoints are all interior, since all upper bounds <= 0.99.
        assert float(hi)<=.99 and float(lo)>.01
        mid=(lo+hi)/2
        q={
          "label":label,"published_AUC_95_CI":[center,lo,hi],"published_cutoff":cut,
          "published_sensitivity_specificity_percent":[sens,spec],
          "raw_scale_symmetric_95_CI_compatible_with_rounding":abs(center-mid)<=.01000000001,
          "printed_CI_midpoint":round(mid,4),
          "ref_positive_n":pos,"ref_negative_n":neg,
          "as_printed_full_denominators":[fractions(sens,pos,True),fractions(spec,neg,True)],
          "transposed_full_denominators":[fractions(spec,pos,True),fractions(sens,neg,True)],
          "as_printed_all_available_case_denominators":[fractions(sens,pos),fractions(spec,neg)],
        }
        out[name]=q
    assert len(out)==8
    return out

def line(a,y,crop,limit,halfband=3):
    lo,hi=crop
    pix=np.median(a[y-halfband:y+halfband+1,lo:hi,:],axis=0)
    d=((pix[:,None,:]-PALETTE[None,:,:])**2).sum(2)
    e=d.min(1)<=limit**2
    x=np.arange(lo,hi)[e]; c=d.argmin(1)[e]
    assert len(x)>.80*(max(x)+.5-(min(x)-.5))
    assert np.all(np.diff(c)>=0), (y,crop,limit,c)
    bounds=[float(min(x)-.5)]
    for i in range(1,4):
        left= max(x[c<i]) if np.any(c<i) else min(x)-1
        right=min(x[c>=i]) if np.any(c>=i) else max(x)+1
        bounds.append(float((left+right)/2))
    bounds.append(float(max(x)+.5))
    return np.array(bounds)

def counts(a,y,crop,n):
    baseline=line(a,y,crop,42)
    if not np.all(np.diff(baseline)>=0): raise ValueError(baseline)
    def recover(edges):
        scaled=n*(edges-edges[0])/(edges[-1]-edges[0])
        return tuple(map(int,np.diff(np.rint(scaled)))), float(np.max(np.abs(scaled-np.rint(scaled))))
    baseline_counts,error=recover(baseline)
    alt=[recover(line(a,y+dy,crop,c)) for dy,c in itertools.product([-4,0,4],[33,42,48])]
    return {"counts":list(baseline_counts),"pixel_edges":baseline.tolist(),"central_max_boundary_residual_in_people":rdig(error),
            "tested_profiles":len(alt),"all_profiles_same_counts":all(k==baseline_counts for k,_ in alt),
            "max_boundary_residual_in_people_over_profiles":rdig(max(x for _,x in alt)),
            "alternate_counts":sorted({k for k,_ in alt if k!=baseline_counts})}

def figure(a, panels, ns):
    out={}
    for first,second,crop,ys,labels in panels:
        key=first+" / "+second
        grp={}
        for g,n,y,s in zip(GROUPS,ns,ys,labels):
            data=counts(a,y,crop,n)
            o,m,b,gg=data["counts"]
            assert sum([o,m,b,gg])==n and min([o,m,b,gg])>=0
            data.update(first_named_positive_orange_blue=o+b,second_named_positive_orange_magenta=o+m,
                        agreement_n=o+gg, printed_agreement_percent=s,
                        recomputed_percent=rounded_percent(o+gg,n),
                        separately_rounded_agreement_components_sum=str(Decimal(rounded_percent(o,n))+Decimal(rounded_percent(gg,n))))
            data["printed_compatible_with_direct_or_component_rounding"]=s in [
                data["recomputed_percent"],data["separately_rounded_agreement_components_sum"]]
            grp[g]=data
        vals=[grp[k]["counts"] for k in GROUPS]
        grp["strata_add_to_total"]=[int(x+y) for x,y in zip(*vals[1:])]==vals[0]
        h=vals[0]
        n=ns[0]; r1=h[0]+h[2]; r2=h[0]+h[1]
        chance=(r1*r2+(n-r1)*(n-r2))/(n*n)
        grp["cohen_kappa_from_colors"]=rdig(((h[0]+h[3])/n-chance)/(1-chance))
        grp["marginal_positive_difference_paired_binomial"]=rdig(binomtest(h[1],h[1]+h[2],.5).pvalue)
        zp=[grp[k]["counts"] for k in GROUPS[1:]]
        out[key]={"first":first,"second":second,"cohorts":grp,
                  "discordant_p_for_sensitivity_across_the_two_markers":rdig(binomtest(zp[0][1],zp[0][1]+zp[0][2],.5).pvalue),
                  "discordant_p_for_specificity_across_the_two_markers":rdig(binomtest(zp[1][1],zp[1][1]+zp[1][2],.5).pvalue)}
    return out

def check_margins(fig, std, ns):
    out={}
    for key,panel in fig.items():
        d=panel["cohorts"]
        obs={}
        for mark,axis in [(panel["first"],"first_named_positive_orange_blue"),
                          (panel["second"],"second_named_positive_orange_magenta")]:
            co=[d[g][axis] for g in GROUPS[1:]]
            goal=std[mark]
            obs[mark]={"reference_positive_negative_marker_positive_color_counts":co,"table3_same_counts":co==goal}
        out[key]=obs
    return out

def pcorr(p,r,n,k):
    df=n-k-2
    a,b=max(0,abs(r)-.0005),abs(r)+.0005
    lo,hi=[float(2*t.sf(z*math.sqrt(df/(1-z*z)),df)) for z in (b,a)]
    if p.startswith("<"): return lo<float(p[1:])
    mid=float(p)
    return hi>=mid-.0005 and lo<mid+.0005

def corr_audit(a, ns):
    g=-1; candidates=defaultdict(int); row_counts=[0]*len(ns); expected_rows=[]
    for line in a:
        c=line[0]
        m=re.search(r"\(\s*n\s*=\s*(\d+)\)",c)
        if m:
            g+=1
            assert int(m.group(1))==ns[g]
        if len(line)!=9 or not re.match(r"(A: Global|T: MTL|T: NEO-T|N: metaROI)",c): continue
        row_counts[g]+=1
        for rc,pc in zip(line[1::2],line[2::2]):
            rc=rc.replace("−","-").replace(" ","")
            pc=pc.replace(" ","").rstrip("*")
            x=float(rc)
            for k in range(7): candidates[k]+=int(pcorr(pc,x,ns[g],k))
    assert row_counts==[4,4,4], (row_counts,a)
    return {"rows_by_group":row_counts,"n":ns,"matches_out_of_48_by_covariate_count":dict(candidates)}

def addendum_tables(z):
    w="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    x=ET.fromstring(z.read("word/document.xml"))
    a=[]
    for tbl in x.findall(".//"+w+"tbl"):
        cells=[["".join(n.text or "" for n in td.iter(w+"t")).strip() for td in row.findall(w+"tc")] for row in tbl.findall(w+"tr")]
        a.append([[" ".join(c.split()) for c in row] for row in cells])
    return a

def feasibility(f2,s3,std,ns):
    # Binary marker-pattern counts, not individual labels or reconstructed people.
    # The solver returns only feasibility, plus residual for an integer witness.
    markers=["Global","MTL","NEO-T","FDG","p-tau181"]
    bits=np.array(list(itertools.product([0,1],repeat=len(markers))),dtype=bool).T
    out={}
    panels=list(f2.values())+list(s3.values())
    assert len(panels)==10
    for j,g in enumerate(GROUPS[1:]):
        out[g]={}
        for mode in ("all_as_in_figure","joint_positive_cells_only","global_MTL_pink_plus1_green_minus1","global_MTL_orange_plus1_blue_minus1"):
            if j==1 and mode.startswith("global_MTL"): continue
            x=[*bits,np.ones(32)]; targets=[std[k][j] for k in markers]+[ns[j+1]]
            for p in panels:
                a,b=(bits[markers.index(k)] for k in [p["first"],p["second"]])
                h=p["cohorts"][g]["counts"].copy()
                if g=="reference_positive" and [p["first"],p["second"]]==["Global","MTL"]:
                    if mode=="global_MTL_pink_plus1_green_minus1": h[1]+=1; h[3]-=1
                    if mode=="global_MTL_orange_plus1_blue_minus1": h[0]+=1; h[2]-=1
                f=[a&b,(~a)&b,a&(~b),(~a)&(~b)]
                take=1 if mode=="joint_positive_cells_only" else 4
                x.extend(f[:take]); targets.extend(h[:take])
            x=np.asarray(x,dtype=float)
            optim=milp(np.zeros(32),integrality=np.ones(32),bounds=Bounds(np.zeros(32),np.full(32,np.inf)),
                       constraints=LinearConstraint(x,targets,targets))
            assert optim.status in (0,2)
            q={"feasible":optim.status==0,"number_of_constraints":len(targets),"number_of_nonnegative_integer_states":32}
            if optim.status==0:
                v=np.rint(optim.x)
                assert np.all(v>=0) and np.all(x@v==targets)
                q["max_integer_witness_constraint_error"]=0
            out[g][mode]=q
    assert out["reference_negative"]["all_as_in_figure"]["feasible"]
    assert not out["reference_positive"]["all_as_in_figure"]["feasible"]
    assert all(out["reference_positive"][k]["feasible"] for k in out["reference_positive"] if k!="all_as_in_figure")
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir",type=Path)
    args=p.parse_args()
    xml,jpg,docx=[read(n,args.source_dir) for n in NAMES]
    root=ET.fromstring(xml)
    cap=xt(root.find(".//fig[@id='Fig2']/caption"))
    assert "positive SUVR value on PET and negative p-tau181 level" in cap
    assert "negative SUVR value on PET and positive p-tau181 level" in cap
    c=table(root,"Tab1")
    npos,nneg=map(int,c[1][1:3]); ns=[npos+nneg,npos,nneg]
    assert ns==[137,90,47]
    tab3=tbl3(root,npos,nneg)
    ordinary=["Global","MTL","NEO-T","p-tau181","t-tau","NfL"]
    switched=["FDG","plasma AB42/40"]
    std={}
    for k in ordinary+switched:
        z=tab3[k]["as_printed_full_denominators" if k in ordinary else "transposed_full_denominators"]
        (tp,_),(tn,_)=z[0][0],z[1][0]
        assert len(z[0])==len(z[1])==1
        std[k]=[tp,nneg-tn]
    f2=figure(np.asarray(Image.open(io.BytesIO(jpg)).convert("RGB"),dtype=np.int32),F2,ns)
    assert all(p["cohorts"]["strata_add_to_total"] and all(p["cohorts"][g]["all_profiles_same_counts"] for g in GROUPS) for p in f2.values())
    z=zipfile.ZipFile(io.BytesIO(docx)); tif=z.read(TIFF)
    assert hashlib.sha256(tif).hexdigest()==TIFF_SHA
    s3=figure(np.asarray(Image.open(io.BytesIO(tif)).convert("RGB"),dtype=np.int32),S3,ns)
    s1,*_=addendum_tables(z)
    f2m=check_margins(f2,std,ns); s3m=check_margins(s3,std,ns)
    assert all(x["table3_same_counts"] for q in f2m.values() for x in q.values())
    res={"DOI":"10.1186/s40035-023-00365-x","source_sha256":SHA,"figure_s3_embedded_tiff_sha256":TIFF_SHA,
         "reference_group_sizes":dict(zip(GROUPS,ns)),"table3":tab3,
         "marker_positive_full_counts_reference_pos_and_neg":std,"figure2":f2,"figure_s3":s3,
         "figure2_marginals_against_table3":f2m,"figure_s3_marginals_against_table3":s3m,
         "table2":corr_audit(table(root,"Tab2"),ns),"table_s1":corr_audit(s1,[136,89,47]),
         "conditional_five_marker_joint_tables":feasibility(f2,s3,std,ns)}
    print(json.dumps(res,ensure_ascii=False,indent=2))
if __name__=="__main__":
    main()
