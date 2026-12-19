#!/usr/bin/env python3
"""Reconstruct sample, donor and score-threshold counts; write aggregate output only."""
import argparse, gzip, hashlib, io, json, math, re, urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean
from xml.etree import ElementTree as E
from zipfile import ZipFile
from openpyxl import load_workbook

DIR = Path(__file__).resolve().parent
FILES = json.loads((DIR/"singlecell-sources.json").read_text())["files"]
POS = "MSI-H"

def data(k, loc):
    o = FILES[k]
    if loc:
        b = (loc/o["name"]).read_bytes()
    else:
        with urllib.request.urlopen(o["url"],timeout=70) as f: b=f.read()
    assert hashlib.sha256(b).hexdigest()==o["sha256"], k
    return b

def book(z,n):
    w=load_workbook(io.BytesIO(z.read(f"Table S{n}-done.xlsx")),read_only=True,data_only=True)
    try: return [r for i,r in enumerate(w.active.values,1) if i>=4 and r[0] and r[5] is not None]
    finally: w.close()

def geo(b, acc):
    result=defaultdict(list)
    for l in gzip.decompress(b).decode().splitlines():
        if l.startswith("^SAMPLE = "): m={}
        elif l.startswith("!Sample_title = "):
            v=l.split(" = ",1)[-1]
            k=v if acc=="GSE132465" else re.search(r"patient (C[0-9]+_(?:TA|TB|T|N)) \[",v)[1]
            result[k].append(m)
        elif l.startswith("!Sample_characteristics_ch1 = "):
            k,v=l.split(" = ",1)[-1].split(": ",1); m[k]=v
    return result

def score(rows,i):
    p=[r[i] for r in rows if r[2]==POS]
    n=[r[i] for r in rows if r[2]!=POS]
    u=sum(x>y for x in p for y in n)+.5*sum(x==y for x in p for y in n)
    z=(u-len(p)*len(n)/2)/math.sqrt(len(p)*len(n)*(len(p)+len(n)+1)/12)
    return dict(AUC=u/(len(p)*len(n)), two_sided_ranksums_normal_p=math.erfc(abs(z)/math.sqrt(2)))

def clinical_stats(rows,a,i,b):
    tp=sum(r[2]==POS and r[i]>=b for r in rows)
    tn=sum(r[2]!=POS and r[i]<b for r in rows)
    p=sum(r[2]==POS for r in rows); n=len(rows)-p
    den=p+tp+n-tn
    if not all(abs(x-y)<=0.000050000001 for x,y in [(2*tp/den,a[0]),((tp+tn)/len(rows),a[1]),(tp/p,a[2]),(tn/n,a[3])]):
        return None
    prec=tp/(tp+n-tn) if tp+n-tn else None
    if a[4] is None:
        if prec is not None: return None
    elif prec is None or abs(prec-a[4])>0.000050000001:
        return None
    return dict(TP=tp,TN=tn,FP=n-tn,FN=p-tp)

def main(loc):
    z=ZipFile(io.BytesIO(data("supplement",loc)))
    ss11,ss13=book(z,11),book(z,13)
    r12=ZipFile(io.BytesIO(z.read("Table S12-done.docx")))
    d=E.fromstring(r12.read("word/document.xml"))
    nums=[]
    for t in d.findall(".//{*}tr")[1:]:
        values=["".join(t.itertext()).replace(" ","") for t in t.findall("{*}tc")]
        acc,_,nn,method,*ss=values
        nums.append((acc,int(nn),method,[float(x) if x!="NA" else None for x in ss]))
    assert len(nums)==6 and len(ss11)==133 and len(ss13)==21438
    output={"TableS12":[]}
    sections={}
    for acc,nn,m,v in nums:
        rs=[r for r in ss11 if acc=="All" or r[1]==acc]
        assert len(rs)==nn
        sections[acc]=rs
        i=7 if m=="MSIsensor-RNA" else 8
        c=score(rs,i)
        assert abs(v[0]-c["AUC"])<0.000050000001
        scores=sorted({r[i] for r in rs})
        ranges=[]
        for lo,hi in zip([-math.inf]+scores,scores+[math.inf]):
            stats=clinical_stats(rs,v[1:],i,hi)
            if stats is not None: ranges.append((lo,hi,stats))
        lo,hi,stats=ranges[0]
        assert len(ranges)==1
        output["TableS12"].append(dict(GEO=acc,method=m,N=nn,printed_AUC=v[0],recomputed=c, counts=stats,
            threshold_interval_lower_exclusive=lo if math.isfinite(lo) else None,
            threshold_interval_upper_inclusive=hi if math.isfinite(hi) else None))
    groups=defaultdict(list)
    source={}
    normal=Counter()
    for acc in ("GSE132465","GSE178341"):
        geo_rows=geo(data(acc,loc),acc)
        source[acc]=dict(GEO_GSM_records=sum(map(len,geo_rows.values())),specimens=len(geo_rows))
        for r in sections[acc]:
            k=r[0]
            recs=geo_rows[k]
            if acc=="GSE132465":
                u,={x["patient_id"] for x in recs}
                x,={x["tissue type"] for x in recs}
                assert (x=="Normal mucosa")== (r[5]=="Normal")
            else:
                u=k.split("_",1)[0]
                x,={a["specimen_type"] for a in recs}
                assert (x=="N")== (r[5]=="Normal")
                mmr,={a["mmrstatus"] for a in recs}
                if x=="N":
                    normal[mmr]+=1
                else:
                    assert (mmr=="MMRd")== (r[2]==POS)
            groups[acc,u].append(r)
    denominators={}
    donorrows=[]
    for (acc,_),rs in groups.items():
        t=[r for r in rs if r[5]=="Tumor"]
        n=[r for r in rs if r[5]=="Normal"]
        l,={r[2] for r in t}
        st=denominators.setdefault(acc,Counter())
        st["donors"]+=1; st["tumor_rows"]+=len(t); st["normal_rows"]+=len(n)
        st["donors_with_normal_and_tumor"]+=bool(n and t)
        st["MSI-H_tumor_donors"]+=l==POS
        st["normal_MSS_with_same_donor_MSI-H_tumor"]+=sum(r[2]=="MSS" and l==POS for r in n)
        a=list(t[0]); a[7]=mean(r[7] for r in t); a[8]=mean(r[8] for r in t)
        donorrows.append(a)
    published={r[0]:r for r in sections["GSE178341"]}
    points=defaultdict(list)
    for r in ss13:
        specimen="_".join(r[0].split("_",2)[:2])
        v=published[specimen]
        assert (v[2],v[5])==(r[6],r[7])
        points[specimen].append(r[5])
    assert len(points)==100
    assert all(len(rs)==published[k][4] for k,rs in points.items())
    # For a reported ratio of cells called MSI, its denominator must produce an integer numerator.
    ratio_denominators={}
    for name,j in (("all_cells_column_D",3),("high_quality_column_E",4)):
        errs=[(abs(r[8]*r[j]-round(r[8]*r[j])), r[8]) for r in ss11]
        ratio_denominators[name]=dict(integer_numerator_cells=sum(e<1e-8 for e,_ in errs),
            integer_numerator_nonextreme=sum(e<1e-8 and v not in (0,1) for e,v in errs),
            maximum_absolute_integer_residual=max(e for e,_ in errs))
    assert ratio_denominators["all_cells_column_D"]["integer_numerator_nonextreme"]==35
    assert ratio_denominators["high_quality_column_E"]["integer_numerator_nonextreme"]==0
    out_common=dict(
        PreMSIm_reported_proportion_denominator_controls=ratio_denominators,
        PreMSIm_scores_equal_to_1=sum(r[8]==1 for r in ss11),
        GEO_units=denominators,
        matched_public_sources=source,
        GEO_GSE178341_normal_MMR_status=normal,
        specimen_total_cells_S11=sum(r[3] for r in ss11),
        high_quality_cells_S11=sum(r[4] for r in ss11),
        S13_cells=len(ss13), S13_parent_tissue_count=len(points),
        S13_max_abs_mean_score_delta=max(abs(mean(rs)-published[k][7]) for k,rs in points.items()),
        source_aggregate_AUCs={k:[score(rr,i)["AUC"] for i in (7,8)] for k,rr in {
            "133_tissue_rows":ss11, "87_tumor_rows":[r for r in ss11 if r[5]=="Tumor"],
            "85_donor_mean_tumor_scores":donorrows}.items()})
    return dict(**out_common,**output)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__); p.add_argument("--source-dir",type=Path)
    print(json.dumps(main(p.parse_args().source_dir),indent=2,sort_keys=True))
