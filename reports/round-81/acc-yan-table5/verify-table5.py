#!/usr/bin/env python3
"""Check printed accuracy and Cohen kappa by enumerating integer binary tables."""
import argparse
from collections import Counter
import csv
from fractions import Fraction as F
import gzip
from hashlib import sha256
from io import BytesIO, TextIOWrapper
import json
from pathlib import Path
from urllib.request import urlopen
from xml.etree import ElementTree as ET
PM="https://pmc-oa-opendata.s3.amazonaws.com/PMC8215582.1/"
XML="PMC8215582.1.xml"
FTP="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE76nnn/"
INPUT={XML:PM+XML,**{f"GSE{x}.matrix.gz":f"{FTP}GSE{x}/matrix/GSE{x}_series_matrix.txt.gz" for x in (76019,76021)}}
def num(s):return F(s.replace("−","-"))
def fits(actual,printed):
    x=num(printed)
    # Source prints four decimal places for nonzero cells.
    return abs(actual-x)<F(1,20000)
def h(c):return {"ACC":c.get("ACC",0),"ACA":c.get("ACA",0),"UND":c.get("UND",0)}
def matrix(blob):
    rs=[]
    with TextIOWrapper(gzip.GzipFile(fileobj=BytesIO(blob)),encoding="utf-8") as f:
        for l in f:
            if l.startswith("!series_matrix_table_begin"): break
            if l.startswith("!Sample_characteristics_ch1"):
                _,*v=next(csv.reader([l],delimiter="\t"))
                rs.append(v)
    n=len(rs[0])
    char=[dict((a.strip().lower(),b.strip()) for a,_,b in (entry.partition(":") for entry in col)) for col in zip(*rs)]
    return {"n":n,"histology":h(Counter(r["histology"] for r in char)),
            "EFS_events":sum(int(r["efs.event"]) for r in char)}
def one(n,k):
    # k is integer number of correct classifications; cells TP/FN/TN/FP.
    for tp in range(k+1):
        tn=k-tp
        for fn in range(n-k+1):
            fp=n-k-fn
            real=tp+fn
            pred=tp+fp
            exp=F(real*pred+(n-real)*(n-pred),n*n)
            if exp==1:continue
            kap=(F(k,n)-exp)/(1-exp)
            yield (real,tp,fn,tn,fp,kap)
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--inputs",type=Path)
    a=parser.parse_args()
    files={k:(a.inputs/k).read_bytes() if a.inputs else urlopen(u,timeout=70).read() for k,u in INPUT.items()}
    root=ET.fromstring(files[XML]).find("body")
    t=next(k for k in root.iter("table-wrap") if k.get("id")=="T5")
    data={}
    cols=["LDA","KNN","Linear-SVM","Polynomial-SVM","RBF-SVM","Sigmoid-SVM"]
    for row in t.findall(".//tbody/tr"):
        cells=[" ".join("".join(x.itertext()).split()) for x in row.findall("td")]
        group, split, lda, *combo=cells
        vals=[(lda,None)]+list(zip(combo[::2],combo[1::2]))
        assert len(vals)==6
        data[group]=(split,dict(zip(cols,vals)))
    work={}
    for g in (76019,76021):
        src=matrix(files[f"GSE{g}.matrix.gz"])
        label=f"GSE{g}"
        split,cols0=data[label]
        poss_n=[n for n in range(2,src["n"]+1)
                if all(any(fits(F(k,n),acc) for k in range(n+1)) for acc,_ in cols0.values())]
        assert poss_n==[src["n"]]
        source=src["n"]
        out={}
        pos_sets=[]
        for cl,(acc,kap) in cols0.items():
            k,=[k for k in range(source+1) if fits(F(k,source),acc)]
            item={"accuracy_printed":acc,"kappa_printed":kap,"correct_at_source_n":k}
            if kap is not None:
                pool=list(one(source,k))
                matches=[v for v in pool if fits(v[-1],kap)]
                item["possible_true_positive_class_sizes"]=sorted({r[0] for r in matches})
                item["matching_integer_tables_with_EFS_positives"]=[r[1:-1] for r in matches if r[0]==src["EFS_events"]]
                item["maximum_possible_kappa_at_accuracy"]=round(float(max(r[-1] for r in pool)),9)
                if matches:
                    pos_sets.append({r[0] for r in matches})
            out[cl]=item
        work[label]={"archive":src,"printed_split":split,"only_denominator_up_to_archive_n":poss_n,
           "classifiers":out,"positive_class_sizes_shared_by_feasible_printed_pairs":sorted(set.intersection(*pos_sets))}
    css=work["GSE76021"]["classifiers"]["KNN"]
    assert css["correct_at_source_n"]==21 and len(css["possible_true_positive_class_sizes"])==0
    return {"table5":work,"confusion_cell_order":["TP","FN","TN","FP"],
      "source_sha256":{k:sha256(v).hexdigest() for k,v in files.items()}}

if __name__=="__main__":
    print(json.dumps(main(),ensure_ascii=False,indent=2,sort_keys=True))
