#!/usr/bin/env python3
"""Recompute published aggregate QC arithmetic; no laboratory procedure or case data."""
import argparse
import hashlib
import itertools
import json
import re
import statistics
import urllib.request
from decimal import Decimal as D
from pathlib import Path
import fitz

REC = [
 ("1a","0.2675","0.3500","0.4175","119.3"),
 ("1b","0.2675","0.5130","0.5675","110.6"),
 ("1c","0.2675","0.8649","0.8675","100.3"),
 ("2a","0.4516","0.6842","0.6016","87.9"),
 ("2b","0.4516","0.8909","0.7516","84.4"),
 ("2c","0.4516","1.101","1.0516","95.6"),
]
S2 = [
 ("0.00948","0.000738","7.78","5.56"),
 ("0.116","0.00650","5.60","5.09"),
 ("0.0592","0.00545","9.19","9.19"),
 ("0.128","0.00676","5.30","5.30"),
 ("0.882","0.0526","5.96","5.96"),
]
S5=[
("0.1172","0.8772","0.0139","0.0150"),("0.1256","0.8679","0.0147","0.0141"),
("0.1205","0.8744","0.0158","0.0157"),("0.1167","0.8403","0.0128","0.0141"),
("0.1341","0.9311","0.0126","0.0126"),("0.1341","0.9429","0.0115","0.0120"),
("0.1214","0.7975","0.0130","0.0129"),("0.1198","0.8368","0.0119","0.0125"),
("0.1230","0.8568","0.0127","0.0126"),("0.1309","0.8391","0.0129","0.0124"),
]

def span(x):
    n=D(x); err=D(".5").scaleb(n.as_tuple().exponent)
    return (n-err,n+err)

def joint(a,b):
    return max(a[0],b[0])<=min(a[1],b[1])

def four(bg,m,theory):
    return (100*theory/m,100*m/theory,100*(m-bg)/(theory-bg),100*(m-bg)/theory)

def recalc(row):
    k,b,m,t,r=row
    calcs=four(*map(D,(b,m,t)))
    vals=[four(*ss) for ss in itertools.product(*map(span,(b,m,t)))]
    mins=[min(s) for s in zip(*vals)]
    maxs=[max(s) for s in zip(*vals)]
    labels=["theoretical_total_over_measured","measured_over_theoretical_total",
            "net_measured_over_theoretical_increment","net_measured_over_theoretical_total"]
    return {"published_rate":float(r),
            "comparisons":{k:{"center":float(i),"input_rounding_range":[float(a),float(b)],
                              "compatible_at_display_precision":joint((a,b),span(r))}
                            for k,i,a,b in zip(labels,calcs,mins,maxs)}}
def cv(x):
    return 100*statistics.stdev(x)/statistics.mean(x)

def qc(refer):
    out={}
    for j,(m,s,x,p) in enumerate(refer,start=1):
        (ml,mh),(sl,sh)=span(m),span(s)
        lo,hi=100*sl/mh,100*sh/ml
        out[str(j)]={"table_cv":float(x),"text_cv":float(p),
                     "center_cv":float(100*D(s)/D(m)),"rounding_range":[float(lo),float(hi)],
                     "table_compatible":joint((lo,hi),span(x)),
                     "text_compatible":joint((lo,hi),span(p))}
    return out

def source_check(root):
    manifest=json.loads(Path(__file__).with_name("sources.json").read_text(encoding="utf8"))["files"]
    out={}
    for rec in manifest:
        k=rec["id"]
        if k not in ("esm1","esm2"):continue
        if root:b=(root/rec["name"]).read_bytes()
        else:
            req=urllib.request.Request(rec["url"],headers={"User-Agent":"Mozilla/5.0"})
            with urllib.request.urlopen(req,timeout=45) as rr:b=rr.read()
        actual=hashlib.sha256(b).hexdigest()
        assert actual==rec["sha256"] and len(b)==rec["bytes"],(k,actual,len(b))
        d=fitz.open(stream=b,filetype="pdf")
        def txt(i):return " ".join(d[i].get_text().split())
        if k=="esm1":
            t=txt(5)
            assert ("5.56, 5.09, 9.19, 5.30" in t and "84.4%" in t and "119.3%" in t
                    and "subtracting the endogenous" in t),t[:1600]
        else:
            t=txt(1)
            for _,b,m,v,r in REC:
                assert b in t and bool(re.search(r"\b"+re.escape(v)+r"\s+"+re.escape(r)+r"\b",t)) and m in t
            t=txt(0)
            for a,b,c,_ in S2:assert all(x in t for x in (a,b,c))
            t=txt(2)
            for row in S5:assert all(x in t for x in row)
        out[k]=actual
    return out

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--source-dir",type=Path)
    root=ap.parse_args().source_dir
    out={"source_checks":source_check(root),
         "S3_recovery":{r[0]:recalc(r) for r in REC},
         "S2_coefficients_of_variation":qc(S2)}
    rows=list(zip(*S5))
    out["S5_sample_CV_control"]=[]
    for r, pub in zip(rows,("5.28","5.07","9.90","9.27")):
        a=[cv(list(map(float,w))) for w in itertools.product(*map(span,r))]
        lo,hi=min(a),max(a)
        out["S5_sample_CV_control"].append({"published":float(pub),"center":cv(list(map(float,r))),
           "attainable_spanned_by_rounded_input_corners":[lo,hi],
           "published_matches":joint((D(str(lo)),D(str(hi))),span(pub))})
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))

if __name__=="__main__":main()
