#!/usr/bin/env python3
"""Recover StateNet's published S5 integer denominators and fold-opening traces."""
import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import io
import json
from math import ceil, lcm
from pathlib import Path
from urllib.request import Request,urlopen
from zipfile import ZipFile
from openpyxl import load_workbook

URL="https://pmc-oa-opendata.s3.amazonaws.com/PMC13833375.1/qzaf123_supplementary_data.zip"
ZIP_SHA="84f628a75c4b95ec262b58533bb62130471f0b7f63adf07da85da45970245f9f"
TABLE_SHA="412441fe9803cf0ee7d89ababe8b0f3d0c18aa7b9bfed8b3a06428843ea969fb"
N=159372

def audit(raw):
    assert sha256(raw).hexdigest()==ZIP_SHA
    with ZipFile(io.BytesIO(raw)) as zz:
        b=zz.read("Supplementary Tables.xlsx")
    assert sha256(b).hexdigest()==TABLE_SHA
    w=load_workbook(io.BytesIO(b),data_only=True,read_only=True)
    rows=w["Verification Results Record"]
    it=rows.iter_rows(values_only=True)
    assert next(it)[0].startswith("Table S5")
    next(it)
    assert next(it)==("Fold","Epoch","Training_Accuracy","Training_Loss","Validation_Accuracy","Validation_Loss")
    groups=defaultdict(list)
    for r in it:
        groups[r[0]].append(r)
    assert len(groups)==5 and all([r[1] for r in rr]==list(range(1,21)) for rr in groups.values())
    pool=N-ceil(N/10)
    result={}
    n_not_demo=0
    for fold,rr in groups.items():
        v=pool//5+(fold<=pool%5)
        t=pool-v
        cols={}
        for j,count,demo,name in ((2,t,720,"training"),(4,v,180,"validation")):
            vals=[r[j] for r in rr]
            fracs=[Fraction(x).limit_denominator(N) for x in vals]
            assert all(abs(float(a)-v)<1e-13 for a,v in zip(fracs,vals))
            observed=lcm(*(x.denominator for x in fracs))
            assert observed==count
            err=max(abs(x*count-round(x*count)) for x in vals)
            assert err<2e-10
            demo_fails=sum(abs(x*demo-round(x*demo))>1e-9 for x in vals)
            n_not_demo+=demo_fails
            cols[name]={"minimal_common_rational_denominator_given_rounding":observed,
                        "expected_full_split_cell_count":count,
                        "maximum_distance_from_integer":err,
                        "incompatible_with_demo_count":demo_fails,
                        "first_epoch_integer_correct_count":round(vals[0]*count),
                        "last_epoch_integer_correct_count":round(vals[-1]*count),
                        "first_epoch_accuracy":vals[0],"last_epoch_accuracy":vals[-1]}
        result[fold]={**cols,
                      "first_training_loss":rr[0][3],"last_training_loss":rr[-1][3],
                      "first_validation_loss_as_published":rr[0][5],
                      "last_validation_loss_as_published":rr[-1][5],
                      "prior_fold_seen_under_reused_state_if_used":0 if fold==1 else v}
    return dict(zip_sha256=ZIP_SHA,published_zip_url=URL,sheet_sha256=TABLE_SHA,
                published_cell_count=N,full_split_holdout=ceil(N/10),fold_pool=pool,
                individually_checked_accuracy_cells=200,accuracy_cells_incompatible_with_demo=n_not_demo,
                folds=result,publication_final_model_state="not identifiable from aggregate table")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir",type=Path); args=p.parse_args()
    if args.source_dir: raw=(args.source_dir/"state-supp.zip").read_bytes()
    else:
        with urlopen(Request(URL,headers={"User-Agent":"Reproducibility audit/1.0"}),timeout=60) as s:
            raw=s.read(24*1024*1024)
    print(json.dumps(audit(raw),indent=2,ensure_ascii=False))
if __name__=="__main__":main()
