#!/usr/bin/env python3
"""Aggregate source-table checks for GPB qzae033 discovery RF features."""
import argparse
import hashlib
import io
import json
from pathlib import Path
from xml.etree import ElementTree as ET
from urllib.request import urlopen
from zipfile import ZipFile
import numpy as np
import openpyxl
from scipy.stats import rankdata

URL="https://pmc-oa-opendata.s3.amazonaws.com/PMC11423856.1/qzae033_supplementary_data.zip"
SHA256="d55237f0a4a7609b1667027efabf7e92d5b3b4f147c820d1a9247e790552b7ff"
NS="{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
def check(p):
    b=Path(p).read_bytes() if p else urlopen(URL,timeout=100).read()
    assert hashlib.sha256(b).hexdigest()==SHA256
    with ZipFile(io.BytesIO(b)) as z:
        a=z.read("Table S2-done.xlsx"); f=z.read("Table S4-done.xlsx")
    sha2=hashlib.sha256(a).hexdigest()
    with ZipFile(io.BytesIO(a)) as z:
        hdr_strings=(ET.fromstring(z.read("xl/sharedStrings.xml")) if "xl/sharedStrings.xml" in z.namelist() else None)
        strings=["".join(j.text or "" for j in x.iter(NS+"t")) for x in hdr_strings] if hdr_strings is not None else []
        genes=[]
        values=np.empty((7028,75))
        i=0
        with z.open("xl/worksheets/sheet1.xml") as ss:
            for _,row in ET.iterparse(ss,events=["end"]):
                if row.tag != NS+"row":
                    continue
                if int(row.get("r"))>=4:
                    cells=row.findall(NS+"c")
                    assert len(cells)==76
                    g=cells[0]; t=g.get("t"); val=g.findtext(NS+"v")
                    if t=="s": val=strings[int(val)]
                    if t=="inlineStr": val="".join(x.text or "" for x in g.iter(NS+"t"))
                    genes.append(val)
                    values[i,:]=[float(x.findtext(NS+"v")) for x in cells[1:]]
                    i+=1
                row.clear()
        assert i==7028==len(set(genes))
    w=openpyxl.load_workbook(io.BytesIO(f),read_only=True,data_only=True)
    rows=list(w.active.values);w.close()
    assert rows[2]==("Gene_symbol","SLabel","SIDP","FC","P value","Mean","Cox P","Cox HR","adj.P value")
    s=rows[3:]
    assert len(s)==58 and len(set(x[0] for x in s))==58
    p=np.array([x[4] for x in s]);q=np.array([x[8] for x in s]);dist=np.array([x[2] for x in s])
    sort=np.argsort(p);pr=p[sort];qr=q[sort]
    m=round(qr[0]/pr[0]); assert m==2031
    check_rank=m*pr/qr; ok=np.isclose(check_rank,np.rint(check_rank),rtol=0,atol=1e-8)
    assert sum(ok)==25 and len(set(np.rint(check_rank[ok]).astype(int)))==23
    local_bh=np.minimum.accumulate((len(p)*pr/np.arange(1,len(p)+1))[::-1])[::-1]
    feat_idx=[genes.index(x[0]) for x in s]
    rpos=rankdata(-values,method="min",axis=0).min(axis=1)
    ranks={}
    for k in [500,1100]:
        incl=(rpos<=k)
        ix_sort=np.argsort(-values,axis=0)
        xx=np.take_along_axis(values,ix_sort,axis=0)
        ranks[str(k)]={"tie_inclusive_gene_union":int(sum(incl)),
                         "columns_boundary_tie":int(sum(xx[k-1,:]==xx[k,:])),
                         "published_58_in_union":int(sum(incl[feat_idx])),
                         "out_of_union_best_ranks_only":sorted(int(rpos[j]) for j in feat_idx if not incl[j])}
    by={}
    for level in ["C1","C2","C3"]:
        a=[x for x in s if x[1]==level]
        by[level]={"n":len(a),"P_lt_0_05":int(sum(float(x[4])<.05 for x in a)),
                   "adjP_lt_0_05":int(sum(float(x[8])<.05 for x in a))}
    return {"S2_XLSX_sha256":sha2,"S4_XLSX_sha256":hashlib.sha256(f).hexdigest(),
            "S4_candidate_n":len(s),"P_lt_0_01":int(sum(p<.01)),"adjP_lt_0_05":int(sum(q<.05)),
            "P_range":[float(p.min()),float(p.max())],"adjP_range":[float(q.min()),float(q.max())],
            "SIDP_fraction_range":[float(dist.min()),float(dist.max())],"by_S4_label":by,
            "BH_fingerprint":{"first_ratio_integer":m,"integer_ranks_per_printed_row":np.rint(check_rank[ok]).astype(int).tolist(),
                              "distinct_integer_ranks":len(set(np.rint(check_rank[ok]).astype(int))),
                              "n_plateaus_to_12_decimals":len(set(np.round(q,12))),
                              "adjP_pairwise_descents_in_raw_p_order":int(sum(np.diff(qr)<-1e-12)),
                              "BH_with_58_listed_rows_max_abs_diff":float(max(abs(local_bh-qr)))},
            "rank_aggregation_from_S2":ranks,
            "Cox_P_label":{"n_above_one":sum(float(x[6])>1 for x in s),
                           "range":[min(float(x[6]) for x in s),max(float(x[6]) for x in s)]}}
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path)
    x=p.parse_args()
    print(json.dumps(check(x.archive),indent=2,ensure_ascii=False))
