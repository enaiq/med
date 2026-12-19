#!/usr/bin/env python3
"""Audit exact GEO assay recurrence and the published ABAT forest, without exporting patients."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
from hashlib import sha256
from io import BytesIO, TextIOWrapper
from itertools import combinations
import json
import math
from pathlib import Path
import re
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np
from scipy.optimize import minimize_scalar

PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC11464420.1"
SOURCE_INFO={
 "article.xml": (PMC+"/PMC11464420.1.xml","7a0ced306919d30fecd12922c990168ca0a39c89c273c3bf5ac140429f061a4d"),
 "supp.zip":(PMC+"/qzae045_supplementary_data.zip","99d34e905a617b223ca8174ecbe52461dcd846d99e02928e7f4faf84045a512e"),
}
GEO_HASH={
 "GSE10886-GPL1390":"db7ef51833b52ce9a5a6b6774469eff199b935861f1840787c6e091e46f8c8fb",
 "GSE10886-GPL887":"bb3519a3eb55420285b8a6959f84e776c991c1a5d422df0af680e24b4b260a91",
 "GSE18229-GPL1390":"1c086ad83dff988d031a6c53c25ebc0977691def794305e628eca39dd7de1a0e",
 "GSE18229-GPL887":"e4e4a0687747dfea70b11e0dc91f1391d3227d4a5d4ba9cef5e429ba1667908e",
 "GSE2607-GPL1390":"797c6959f2fe8f80f32d835c46bcb557eaf6ada9de922acac78459453acc477c",
 "GSE2607-GPL887":"a993a3f0ede186ea2b93061cb779f029a6d15c3ba128fa9ceffd66f1c07552a4",
 "GSE6130-GPL1390":"b1d1465ddb07a874139a8588fecc56e49dbde75ec7cc0250deeba040143c6e2f",
 "GSE6130-GPL887":"1dc38beb59e6b2a6284856f62a8715aa23e2fa625d8050fb295909e6b51c03cb",
}
for k,h in GEO_HASH.items():
    g=k.split("-")[0]
    SOURCE_INFO[k+".gz"]=(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/matrix/{k}_series_matrix.txt.gz",h)

def read(k,root,registry=SOURCE_INFO):
    u,h=registry[k]
    if root:
        raw=(root/k).read_bytes()
    else:
        with urlopen(Request(u,headers={"User-Agent":"research-reproducibility/1.0"}),timeout=100) as f: raw=f.read()
    if sha256(raw).hexdigest()!=h: raise ValueError(f"Source SHA-256 changed: {k}")
    return raw

def tabledoc(b):
    doc=ET.fromstring(ZipFile(BytesIO(b)).read("word/document.xml"))
    ns={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    return [["".join(x.text or "" for x in c.findall(".//w:t",ns)) for c in r.findall("w:tc",ns)] for r in doc.findall(".//w:tr",ns)]

def metadata(blob):
    hdr={}; meta=[]
    with TextIOWrapper(gzip.GzipFile(fileobj=BytesIO(blob)),encoding="utf-8") as f:
        for l in f:
            a=l.rstrip("\r\n").split("\t")
            k=a[0]; v=[x.strip('"') for x in a[1:]]
            if k=="!series_matrix_table_begin":break
            if k in ("!Sample_geo_accession","!Sample_title"): hdr[k]=v
            elif k in ("!Sample_description","!Sample_characteristics_ch1","!Sample_characteristics_ch2"):meta.append(v)
        keys=hdr["!Sample_geo_accession"]
        assert len(set(keys))==len(keys) and all(len(m)==len(keys) for m in meta)
        X={};rows=0
        c=[sha256() for _ in keys]
        h=f.readline().rstrip("\r\n").split("\t")
        assert [x.strip('"') for x in h[1:]]==keys
        for l in f:
            if l.startswith("!series_matrix_table_end"):break
            vv=l.rstrip("\r\n").split("\t")
            assert len(vv)==len(keys)+1
            prefix=(vv[0].strip('"')+"\t").encode()
            for H,y in zip(c,vv[1:]): H.update(prefix+y.strip('"').encode()+b"\n")
            rows+=1
        X=dict(zip(keys,[x.hexdigest() for x in c]))
    outcome={}
    for key,mm in zip(keys,zip(*meta)):
        ts={float(m.group(1)) for line in mm for m in re.finditer(r"\b(?:overall survival|os)\s+(?:months|time)\s*:\s*([0-9]+(?:\.[0-9]+)?)\b",line,re.I)}
        ev={0 if m.group(1).lower() in ("alive","0") else 1 for line in mm
            for m in re.finditer(r"\b(?:overall survival|os)\s+(?:event|status)(?:\s*\([^()]*\))?\s*:\s*(alive|DOD or DOC|dead|1|0)\b",line,re.I)}
        if len(ts)==1 and len(ev)==1 and next(iter(ts))>0:
            outcome[key]=(next(iter(ts)),next(iter(ev)))
    return {"keys":set(keys),"hash":X,"os":outcome,"probe_rows":rows}

def reml(a):
    a=[r for r in a if math.isfinite(r["SE"])]
    y=np.array([r["logHR"] for r in a]); v=np.array([r["SE"]**2 for r in a])
    def remlobj(tau):
        d=v+tau; w=1/d
        return float(np.log(d).sum()+np.log(w.sum())+np.dot(w,(y-np.average(y,weights=w))**2))
    t=float(minimize_scalar(remlobj,bounds=(1e-12,5),method="bounded",options={"xatol":1e-13}).x)
    w=1/(v+t); g=np.average(y,weights=w); s=np.sqrt(1/w.sum())
    return {"non_zero_rows":len(a),"tau_2":t,"HR":float(np.exp(g)),"wald_CI":np.exp([g-1.95996398454*s,g+1.95996398454*s]).tolist()}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path)
    a=p.parse_args()
    with ThreadPoolExecutor(max_workers=4) as ex:
        b=dict(zip(SOURCE_INFO,ex.map(lambda k:read(k,a.source_dir),SOURCE_INFO)))
    fixtures=Path(__file__).with_name("forest-s30.tsv")
    with fixtures.open() as fin:
        F=[{k:(v if k=="dataset" else float(v)) for k,v in r.items()} for r in csv.DictReader(fin,delimiter="\t")]
    assert len(F)==31
    text=" ".join("".join(ET.fromstring(b["article.xml"]).find(".//sec[title='Case study: meta-analysis']").itertext()).split())
    assert "containing 6,992 patients" in text
    ss=ZipFile(BytesIO(b["supp.zip"]))
    S=tabledoc(ss.read("Table S2-done.docx"))
    S={k[2]:int(k[4].replace(",","")) for k in S[1:] if k[0].isdigit()}
    alias={"Veer_2002":"NKI","Korkola_2007":"UCSF"}
    assert sum(S[alias.get(fr["dataset"],fr["dataset"])] for fr in F)==6992
    fby={x["dataset"].replace("_GPL","-GPL"):x["weight_percent"] for x in F}
    A={k:metadata(b[k+".gz"]) for k in GEO_HASH}
    assert sum(len(o["keys"]) for o in A.values())==780
    def census(keys):
        ctr=Counter(i for rr in keys for i in rr)
        return {"rows_under_all_study_platform_entries":sum(ctr.values()),"distinct_GSMs":len(ctr),
                "extra_rows_due_to_repeat_GSMs":sum(ctr.values())-len(ctr),
                "GSMs_with_repetitions":sum(y>1 for y in ctr.values()),
                "multiplicity":dict(sorted(Counter(ctr.values()).items()))}
    ct=census(x["keys"] for x in A.values())
    assert (ct["distinct_GSMs"],ct["extra_rows_due_to_repeat_GSMs"])==(437,343)
    groups={}
    pairs=[]
    for k,x in A.items():
        assert S[k.replace("-GPL","_GPL")]==len(x["keys"])
        groups[k]={"GEO_raw_and_published_S2":len(x["keys"]),"positive_OS_time_and_unambiguous_event":len(x["os"]),
                   "matrix_rows":x["probe_rows"],"forest_weight_percent_printed":fby[k]}
    for (k,x),(j,y) in combinations(A.items(),2):
        pq=x["keys"]&y["keys"]; oo=set(x["os"])&set(y["os"])
        vv={i for i in pq if x["hash"][i]==y["hash"][i]}
        uv={i for i in oo if x["os"][i]==y["os"][i]}
        pairs.append({"left":k,"right":j,"shared_samples_exact_GSM":len(pq),
                      "full_vector_sha256_identical":len(vv),
                      "same_positive_OS_time_and_event_under_explicit_GEO_labels":len(uv),
                      "both_positive_os_recognized":len(oo),
                      "both_positive_weight":min(fby[k],fby[j])>0,
                      "full_vector_and_OS_both_match":len(vv&uv)})
    raw_reml=reml(F)
    keep_largest={k.replace("-GPL","_GPL") for k in A if k.startswith("GSE18229")}
    flagged={k.replace("-GPL","_GPL") for k in A}
    remaining=[fr for fr in F if fr["dataset"] not in flagged]
    D={"sources":{k:{"url":u,"sha256":h} for k,(u,h) in SOURCE_INFO.items()},
       "S30_tif_sha256":sha256(ss.read("Figure S30.tif")).hexdigest(),
       "printed_meta_count_and_s2_counts":{"n":6992,"S2_count_for_each_forest_row":
             {fr["dataset"]:S[alias.get(fr["dataset"],fr["dataset"])] for fr in F},
             "probable_aliases_primary_papers":alias,"n_S2_first_29_names_exact":sum(S[fr["dataset"]] for fr in F if fr["dataset"] not in alias)},
       "raw_eight_dataset_census":ct,
       "public_OS_complete_eight_dataset_census":census(x["os"] for x in A.values()),
       "raw_and_os_complete_positive_weight_seven": {
           "raw":census(x["keys"] for k,x in A.items() if fby[k]>0),
           "os":census(x["os"] for k,x in A.items() if fby[k]>0)},
       "named_set_counts":groups,"pair_all_28":pairs,
       "positive_weight_subtotal_as_printed_for_implicated_eight":round(sum(fby[k] for k in A),2),
       "forest_restricted_max_likelihood_sensitivity_no_cluster_covariance_estimated":{
           "recompute_full_using_printed_coefficients":raw_reml,
           "retain_only_two_GSE18229_rows_among_eight":reml(remaining+[fr for fr in F if fr["dataset"] in keep_largest]),
           "omit_all_eight":reml(remaining)}}
    print(json.dumps(D,indent=2,ensure_ascii=False,sort_keys=True,allow_nan=False))
if __name__=="__main__":main()
