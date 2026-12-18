#!/usr/bin/env python3
"""Reconstruct GEO accession overlap and compare complete deposited expression vectors.
Run: python verify_geo_overlap.py [--directory /path/to/downloads]
Pure Python 3. Files are fetched in memory if no directory is supplied. Only aggregates are printed.
"""
import argparse, collections, csv, gzip, hashlib, io, itertools, json, pathlib, urllib.request
from concurrent.futures import ThreadPoolExecutor

NAMES = ("GSE17538-GPL570", "GSE17536", "GSE17537")
URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE17nnn/{series}/matrix/{name}_series_matrix.txt.gz"
EVENT = "dfs_event (disease free survival; cancer recurrence)"
def url(name):
    return URL.format(series=name.split("-")[0], name=name)
def read(name, directory):
    if directory:
        source=(pathlib.Path(directory)/(name+"_series_matrix.txt.gz")).read_bytes()
    else:
        with urllib.request.urlopen(url(name),timeout=180) as f: source=f.read()
    h=hashlib.sha256; ids=[]; characteristics=[]; in_table=False; probes=h(); probe_ids=set(); samples={}
    with gzip.open(io.BytesIO(source),"rb") as f:
        for raw in f:
            ln=raw.rstrip(b"\r\n")
            if not ln: continue
            if ln==b"!series_matrix_table_begin":
                in_table=True
            elif ln==b"!series_matrix_table_end": break
            elif not in_table:
                if ln.startswith((b"!Sample_geo_accession\t",b"!Sample_characteristics_ch1\t",b"!Sample_organism_ch1\t",b"!Sample_platform_id\t")):
                    xs=next(csv.reader([ln.decode()],delimiter="\t"))
                    if xs[0]=="!Sample_geo_accession": ids=xs[1:]
                    elif xs[0]=="!Sample_characteristics_ch1": characteristics.append(xs[1:])
                    elif xs[0]=="!Sample_platform_id": assert set(xs[1:])=={"GPL570"}
                    else: assert set(xs[1:])=={"Homo sapiens"}
            else:
                cols=ln.split(b"\t")
                if cols[0].strip(b'"')==b"ID_REF":
                    assert [v.strip(b'"').decode() for v in cols[1:]]==ids
                    assert len(ids)==len(set(ids))
                    samples={k:h() for k in ids}; hs=list(samples.values()); continue
                assert len(cols)==len(ids)+1
                probe=cols[0].strip(b'"'); assert probe not in probe_ids
                probes.update(probe+b"\n"); probe_ids.add(probe)
                for digest,token in zip(hs,cols[1:]):
                    digest.update(token+b"\n")
    assert samples and len(probe_ids)>50000
    meta={}
    for j,accession in enumerate(ids):
        z={}
        for c in characteristics:
            key,sep,value=c[j].partition(":")
            if sep: z[key]=value.strip()
        meta[accession]=z
    return {"source_sha256":h(source).hexdigest(),"bytes":len(source),"probes":len(probe_ids),"probe_order_sha256":probes.hexdigest(),"metadata":meta,"vectors":{k:v.hexdigest() for k,v in samples.items()}}
def complete(meta,positive=False):
    out={}
    for k,v in meta.items():
        if v.get("ajcc_stage") not in ("1","2","3","4") or v.get(EVENT) not in ("recurrence","no recurrence"):continue
        try: t=float(v["dfs_time"])
        except (KeyError,ValueError):continue
        if t>=0 and (not positive or t>0):out[k]=v
    return out
def counts(data):
    rows=list(data.values())
    return {"n":len(rows),"by_stage_I_to_IV":[sum(x["ajcc_stage"]==str(s) for x in rows) for s in range(1,5)],"recurrence_yes":sum(x[EVENT]=="recurrence" for x in rows),"male":sum(x["gender"]=="male" for x in rows),"age_lt65":sum(float(x["age"])<65 for x in rows)}
def main(directory):
    with ThreadPoolExecutor(3) as pool:
        m=dict(zip(NAMES,pool.map(lambda n:read(n,directory),NAMES)))
    p,c,v=(m[n] for n in NAMES); P,C,V=(set(x["metadata"]) for x in [p,c,v])
    def matches(a,b):
        shared=set(a["vectors"])&set(b["vectors"])
        assert a["probe_order_sha256"]==b["probe_order_sha256"]
        byhash_a=collections.Counter(a["vectors"].values()); byhash_b=collections.Counter(b["vectors"].values())
        return {"shared_accessions":len(shared),"same_accession_equal_clinical_fields":sum(a["metadata"][s]==b["metadata"][s] for s in shared),"same_accession_equal_all_values":sum(a["vectors"][s]==b["vectors"][s] for s in shared),"all_cross_pairs":len(a["vectors"])*len(b["vectors"]),"all_cross_pairs_equal_by_vector":sum(n*byhash_b[h] for h,n in byhash_a.items())}
    z={n:complete(m[n]["metadata"],True) for n in NAMES}
    baseline={n:complete(m[n]["metadata"]) for n in NAMES}
    # Table 1: each stage's 93-person training count, before knowing random split.
    training=[14,33,38,8]
    cand_counts=counts(baseline[NAMES[2]])["by_stage_I_to_IV"]
    bound_stage=sum(max(0,t-f) for t,f in zip(training,cand_counts))
    candidates=set(z[NAMES[0]]);validation=set(z[NAMES[1]])
    assert candidates==validation|set(z[NAMES[2]]) and not(validation&set(z[NAMES[2]]))
    all_human=p["metadata"]
    extreme={n:{s:collections.Counter(x[EVENT] for x in bs.values() if x['ajcc_stage']==s) for s in ['4']} for n,bs in baseline.items()}
    # Pair-selection arithmetic controls for the stage bound: non-Moffitt available by stage
    # and identities of clinical rows vs numeric vectors are assessed independently.
    print(json.dumps({"source":{n:{"url":url(n),**{k:m[n][k] for k in ("source_sha256","bytes","probes","probe_order_sha256")},"human_assays":len(m[n]["metadata"])} for n in NAMES},"comparisons":{"17538_vs_17536":matches(p,c),"17538_vs_17537":matches(p,v),"17536_vs_17537":matches(c,v)},"remaining_parent_rows":len(P-(C|V)),"remaining_adenoma":sum('adenoma type' in all_human[s] for s in P-(C|V)),"eligible_nonnegative_DFS":{n:counts(d) for n,d in baseline.items()},"eligible_positive_DFS":{n:counts(d) for n,d in z.items()},"positive_DFS_intersection_of_187_and_145":len(candidates&validation),"positive_DFS_union_of_187_and_145":len(candidates|validation),"minimum_training_overlap_within_reconstruction":max(0,93-len(candidates-validation)),"complete_DFS_stratified_lower_bound_training":bound_stage,"unfiltered_stage4_events":extreme},indent=2,ensure_ascii=False))
if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("--directory");main(parser.parse_args().directory)
