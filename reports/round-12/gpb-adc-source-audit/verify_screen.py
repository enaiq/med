#!/usr/bin/env python3
"""Frozen supplemental accession and same-platform rank screen for the ADC paper."""
import argparse, collections, concurrent.futures, csv, gzip, io, itertools, json, re
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
from verify_overlap import official_s1,gee,input_file
VALIDATION=["GSE11969","GSE3141","GSE2088","GSE72094"]
K=4096
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cache-dir",type=Path)
    cache=ap.parse_args().cache_dir
    def source(x):
        ids=[]; platform=""; data=False; probes={}
        url=gee(x,"matrix")
        with input_file(url,cache/f"{x}-mat.gz" if cache else None) as f:
            txt=io.TextIOWrapper(gzip.GzipFile(fileobj=f),errors="replace")
            for ln in txt:
                if ln.startswith("!Sample_geo_accession"):
                    ids=next(csv.reader([ln],delimiter="\t"))[1:]
                elif ln.startswith("!Series_platform_id"):
                    platform=next(csv.reader([ln],delimiter="\t"))[1]
                elif ln.startswith("!series_matrix_table_begin"):
                    data=(platform=="GPL570")
                    if not data:break
                elif ln.startswith("!series_matrix_table_end"):break
                elif data:
                    k=ln.split("\t",1)[0].strip('"')
                    if re.fullmatch(r"\d+(?:_[a-z])?_at",k):
                        probes[k]=ln
                        if len(probes)>=K:break
        assert len(set(ids))==len(ids)
        return x,(platform,ids,probes)
    training=official_s1(cache)
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        s=dict(pool.map(source,list(training)+VALIDATION))
    assert all(len(s[id][1])==count for id,count in training.items())
    keys=sorted(set.intersection(*(set(v[2]) for v in s.values() if v[0]=="GPL570")))
    arr={id:np.array([np.fromstring(probes[k].partition("\t")[-1],sep="\t") for k in keys]).T
          for id,(platform,ss,probes) in s.items() if platform=="GPL570"}
    assert all(np.isfinite(a).all() and a.shape==(len(s[id][1]),len(keys)) for id,a in arr.items())
    R={}
    for id,a in arr.items():
        z=rankdata(a,axis=1)
        z-=z.mean(axis=1,keepdims=True)
        R[id]=z/np.linalg.norm(z,axis=1,keepdims=True)
    inter={}
    for a,b in itertools.combinations(R,2):
        v=R[a]@R[b].T
        inter[(a,b)]={"maximum_rank_correlation":float(v.max()),"pairs_above_0_98":int((v>.98).sum()),
                      "pair_count":v.size}
    n0=sum(training.values());n1=sum(len(s[v][1]) for v in VALIDATION)
    exact=sum(len(set(s[t][1])&set(s[v][1])) for t in training for v in VALIDATION)
    same=sum(j["pair_count"] for key,j in inter.items() if "GSE3141" in key)
    report={"doi":"10.1016/j.gpb.2019.02.003","platform_probe_rule":"First 4096 non-control Affymetrix probe IDs in each same-platform GEO matrix, intersection; Spearman within each sample pair.",
      "number_of_common_probe_rows":len(keys),"published_training_matrix_columns":n0,
      "full_downloaded_validation_matrix_columns":n1,"cross_train_validation_possible_GSM_pairs":n0*n1,
      "matched_training_validation_GEO_sample_accession_numbers":exact,
      "same_platform_training_Duke_pair_count":same,
      "highest_same_platform_training_Duke_rank_correlation":max(j["maximum_rank_correlation"] for key,j in inter.items() if "GSE3141" in key),
      "higher_two_series_training_find":inter[("GSE28571","GSE37745")],
      "next_highest_cross_series_training_rank_correlation":max(j["maximum_rank_correlation"] for key,j in inter.items() if "GSE3141" not in key and key!=("GSE28571","GSE37745")),
      "source_matrices":{id:{"url":gee(id,"matrix"),"platform":pl,"downloaded_sample_columns":len(ids)} for id,(pl,ids,_) in s.items()}}
    print(json.dumps(report,indent=2))
if __name__=="__main__":main()
