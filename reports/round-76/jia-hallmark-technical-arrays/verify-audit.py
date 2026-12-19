#!/usr/bin/env python3
"""Sample-level validation scores are read from authors' public S3; only aggregates printed."""
import argparse,csv,hashlib,gzip,io,json,math,re,zipfile
from collections import Counter
from pathlib import Path
from statistics import mean,variance
from urllib.request import Request,urlopen

SRC={
 "GSE7803.gz":("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE7nnn/GSE7803/matrix/GSE7803_series_matrix.txt.gz",
               "fc4e59f5f7f9fe48d15c89f81d88a562e986d7d15d76ee2919eb64fbb71b5282",6_000_000),
 "GSE7803-readme.txt":("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE7nnn/GSE7803/suppl/GSE7803_Readme.txt",
                      "4ee73b8395ed5601ba04303e2ac911d3996d028b6ba47b737ca489bf6d226544",30_000),
 "jia-s003":("https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0356465.s003&type=supplementary",
              "b613a353580614a849d0088450d505be4dac952b44c07111d64f9ccfc2404e4e",400_000)}
def open_source(f,root):
    u,d,cap=SRC[f]
    if root: b=(root/f).read_bytes()
    else:
        with urlopen(Request(u,headers={"User-Agent":"Mozilla/5.0"}),timeout=25) as v:b=v.read(cap+1)
    assert len(b)<=cap and hashlib.sha256(b).hexdigest()==d
    return b
def out_stats(r,threshold):
    pos=[p for p,c,_,_ in r if c];neg=[p for p,c,_,_ in r if not c]
    n,m=len(pos),len(neg)
    mat=[[.5*(p==q)+(p>q) for q in neg] for p in pos]
    a=mean(map(mean,mat))
    se=math.sqrt(variance([mean(x) for x in mat])/n
                 +variance([mean(x) for x in zip(*mat)])/m)
    tp=sum(p>=threshold for p in pos); fp=sum(p>=threshold for p in neg)
    return {"case":n,"HSIL":m,"case_control_pairs":n*m,
            "pairwise_wins_plus_half_ties":sum(map(sum,mat)),
            "AUC":a,"deLong_normal_95CI":[max(0.,a-1.959963984540054*se),min(1.,a+1.959963984540054*se)],
            "TP":tp,"TN":m-fp,"FP":fp,"FN":n-tp,
            "sensitivity":tp/n,"specificity":(m-fp)/m,"accuracy":(m-fp+tp)/(n+m)}
def compute(geo,zbytes):
    keys={"!Sample_geo_accession","!Sample_title","!Sample_characteristics_ch1"}
    m={}
    for l in gzip.decompress(geo).decode().splitlines():
        if l.startswith("!series_matrix_table_begin"):break
        k,_,rem=l.partition("\t")
        if k in keys:
            assert k not in m
            m[k]=next(csv.reader([rem],delimiter="\t"))
    index=dict(zip(m["!Sample_geo_accession"],zip(m["!Sample_title"],m["!Sample_characteristics_ch1"])))
    cfg=Counter(v[1] for v in index.values())
    pred=[]
    with zipfile.ZipFile(io.BytesIO(zbytes)) as z:
        def tab(f):
            return list(csv.DictReader(z.read("minimal_analytic_data/"+f+".csv").decode().splitlines()))
        row=tab("GSE7803_threshold_metrics")[0]
        th=float(row["threshold"])
        meta={v["sample"]:v["outcome"] for v in tab("GSE7803_metadata_analytic")}
        assert len(meta)==31
        for a in tab("GSE7803_predictions"):
            ident=a["sample"]
            name,cls=index[ident]
            p=float(a["predicted_probability"]); label=int(a["true_binary"])
            assert (p>=th)==bool(int(a["predicted_class"]))
            assert int(meta[ident])==label
            pred.append((p,label,name,cls))
        full=out_stats(pred,th)
        assert abs(full["AUC"]-float(row["AUC"]))<1e-13
        assert abs(full["deLong_normal_95CI"][0]-float(row["CI_low"]))<1e-12
        kept=[x for x in pred if x[3]!="Test Sample"]
        extra=[x for x in pred if x[3]=="Test Sample"]
        collapsed={}
        primary_keys=set()
        for p,l,t,cls in kept:
            if cls=="frank carcinoma":
                primary_keys.add(t.split("__")[-1].removesuffix("-3"))
        for p,l,t,cls in extra:
            k=t.removeprefix("Test Sample ")
            k=re.sub(r"-(1-Stand|2-100ng)$|_15ng$","",k)
            assert k in primary_keys
            collapsed[k]=collapsed.get(k,0)+1
        assert len(extra)==3 and len(collapsed)==2 and sum(x[1] for x in extra)==3
    return {"source_record_metadata_groups":dict(cfg),
            "published_threshold":th,"full_author_S3":full,
            "fixed_scores_and_threshold_after_dropping_technical_assays":out_stats(kept,th),
            "technical_assays_scored_as_invasive":len(extra),
            "technical_assays_number_predicted_positive":sum(x[0]>=th for x in extra),
            "primary_biopsy_title_groups_with_technical_assays":len(collapsed),
            "extra_assays_per_primary_group_sorted":sorted(collapsed.values())}

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir",type=Path)
    a=p.parse_args()
    notes=open_source("GSE7803-readme.txt",a.source_dir).decode("ascii").lower()
    assert "first 3 arrays are special experiments" in notes
    assert "the same tumor as was used for" in notes and "this same rna sample" in notes
    print(json.dumps(compute(open_source("GSE7803.gz",a.source_dir),open_source("jia-s003",a.source_dir)),
                     sort_keys=True,indent=2))
