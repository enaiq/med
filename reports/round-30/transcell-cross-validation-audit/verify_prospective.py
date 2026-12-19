"""A gene-only reference for the statement in TransCell Fig. 6A.

Read line IDs for joins, only emit counts and quantiles. The reference vector is
formed from older public outcomes, with no expression or identity-dependent
input from evaluated lines. This checks an explicitly reconstructed cohort,
not the unknown author cohort membership.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET
import csv, io, json, re, shutil
import urllib.request

import numpy as np
import pandas as pd
from scipy.stats import rankdata

SRC = json.loads(Path(__file__).with_name("prospective-sources.json").read_text())


def hash_file(p):
    h=sha256()
    with p.open("rb") as f:
        while buf:=f.read(1024*1024):
            h.update(buf)
    return h.hexdigest()


def get_sources(args):
    out={}
    for name,meta in SRC["frozen"].items():
        if args.fetch:
            dest=args.source_dir/name
            if not dest.exists():
                part=dest.with_suffix(dest.suffix+".part")
                with urllib.request.urlopen(urllib.request.Request(meta["url"],headers={"User-Agent":"published-statistics-audit/1.0"}),timeout=120) as f, part.open("wb") as tmp:
                    shutil.copyfileobj(f,tmp,length=1024*1024)
                part.replace(dest)
        else:
            candidates=[args.source_dir/meta["local_path"],args.source_dir/name]
            dest=next(x for x in candidates if x.is_file())
        if hash_file(dest)!=meta["sha256"]:
            raise ValueError(f"Frozen source changed: {name}")
        out[name]=dest
    return out


def expression_index(p):
    idfmt=re.compile(r"ACH-\d+")
    ids=set()
    with p.open() as f:
        d=len(next(csv.reader([f.readline()]))) - 1
        for line in f:
            if not line.strip(): continue
            one=line.split(",",1)[0].strip('"')
            assert idfmt.fullmatch(one) and one not in ids
            ids.add(one)
    return ids,d


def effect_table(p,wanted):
    with p.open() as f:
        v=next(csv.reader(f))
    normalized={h:re.sub(r" \(\d+\)$","",h) for h in v[1:]}
    grab={c for c,n in normalized.items() if n in wanted}
    assert {normalized[c] for c in grab}==wanted and len(grab)==len(wanted)
    d=pd.read_csv(p,usecols=[0] + [i for i,c in enumerate(v) if c in grab])
    t=d.set_index(d.columns[0]).rename(columns=normalized)
    assert len(set(t.index))==len(t) and len(set(t.columns))==len(t.columns)
    return t.reindex(columns=sorted(wanted)),len(v)-1


def row_spearman(d,b):
    c=np.asarray(d,dtype=float); b=rankdata(np.asarray(b)); b=b-b.mean()
    x=rankdata(c,axis=1,nan_policy="propagate")
    x=x-np.mean(x,axis=1,keepdims=True)
    norm=np.linalg.norm(b)*np.sqrt((x*x).sum(axis=1))
    return np.sum(x*b,axis=1)/norm


def summary(r):
    n=len(r)
    v=r[np.isfinite(r)]
    return {"eligible_rows":n,"finite_rho":len(v),"rho_gt_0p7":int(sum(v>.7)),
            "quantiles_0_25_50_75_100":[round(float(f),10) for f in
                                      np.quantile(v,[0,.25,.50,.75,1])]}


def main():
    p=ArgumentParser()
    p.add_argument("--source-dir",type=Path,required=True)
    p.add_argument("--fetch",action="store_true",help="Save the official frozen files in source-dir.")
    args=p.parse_args()
    if args.fetch:args.source_dir.mkdir(parents=True,exist_ok=True)
    F=get_sources(args)
    out=pd.read_csv(F["published_gene_scores.csv"]).iloc[:,0].to_list()
    spec=pd.read_csv(F["published_gene_names.csv"])["gscore_name"].to_list()
    assert len(spec)==len(set(spec))==len(out)==len(set(out))==2000
    assert set(spec)==set(out) and spec!=out and all(s.startswith("gene_effect_") for s in spec)
    genes={g.removeprefix("gene_effect_") for g in spec}
    e19,de19=expression_index(F["19q3_CCLE_expression.csv"])
    e20,de20=expression_index(F["20q1_CCLE_expression.csv"])
    t19,dg19=effect_table(F["19q3_Achilles_gene_effect.csv"],genes)
    t20,dg20=effect_table(F["20q1_Achilles_gene_effect.csv"],genes)
    g19,g20=set(t19.index),set(t20.index)
    b19,b20=e19&g19,e20&g20
    pnew=b20-b19; new_rna=b20-e19; new_both=b20-(e19|g19)
    t=t20.loc[sorted(new_both)]
    # Count rows explicitly and use all 2,000 published endpoints; no mean imputation.
    complete=t.dropna(axis=0,how="any")
    assert len(complete)==36
    baseline=t19.loc[sorted(b19)]
    generic_mean=baseline.mean(axis=0)
    generic_median=baseline.median(axis=0)
    neg=np.random.RandomState(4819).permutation(generic_mean)
    # Check the source prose and retain a manually transcribed histogram fixture.
    xml=ET.parse(F["article.xml"])
    sec=next(x for x in xml.getroot().iter("sec") if
             x.findtext("title")=="Model evaluation using external and prospective datasets")
    d=" ".join("".join(sec.itertext()).split())
    assert "36 new cell lines" in d and "> 0.7" in d and "2000 genes" in d and "over 70%" in d
    fig=[1,3,6,6,11,8,1]
    assert sum(fig)==36
    # Closed-form construction check: row rank identical to baseline must give rho=1.
    toy=np.arange(6,dtype=float)
    assert abs(row_spearman(toy[None,:],toy)[0]-1)<1e-14
    result={"published_figure6a":{
                "bar_edges_manually_read":[.55,.60,.65,.70,.75,.80,.85,.90],
                "bar_counts":fig, "last_four_bars_count":sum(fig[3:]),
                "median_bin":[.75,.80],"article_count":36},
            "public_release_counts":{
                "RNA_19Q3_rows_columns":[len(e19),de19],"RNA_20Q1_rows_columns":[len(e20),de20],
                "gene_effect_19Q3_rows_columns":[len(g19),dg19],
                "gene_effect_20Q1_rows_columns":[len(g20),dg20],
                "older_paired":len(b19),"later_paired":len(b20),"later_paired_missing_old_pair":len(pnew),
                "later_paired_missing_old_RNA":len(new_rna),
                "later_paired_missing_both_old_modalities":len(new_both),
                "later_paired_missing_both_old_modalities_and_complete_2000":len(complete),
                "incomplete_rows_all_selected_targets_missing":int(t.isna().all(axis=1).sum()),
                "fixed_gene_targets_archived_and_mapped":len(genes)},
            "predefined_new_both_complete_n36":{
                "older_gene_means":summary(row_spearman(complete,generic_mean)),
                "older_gene_medians":summary(row_spearman(complete,generic_median)),
                "same_means_gene_alignment_shuffled_seed_4819":summary(row_spearman(complete,neg))},
            "scope_sensitivity_generic_mean":{"all_later_paired_missing_old_pair":
                                             summary(row_spearman(t20.loc[sorted(pnew)],generic_mean)),
                                             "all_later_paired_missing_old_RNA":
                                             summary(row_spearman(t20.loc[sorted(new_rna)],generic_mean))}}
    print(json.dumps(result,indent=2,sort_keys=True))


if __name__=="__main__":
    main()
