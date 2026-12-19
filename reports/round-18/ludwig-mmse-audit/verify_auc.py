#!/usr/bin/env python3
"""Independent LightGBM 2.1.0 replay; reports summary AUCs, never row-level data."""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import urllib.request

os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import lightgbm as lgb
import numpy as np
import openpyxl
import pandas as pd
from scipy.stats import rankdata, spearmanr

from verify_mmse import BASE, fetch, table_s1

SPLIT = {
    "url":"https://raw.githubusercontent.com/scikit-learn/scikit-learn/0.19.1/sklearn/model_selection/_split.py",
    "sha256":"5b60ca7ae0585d745ab839ef5f30aa505c64c99aa6fcb89cc42711a3c60eb640",
}
WHEEL = {
    "url":"https://files.pythonhosted.org/packages/83/30/6d227b1178db3772c3b3df38e7eb3c52c4765bddcb7311d1190963ee0f14/lightgbm-2.1.0-py2.py3-none-manylinux1_x86_64.whl",
    "sha256":"b2f14ac8fc908428ccdef6c9462f8b3620c06d3133d49b6e913e87d103d551c9",
    "native_lib_sha256":"960611697f42dfcb81d167270fd09c5ca9d1f9b9202cc63ee3e56266acc8b576",
}
IMP = {
    "url":BASE+"mmc4.xlsx",
    "sha256":"f84ca30c299f86fa72e12c34151a0255aa39a95d1c93c518137958f31bfcc325",
}


def read_url(url,sha256):
    with urllib.request.urlopen(url,timeout=25) as f:
        b=f.read()
    assert hashlib.sha256(b).hexdigest()==sha256
    return b


def folds(y,s):
    # old _make_test_folds creates KFold with the same integer seed for each class
    n_folds=10
    f=np.empty(len(y),dtype=int)
    for label in np.unique(y):
        idx=np.flatnonzero(y==label)
        seq=np.random.RandomState(s).permutation(len(idx))
        ns=np.repeat(len(idx)//n_folds,n_folds)
        ns[:len(idx)%n_folds]+=1
        j=0
        for k,n in enumerate(ns):
            f[idx[seq[j:j+n]]]=k
            j+=n
        assert j==len(idx)
    return f


def auc(real,scores):
    real=np.asarray(real,dtype=bool)
    n=int(real.sum()); m=len(real)-n
    return float((rankdata(scores)[real].sum()-n*(n+1)/2)/(n*m))


def fit_predict(m,y,tr,te,n,l):
    args=dict(objective="binary",num_leaves=n,learning_rate=l,verbosity=-1,num_threads=1)
    b=lgb.train(args,lgb.Dataset(m[tr],label=y[tr]),num_boost_round=100)
    score=b.predict(m[te]);gain=b.feature_importance("gain")
    return score,gain/gain.sum() if gain.sum()>0 else gain


def dissect_auc(y,scores,site):
    cases=scores[y==1]; ctrs=scores[y==0]
    pos_site=site[y==1]; neg_site=site[y==0]
    a=cases[:,None]; b=ctrs[None,:]
    cmp=(a>b).astype(float)+.5*(a==b)
    mask=pos_site[:,None]==neg_site[None,:]
    assert abs(cmp.mean()-auc(y,scores))<1e-12
    return [int(mask.sum()),float(cmp[mask].sum()),int((~mask).sum()),float(cmp[~mask].sum())]


def audit(d,source_gains):
    raw=d.iloc[:,5:].apply(pd.to_numeric,errors="coerce")
    center=raw.sub(raw.mean(axis=1),axis=0)
    full=(d.Biogroup=="AD").to_numpy().astype(int)
    cases={}
    for j,(label,L,R,P) in enumerate([("all_controls",30,.1,.835),("healthy_controls",9,.05,.876)]):
        sel=np.ones(len(d),dtype=bool) if j==0 else d.Biogroup.isin(["AD","HC"]).to_numpy()
        y=full[sel]; G=d.Cohort.to_numpy()[sel]
        site_prior=np.array([y[G==g].mean() for g in G])
        gains=np.array([source_gains[k][j] for k in raw])
        rows={}
        for feature_type,z in [
            ("delta_cq_S1",raw),
            ("row_mean_centered_delta_cq",center),
            ("two_pow_delta_cq",np.exp2(raw)),
            ("two_pow_row_mean_centered_delta_cq",np.exp2(center)),
            ("missingness_only_21_flags",raw.isna().astype(float)),
        ]:
            z=z.to_numpy()[sel]
            vals,im,pairs=[],[],[]
            for seed in range(5):
                f=folds(y,seed)
                for fold in range(10):
                    s,q=fit_predict(z,y,f!=fold,f==fold,L,R)
                    vals.append(auc(y[f==fold],s))
                    im.append(q)
                    pairs.append(dissect_auc(y[f==fold],s,G[f==fold]))
            w=np.array(pairs).sum(axis=0)
            holdout={}
            for x in ["GER","USA"]:
                s,_=fit_predict(z,y,G==x,G!=x,L,R)
                holdout[x]={"test_country":"USA" if x=="GER" else "GER",
                            "test_n":int((G!=x).sum()),"auc":auc(y[G!=x],s)}
            rows[feature_type]={
                "mixed_5x10_mean_auc":float(np.mean(vals)),
                "mixed_5x10_sd_auc":float(np.std(vals,ddof=1)),
                "mean_auc_minus_published":float(np.mean(vals)-P),
                "fifty_auc_values":vals,
                "auc_decomposition_all_fold_pairs": {
                    "within_country_n_pairs":int(w[0]),"within_country_auc_weighted_by_pair_count":float(w[1]/w[0]),
                    "between_country_n_pairs":int(w[2]),"between_country_auc_weighted_by_pair_count":float(w[3]/w[2]),
                },
                "feature_gain_rank_spearman_with_published_table_s3":float(spearmanr(np.mean(im,axis=0),gains).statistic),
                "held_out_country_by_training_country":holdout,
            }
        cases[label]={"n":len(y),"AD":int(y.sum()),"published_auc":P,
                      "country_label_only_using_aggregate_prevalence_descriptive_auc":auc(y,site_prior),
                      "replay":rows}
    return cases


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path)
    args=p.parse_args()
    assert lgb.__version__=="2.1.0"
    assert hashlib.sha256(Path(lgb.basic._LIB._name).read_bytes()).hexdigest()==WHEEL["native_lib_sha256"]
    if args.source_dir:
        b=(args.source_dir/"sklearn-0191-split.py").read_bytes()
        assert hashlib.sha256(b).hexdigest()==SPLIT["sha256"]
        i=(args.source_dir/"mmc4.xlsx").read_bytes()
        assert hashlib.sha256(i).hexdigest()==IMP["sha256"]
    else:
        b=read_url(**SPLIT)
        i=read_url(**IMP)
    assert b"random_state=rng).split(np.zeros(max(count, self.n_splits)))" in b
    assert b"check_random_state(self.random_state).shuffle(indices)" in b
    result = audit(table_s1(fetch("mmc2.xls",args.source_dir)),
                   {z[0]:z[1:] for z in list(openpyxl.load_workbook(io.BytesIO(i),data_only=True).active.values)[3:]})
    print(json.dumps({
        "lightgbm_release":WHEEL,
        "archived_split_source":SPLIT,
        "published_feature_importance_source":IMP,
        "specified_model_arguments_realized": {
            "binary_objective":True,"num_boosting_iterations":100,"seed_0_to_4_labels_fold_shuffled":True,
            "fold_partition_uses_order_in_S1":True,"remaining_training_args":"LightGBM 2.1.0 defaults",
        },
        "AUC":result
    },indent=2,allow_nan=False))


if __name__=="__main__":
    main()
