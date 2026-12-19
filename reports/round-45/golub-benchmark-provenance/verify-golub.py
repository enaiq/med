#!/usr/bin/env python3
"""Trace public Golub matrix variants and audit the documented supervised-filter order."""
import argparse
import collections
import csv
import hashlib
import io
import json
import math
import re
from zipfile import ZipFile

import numpy as np
from scipy.io import loadmat
from sklearn.cluster import KMeans
from sklearn.svm import SVC
from scipy.stats import beta

parser=argparse.ArgumentParser()
parser.add_argument("golub_original_zip")
parser.add_argument("asu_allaml_mat")
parser.add_argument("szu_leukemia_archive")
parser.add_argument("gems_leukemia1_mat")
parser.add_argument("gems_leukemia2_mat")
parser.add_argument("--runs", type=int, default=200)
args=parser.parse_args()

def sha(raw):
    return {"bytes": len(raw),"sha256":hashlib.sha256(raw).hexdigest()}

def zmember(z, suffix):
    name=[p for p in z.namelist() if p.endswith(suffix)]
    assert len(name)==1, name
    return z.read(name[0])

z=ZipFile(args.golub_original_zip)
stable={}
def table(n):
    raw=zmember(z,n)
    stable[n]=sha(raw)
    ilist=list(csv.reader(io.StringIO(raw.decode("latin-1")),delimiter="\t"))
    header=ilist[0]
    cols=[j for j,col in enumerate(header) if j>1 and re.fullmatch(r"\d+",col.strip())]
    return np.array([int(header[j]) for j in cols]), [row[1] for row in ilist[1:] if row and len(row)>max(cols)], np.array([[int(row[j]) for j in cols] for row in ilist[1:] if row and len(row)>max(cols)],dtype=np.int32).T
train_ids, trg, tr=table("data_set_ALL_AML_train.txt")
test_ids, teg, te=table("data_set_ALL_AML_independent.txt")
assert trg==teg and (tr.shape,te.shape)==((38,7129),(34,7129))
ids=np.concatenate([train_ids,test_ids])
raw_x=np.vstack([tr,te])
sorter=np.argsort(ids)
ids=ids[sorter]
raw_x=raw_x[sorter]
train=np.isin(ids,train_ids)
test=np.isin(ids,test_ids)
assert len(set(ids))==72 and not np.any(train&test)
meta=zmember(z,"table_ALL_AML_samples.txt")
stable["table_ALL_AML_samples.txt"]=sha(meta)
cases={}
for line in meta.decode("latin-1").splitlines():
    match=re.match(r"^\s*(\d+)\s+(ALL|AML)\b",line)
    if match is None: continue
    idx,category=int(match[1]),match[2]
    if category=="ALL":
        subtype=re.search(r"\b([BT])-cell\b",line,re.I)
        assert subtype is not None, idx
        category=subtype[1].upper()+"-ALL"
    cases[idx]=category
assert set(cases)==set(ids)
groups=np.array([cases[int(idx)] for idx in ids])
binary=(groups=="AML").astype(int)
sv=open(args.asu_allaml_mat,"rb").read()
sd=loadmat(io.BytesIO(sv),squeeze_me=True)
asu_x, asu_y=sd["X"],sd["Y"]
sz=ZipFile(args.szu_leukemia_archive)
lv=zmember(sz,"/Leukemia1.mat")
ld=loadmat(io.BytesIO(lv),squeeze_me=True)
le_x,le_y=ld["X"],ld["Y"]
g1b=open(args.gems_leukemia1_mat,"rb").read()
g2b=open(args.gems_leukemia2_mat,"rb").read()
g1=loadmat(io.BytesIO(g1b),squeeze_me=True)["data"]
g2=loadmat(io.BytesIO(g2b),squeeze_me=True)["data"]
g1x,g1y=g1[:,1:],g1[:,0]

def normalized(x, ddof=0):
    x=np.asarray(x,dtype=float)
    sc=np.std(x, axis=0, ddof=ddof)
    a=np.zeros_like(x)
    np.divide(x-x.mean(axis=0),sc,out=a,where=sc>0)
    return a

def integer_probes(a,b):
    sa=np.sort(a,axis=0).astype("<f8").T.copy()
    sb=np.sort(b,axis=0).astype("<f8").T.copy()
    pos=collections.defaultdict(list)
    for i,g in enumerate(sa):
        pos[g.tobytes()].append(i)
    out=[]
    for j,g in enumerate(sb):
        p=pos.get(g.tobytes(),[])
        if len(p)==1: out.append((p[0],j))
    return np.asarray(out,dtype=int)

def map_exact_subset(raw, child, child_labels):
    match=integer_probes(raw,child)
    assert len(match)>100
    a=raw[:,match[:,0]]
    b=child[:,match[:,1]]
    hits=np.sum(a[:,None,:]==b[None,:,:],axis=2)
    rows=hits.argmax(axis=0)
    best=hits[rows,np.arange(b.shape[0])]
    raw_sorted_two=np.partition(hits,-2,axis=0)[-2,:]
    return {
        "shape": list(child.shape),
        "matched_order_independent_integer_probes":len(match),
        "all_entries_compared": int(a.size),
        "all_entries_equal_after_row_map":int(np.count_nonzero(a[rows,:]==b)),
        "parent_rows_matched_one_to_one":len(set(rows)),
        "best_probe_agreement_min_max":[int(best.min()),int(best.max())],
        "wrong_row_comparison_max":int(raw_sorted_two.max()),
        "parent_train_matches":int(train[rows].sum()),"parent_holdout_matches":int(test[rows].sum()),
        "label_crosstab":{str(k):dict(collections.Counter(groups[rows[child_labels==k]])) for k in np.unique(child_labels)}
    }

def map_normalized_full(raw, child, child_labels):
    variants=[("raw_feature_zscore_population",normalized(raw)),
              ("raw_feature_zscore_sample",normalized(raw,1)),
              ("clip_100_16000_log2_zscore_sample",normalized(np.log2(np.clip(raw,100,16000)),1))]
    scores=[]
    for name,zfit in variants:
        a=zfit-zfit.mean(axis=1,keepdims=True)
        b=child-child.mean(axis=1,keepdims=True)
        a=a/np.linalg.norm(a,axis=1,keepdims=True)
        b=b/np.linalg.norm(b,axis=1,keepdims=True)
        corr=a@b.T
        rows=corr.argmax(axis=0)
        best=corr[rows,np.arange(len(rows))]
        others=np.partition(corr,-2,axis=0)[-2,:]
        scores.append((float(best.mean()),-float(np.abs(zfit[rows,:]-child).mean()),name,rows,best,others))
    _,_,method,rows,best,others=max(scores,key=lambda v:(round(v[0],10),v[1]))
    rawz=next(a for name,a in variants if name==method)
    errors=np.abs(rawz[rows,:]-child)
    return {"shape":list(child.shape),"matching_model":method,
            "n_matched_parent_rows":len(set(rows)),
            "minimum_row_centered_correlation":round(float(best.min()),12),
            "maximum_nonmatch_row_centered_correlation":round(float(others.max()),12),
            "mean_abs_feature_residual":round(float(errors.mean()),12),
            "max_abs_feature_residual":round(float(errors.max()),10),
            "cells_within_1e_minus5":int((errors<1e-5).sum()),
            "parent_train_matches":int(train[rows].sum()),"parent_holdout_matches":int(test[rows].sum()),
            "label_crosstab":{str(k):dict(collections.Counter(groups[rows[child_labels==k]])) for k in np.unique(child_labels)}}

def round8(x): return round(float(x),8)

def partition_scope(ix, y, stat):
    x=raw_x[ix]
    y=y[ix]
    if stat=="Wilcoxon_eq2_eq3":
        # Journal's literal Eq.(2): X_j - X_i <= 0, ties included.
        a=x[y==0,:]
        b=x[y==1,:]
        u=(b[:,None,:]<=a[None,:,:]).sum(axis=(0,1))
        v=np.maximum(u,len(a)*len(b)-u).astype(float)
    elif stat=="Pearson_abs":
        x=x.astype(float)
        y=y.astype(float)
        x=x-x.mean(axis=0)
        y=y-y.mean()
        den=np.linalg.norm(x,axis=0)*np.linalg.norm(y)
        v=np.zeros_like(den)
        np.divide(np.abs(y@x),den,out=v,where=den>0)
    else:
        raise ValueError(stat)
    v[np.ptp(x,axis=0)==0]=-1.
    return np.lexsort((np.arange(len(v)),-v))[:700]

def scaler(rows):
    x=raw_x[rows].astype(float)
    mn=x.min(axis=0)
    span=np.ptp(x,axis=0)
    ret=np.zeros_like(raw_x,dtype=float)
    np.divide(raw_x-mn,span,out=ret,where=span>0)
    return ret

all_rows=np.ones_like(train,dtype=bool)
standard_train=scaler(train)
standard_all=scaler(all_rows)

def svm(x,y):
    return SVC(kernel="linear",C=20).fit(x,y)

def run_weight(feat, standard, K, runs):
    x_train=standard[train][:,feat]
    x_test=standard[test][:,feat]
    y_train=binary[train]
    y_test=binary[test]
    weight=np.abs(svm(x_train,y_train).coef_[0])
    predictions=[]
    selfoot=[]
    for seed in range(runs if K>1 else 1):
        membership=KMeans(n_clusters=K,n_init=1,init="k-means++",algorithm="lloyd",max_iter=300,
                          random_state=seed).fit_predict(x_train.T)
        picked=np.array([np.flatnonzero(membership==i)[np.argmax(weight[membership==i])] for i in range(K)])
        pred=svm(x_train[:,picked],y_train).predict(x_test[:,picked])
        predictions.append(int(np.sum(pred==y_test)))
        selfoot.append(tuple(sorted(int(g) for g in feat[picked])))
    return {
        "runs":len(predictions),
        "distinct_selected_gene_sets":len(set(selfoot)),
        "correct_histogram_out_of_34":dict(sorted(collections.Counter(predictions).items())),
        "seed_order_correct_counts":predictions,
        "mean_accuracy":round8(np.mean(predictions)/len(y_test)),
        "perfect_runs":sum(x==len(y_test) for x in predictions),
    }

def replay():
    ans={}
    for stat in ("Pearson_abs","Wilcoxon_eq2_eq3"):
        f0=partition_scope(all_rows,binary,stat)
        f1=partition_scope(train,binary,stat)
        common=len(set(f0)&set(f1))
        permuted=[]
        for k in range(10):
            yp=binary.copy()
            yp[test]=np.random.RandomState(k).permutation(yp[test])
            current=partition_scope(all_rows,yp,stat)
            permuted.append(len(set(current)&set(f0)))
        ans[stat]={
            "full_labeled_filter_vs_train_only_top700":common,
            "features_unique_on_each_side":700-common,
            "top10_common":len(set(f0[:10])&set(f1[:10])),
            "top50_common":len(set(f0[:50])&set(f1[:50])),
            "permute_only_fixed_test_labels_top700_retained":permuted,
            "train_only_replacement_only_test_labels_retained": [
                len(set(partition_scope(train,np.concatenate([binary[:38],np.random.RandomState(k).permutation(binary[38:])]),stat))&set(f1))
                for k in (0,1,2)], "audit_weight":{}
        }
        for K in (1,9,11,16):
            ans[stat]["audit_weight"][K]={
                "all_labels_filter_train_scaling":run_weight(f0,standard_train,K,args.runs),
                "train_labels_filter_train_scaling":run_weight(f1,standard_train,K,args.runs),
                "all_labels_filter_all_scaling":run_weight(f0,standard_all,K,args.runs),
            }
        for K,cfg in ans[stat]["audit_weight"].items():
            audit=np.asarray(cfg["all_labels_filter_train_scaling"]["seed_order_correct_counts"])
            clean=np.asarray(cfg["train_labels_filter_train_scaling"]["seed_order_correct_counts"])
            cfg["paired_test_correct_delta_filter_only"] = dict(sorted(collections.Counter(int(x) for x in audit-clean).items()))
    return ans

n=int(test.sum())
print(json.dumps({
 "sources":{
  "original_tables":stable,"asu_ALLAML.mat":sha(sv),"szu_Leukemia1.mat":sha(lv),
  "gems_archived_Leukemia1.mat":sha(g1b),"gems_archived_Leukemia2.mat":sha(g2b)
 },
 "sample_provenance":{
  "original_train_rows":int(train.sum()),"original_holdout_rows":n,"intersection":int((train&test).sum()),
  "train_class_counts":dict(collections.Counter(groups[train])),
  "holdout_class_counts":dict(collections.Counter(groups[test])),
  "total_class_counts":dict(collections.Counter(groups)),
  "asu_vs_public_original":map_normalized_full(raw_x,asu_x,asu_y),
  "szu_vs_public_original":map_exact_subset(raw_x,le_x,le_y),
  "gems_Leukemia1_vs_public_original":map_exact_subset(raw_x,g1x,g1y),
  "szu_vs_gems_Leukemia1_same_order_value_entries":int(np.count_nonzero(g1x==le_x)),
  "szu_vs_gems_Leukemia1_same_order_label_entries":int(np.count_nonzero(g1y==le_y)),
  "gems_Leukemia2_negative_control":{
      "shape":list(g2[:,1:].shape),
      "matching_order_independent_expression_columns":len(integer_probes(raw_x,g2[:,1:])),
      "gems_label_counts":dict(collections.Counter(str(int(y)) for y in g2[:,0]))
  }
 },
 "split_scope_reanalysis":replay(),
 "fixed_test_interpretation":{
   "distinct_test_records":n,"runs":200,"repeated_prediction_slots":200*n,
   "hypothetical_34_correct_clopper_pearson_95_lower":round8(beta.ppf(.025,n,1)),
   "hypothetical_incorrectly_independent_slots_95_lower":round8(beta.ppf(.025,200*n,1)),
 },
},ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False))
