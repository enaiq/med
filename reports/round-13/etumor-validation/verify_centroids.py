#!/usr/bin/env python3
"""Recompute eTumorMetastasis cohort-centered prediction fingerprints, aggregates only."""
import argparse, hashlib, io, itertools, json, re
from collections import Counter
from contextlib import contextmanager
from pathlib import Path
from urllib.request import Request, urlopen
import numpy as np
from docx import Document
from openpyxl import load_workbook

PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC9402585.1/"
SPEC={
    "S3":(4,"xlsx","821c26a12fbf11bc35c3135853324085316612a8a5356491d0773927b25fb7a5"),
    "S5":(6,"xlsx","8d1186ea9f62129d3a33adbd972013beda66db4fbb242b1569792ba12240ca06"),
    "S7":(8,"xlsx","b38fb182bbec4cd8d59a0903a207dfebb8a9695823c57a53fb4f7a66562c7f28"),
    "S10":(11,"xlsx","78df918e8a7c5453399a21e4972046bed526d3bab65481fd13c827775802e676"),
    "S11":(12,"docx","f134b6759e09751cb6ef15ffb1aff0ec7ee6d243d10a092a310eb7690efa65ad"),
    "S12":(13,"docx","3a2ed6bd48fd24c2fa51455f261186829513a203fb8396194497154891d9021e"),
}
COHORTS=("Training","TCGA-Nature","TCGA-CPTAC","Cutoff")
ID=re.compile(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}")
LABEL={"Recurred":1,"Relapse free":2}
FNAMES=("Apoptosis","Cell Cycle","Cell Adhesion","Cytoskeleton","Immune Response","Cell Proliferation")
S10_SHORT=("Apop","CCycle","Cell Adh","Cytosk","ImmRes","Prolif")
LONG=[f"{part} {i}" for part in FNAMES for i in (1,2,3)]
S10_NAMES=[f"{part}{i}" for part in S10_SHORT for i in (1,2,3)]

def source(key,root):
    i,ext,sha=SPEC[key]
    url=f"{PMC}mmc{i}.{ext}"
    if root is not None:b=(root/f"etu-{i}.{ext}").read_bytes()
    else:
        with urlopen(Request(url,headers={"User-Agent":"Academic reproducibility audit/1.0"}),timeout=80) as r:
            b=r.read(80*1024*1024)
    a=hashlib.sha256(b).hexdigest()
    if a!=sha:raise ValueError("Source version differs: "+key)
    return b

@contextmanager
def worksheet(key,root):
    w=load_workbook(io.BytesIO(source(key,root)),read_only=True,data_only=True)
    try:yield w.worksheets[0]
    finally:w.close()

def s10(root):
    with worksheet("S10",root) as w: r=list(w.values)
    header=list(r[2])
    signatures=[[str(v).strip() for v in col[3:] if isinstance(v,str) and v.strip()] for col in zip(*r)]
    assert header==S10_NAMES[:-1] and all(len(x)==len(set(x))==30 for x in signatures)
    return header,signatures

def partitions(root):
    with worksheet("S3",root) as w:
        r=[x for i,x in enumerate(w.values,1) if i>3 and isinstance(x[0],str) and ID.fullmatch(x[0])]
    rows={x[0]:LABEL[x[1]] for x in r}
    assert len(rows)==len(r)==755
    with worksheet("S7",root) as w:
        published=[x for i,x in enumerate(w.values,1) if i>3 and isinstance(x[0],str) and ID.fullmatch(x[0])]
    keys=[x[0] for x in published]
    assert len(keys)==len(set(keys))==695 and all(rows[x[0]]==x[1] for x in published)
    extra=[k for k in rows if k not in set(keys)]
    return (keys+extra,np.array([x[1] for x in published]+[rows[k] for k in extra]),
            np.array([x[2] for x in published]+["Cutoff"]*len(extra)),
            np.array([x[3] for x in published]+[-1]*len(extra)))

def scores(root,keys,want):
    with worksheet("S5",root) as w:
        stream=w.values
        next(stream)
        h=next(stream)
        cols={s:i for i,s in enumerate(h) if isinstance(s,str) and ID.fullmatch(s)}
        assert set(keys)<=set(cols)
        ix=[cols[s] for s in keys]
        values={}
        for row in stream:
            name=row[0]
            if isinstance(name,str) and name.strip() in want:
                k=name.strip()
                assert k not in values
                values[k]=np.asarray([row[i] for i in ix],float)
                assert np.all(np.isfinite(values[k]))
    assert set(values)==want
    return values,len(cols)-len(keys)

def s11(root,y,g):
    rows=Document(io.BytesIO(source("S11",root))).tables[0].rows[2:]
    t={k:{} for k in COHORTS[:3]}
    group=""
    for row in rows:
        a=[c.text.strip() for c in row.cells]
        if a[0]:group=a[0]
        np_,nn=sum(y[np.where(g==group)[0]]==1),sum(y[np.where(g==group)[0]]==2)
        statement=list(map(float,[a[3],a[4],a[6],a[7]]))
        def infer(n,q):
            k=round(q*n/100)
            if not abs(k-q*n/100)<0.5:raise ValueError("Ambiguous nearest integer")
            return k
        t[group][a[2]]={"correct_no_recurrence":infer(nn,statement[1]),
                        "correct_recurrence":infer(np_,statement[3]),
                        "published_percentages":statement}
    assert all(list(t[k])==LONG for k in t)
    return t

def l2_center_rows(x):
    x=x-x.mean(axis=1,keepdims=True)
    norm=np.linalg.norm(x,axis=1,keepdims=True)
    return np.divide(x,norm,out=np.zeros_like(x),where=norm>0)

def computed_components(gs,s,all_labels,ctr,tgt):
    """Zero-shrinkage specialization of class-centroid fit; remove the target if eligible."""
    out=[]
    inside=np.isin(tgt,ctr)
    for genes in gs:
        x=np.array([s[g] for g in genes]).T
        t=x[tgt]
        matrix=l2_center_rows(t)
        cc=[]
        for c in (1,2):
            ii=ctr[all_labels[ctr]==c]
            excluded=inside&(all_labels[tgt]==c)
            assert len(ii)>1
            val=(x[ii].sum(axis=0)[None,:]-excluded[:,None]*t)/(len(ii)-excluded.astype(int))[:,None]
            cc.append(np.sum(matrix*l2_center_rows(val),axis=1))
        out.append(cc[0]>cc[1]) # ties assigned relapse-free by published Figure 3
    return np.stack(out,axis=0)

def counts_by_signature(v,y):
    return np.array([((~a&(y==2)).sum(),(a&(y==1)).sum()) for a in v])

def original_component_percentage(b,y):
    a=counts_by_signature(b,y)
    nn,nr=int((y==2).sum()),int((y==1).sum())
    out=[]
    for (tn,tp),v in zip(a,b):
        out.append([100*tn/(~v).sum(),100*tn/nn,100*tp/v.sum(),100*tp/nr])
    return np.asarray(out)

def decision(h,ln,hn):
    assert ln+hn>18
    return np.where(h<=18-ln,2,np.where(h>=hn,1,0))

def vote_feasibility(h,y,pub,missing,ln,hn):
    a=decision(h,ln,hn)
    b=decision(h+1,ln,hn)
    cost0=(pub!=a).astype(int)
    cost1=(pub!=b).astype(int)
    inevitable=(cost0==1)&(cost1==1)
    optimistic=int(inevitable.sum())
    constrained=0
    H1=missing["correct_recurrence"]
    H2=int((y==2).sum())-missing["correct_no_recurrence"]
    for o,k in [(1,H1),(2,H2)]:
        idx=(y==o)
        delta=np.sort((cost1-cost0)[idx])
        constrained+=int(cost0[idx].sum()+delta[:k].sum())
    return {"minimum_disagreements_unconstrained_missing_vote":optimistic,
       "minimum_disagreements_with_S11_missing_signature_class_totals":constrained,
       "inevitable_disagreements_by_S7_predicted_category":{
            str(i):int(((pub==i)&inevitable).sum()) for i in (0,1,2)}}
def coverage_bound(votes,y,low_threshold=9,high_threshold=15):
    a=decision(votes,low_threshold,high_threshold)
    b=decision(votes+1,low_threshold,high_threshold)
    components={}
    for risk,truth in ((2,2),(1,1)):
        fixed=(a==risk)&(b==risk)
        maybe=(a==risk)^(b==risk)
        tp0=int((fixed&(y==truth)).sum()); n0=int(fixed.sum())
        yes=int((maybe&(y==truth)).sum()); no=int((maybe&(y!=truth)).sum())
        m=int((y==truth).sum())
        def div(q,h):return round(q/h,9) if h else None
        components["low" if risk==2 else "high"]={
            "classified_case_count_range":[n0,n0+yes+no],
            "precision_range_excluding_empty_categories":[div(tp0,n0+no),div(tp0+yes,n0+yes)],
            "recall_range":[div(tp0,m),div(tp0+yes,m)]}
    return components

def table_s12(root):
    rows=Document(io.BytesIO(source("S12",root))).tables[0].rows[2:]
    d={}
    for row in rows:
        c=[x.text.strip() for x in row.cells]
        label=c[0].replace("Training set","Training")
        d[label]=list(map(float,[c[i] for i in (2,3,5,6,9,10)]))
    return d
def s7_recheck(y,pub):
    counts=Counter(zip(map(int,y),map(int,pub)))
    v=[]
    for pred,t in [(2,2),(0,2),(1,1)]:
        correct=counts[(t,pred)]
        rden=sum(n for (u,g),n in counts.items() if u==t)
        pden=sum(n for (u,g),n in counts.items() if g==pred)
        v.extend([100*correct/pden,100*correct/rden])
    return v,{f"outcome_{u}_prediction_{g}":n for (u,g),n in sorted(counts.items())}
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache-dir",type=Path,help="Optional unmodified PMC files as etu-4.xlsx etc.")
    r=p.parse_args().cache_dir
    short,gs=s10(r)
    ids,y,g,pub=partitions(r)
    wanted={x for a in gs for x in a}
    values,unlinked=scores(r,ids,wanted)
    observed=s11(r,y,g)
    val=("TCGA-Nature","TCGA-CPTAC")
    sources=[so for n in range(1,5) for so in itertools.combinations(COHORTS,n)]
    reduced={}
    s12=table_s12(r)
    train=np.flatnonzero(g=="Training")
    rotate=y.copy()
    for k in val:
        withink=np.flatnonzero(g==k)
        rotate[withink]=np.roll(y[withink],1) # preserve each cohort class balance; fixed permutation control
    for role in COHORTS[:3]:
        tg=np.flatnonzero(g==role)
        gt=y[tg]
        XX=np.array([(observed[role][s]["correct_no_recurrence"],observed[role][s]["correct_recurrence"]) for s in LONG[:-1]])
        matched=[]; details=[]
        tests={}
        for ctrnames in sources:
            cent=np.flatnonzero(np.isin(g,ctrnames))
            out=computed_components(gs,values,y,cent,tg)
            if ctrnames in (("Training",),val):tests[ctrnames]=out
            err=abs(XX-counts_by_signature(out,gt))
            n=int(np.sum(np.all(err==0,axis=1)))
            details.append({"center_source":ctrnames,"signature_rows_both_recall_counts_exact":n,
                            "absolute_error_over_34_counts_summed":int(err.sum())})
            if n==17:matched.append((ctrnames,cent,out))
        expected=("Training",) if role=="Training" else val
        assert len(matched)==1 and matched[0][0]==expected, (role,[x[0] for x in matched])
        _,best,bb=matched[0]
        err2=abs(original_component_percentage(bb,gt)-np.asarray([observed[role][x]["published_percentages"] for x in LONG[:-1]]))
        rt,cm=s7_recheck(gt,pub[tg])
        h=bb.sum(axis=0)
        m=observed[role][LONG[-1]]
        q=vote_feasibility(h,gt,pub[tg],m,9,15)
        grids=[(vote_feasibility(h,gt,pub[tg],m,u,v)["minimum_disagreements_with_S11_missing_signature_class_totals"],u,v)
               for u in range(1,19) for v in range(1,19) if u+v>18]
        alternative=min(x[0] for x in grids)
        a={"n":len(tg),"true_recurrence_n":int((gt==1).sum()),"true_relapse_free_n":int((gt==2).sum()),
           "exact_center_cohorts":expected,"eligible_other_labeled_n":len(best)-1,
           "signature_rows_exact_both_nearest_integer_from_recalls":17,"max_precision_or_recall_rounding_error_percentage_points":round(float(err2.max()),9),
           "displayed_percentages_outside_rounding_tolerance_count":int((err2>0.0500000001).sum()),
           "candidate_center_scopes_zero_shrinkage":details,
           "example_Apoptosis1_S11_target_TN_TP":XX[0].tolist(),
           "example_Apoptosis1_train_center_TN_TP":counts_by_signature(tests[("Training",)],gt)[0].tolist(),
           "exact_S7_prediction_cross_tab":cm,
           "maximum_rounding_error_S7_against_S12_percentage_points":round(float(np.max(abs(np.array(rt)-np.array(s12[role])))),9),
           "S11_proliferation3_missing_gene_list_component_counts":m,
           "vote_boundary_using_17_reconstructed_components_and_one_unspecified_vote":q,
           "coverage_bounds_when_adding_arbitrary_18th_vote_to_fits_in_pub_percentages":coverage_bound(h,gt),
           "optimal_any_exclusive_two_integer_vote_thresholds":{
               "min_unexplained_labels":int(alternative),
               "first_five_equally_best_ln_hn":[[k,l] for e,k,l in grids if e==alternative][:5],
               "tested_exclusive_ln_hn_pairs":len(grids)}
           }
        if role in val:
            b0=tests[("Training",)]
            a["counterfactual_frozen_training_center_coverage_bounds"]=coverage_bound(b0.sum(axis=0),gt)
            no_tgt=computed_components(gs,values,rotate,train,tg)
            rotated=computed_components(gs,values,rotate,best,tg)
            a["target_label_dependency_controls"]={
              "component_by_case_decisions_count":int(bb.size),
              "decisions_changed_swapping_to_fixed_training_centers":int((bb!=b0).sum()),
              "decisions_changed_rotating_validation_labels_one_row_within_each_cohort":int((bb!=rotated).sum()),
              "fixed_training_decisions_changed_under_same_label_rotation":int((b0!=no_tgt).sum())}
            assert a["target_label_dependency_controls"]["fixed_training_decisions_changed_under_same_label_rotation"]==0
        reduced[role]=a
    print(json.dumps({"doi":"10.1016/j.gpb.2020.06.009","public_sources":{
           k:{"url":PMC+f"mmc{v[0]}.{v[1]}","sha256":v[2]} for k,v in SPEC.items()},
           "clinical_cases_total_unique":len(ids),"S5_propagation_ids_without_S3_clinical_rows":unlinked,"disjoint_published_case_partitions_size":{"Training":200,"TCGA-Nature":200,"TCGA-CPTAC":295,"Cutoff":60},
           "signatures_reported_in_S11":18,"complete_signature_columns_in_S10":short,
           "unlisted_gene_set_in_S10":"Cell Proliferation 3",
           "genes_across_public_signatures_unique":len(wanted),"signature_outcome_flip_rule":"Pearson vs zero-shrinkage (mean) class centers; the target is excluded from eligible center sources in every fit.",
           "cohorts":reduced},indent=2))
if __name__=="__main__":main()
