#!/usr/bin/env python3
"""Audit only printed, aggregate operating points. Python 3 standard library."""
from collections import defaultdict
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json

d=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
def window(s):
    mid=F(s);tol=F(1,2*10**len(s.partition(".")[2]))
    return mid-tol,mid+tol
def ceil(x):
    return -(-x.numerator//x.denominator)
def floor(x):
    return x.numerator//x.denominator
def counts(s,n,scale=1):
    lo,hi=window(s)
    return range(max(0,ceil(lo*n/scale)),min(n,floor(hi*n/scale))+1)
def ratios(TP,FP,FN,TN):
    return [F(TP,TP+FN),F(TN,TN+FP),F(TP+TN,TP+FP+FN+TN)]
def as_float(f):
    return round(float(f),12)
def as_matrix(m):
    tp,fp,fn,tn=m
    return {"TP_FP_FN_TN":list(m),"true_positive_and_negative_margins":[tp+fn,tn+fp],
            "total":sum(m),"metrics_Se_Sp_Acc":[as_float(f) for f in ratios(*m)]}
def at_total(three,n):
    se,sp,acc=three
    accs=set(counts(acc,n))
    if not accs:return []
    return [(tp,n-p-tn,p-tp,tn) for p in range(1,n)
            for tp in counts(se,p) for tn in counts(sp,n-p) if tp+tn in accs]
def by_total(three,cap):
    return {n:row for n in range(2,cap+1) if (row:=at_total(three,n))}
def fixed_margin(row):
    a,b,c,d=row
    return a+c,b+d
def scan_for_corpus(three,ng):
    all_m=by_total(three,ng["full_total"])
    ml,mh=ng["pathology_low"],ng["pathology_high"]
    return [as_matrix(r) for rows in all_m.values() for r in rows
            if any(p<=a and q<=b for (p,q) in [fixed_margin(r)] for a,b in ((mh,ml),(ml,mh)))]
def smallest(three,cap):
    for n in range(2,cap+1):
        rows=at_total(three,n)
        if rows:return {"n":n,"matrices":[as_matrix(r) for r in rows]}
    return None

g=d["gao_2024"]
cap=g["described_training_n"]
t=g["training_results"]
v=g["validation_results"]
train_fixed_margins={}
for model,three in t.items():
    subset=by_total(three,cap)
    bymargin=defaultdict(list)
    for rows in subset.values():
        for r in rows:bymargin[fixed_margin(r)].append(r)
    train_fixed_margins[model]=bymargin
joint=set.intersection(*(set(x) for x in train_fixed_margins.values()))
assert joint=={(26,50)}
assert g["described_validation_n"]+g["described_training_n"]==g["full_total"]
result_g={
   "training":{
       "named_n":cap,
       "correct_count_candidates_before_any_class_assumption":{k:list(counts(three[2],cap)) for k,three in t.items()},
       "individual_model_candidate_totals_at_or_below_named_n":{k:sorted({p+n for p,n in marg}) for k,marg in train_fixed_margins.items()},
       "common_class_margins_in_n_at_or_below_named_n":[list(x) for x in sorted(joint)],
       "matching_matrices_at_common_class_margins":{k:[as_matrix(row) for p in sorted(joint) for row in m[p]] for k,m in train_fixed_margins.items()}
   },
   "validation":{
       "named_n":g["described_validation_n"],
       "n_in_two_text_captions":g["validation_n_in_two_printed_captions"],
       "correct_counts_at_named_n_and_caption_n":{
           k:{str(n):list(counts(three[2],n)) for n in [g["described_validation_n"],g["validation_n_in_two_printed_captions"]]}
           for k,three in v.items()
        },
       "minimal_ordinary_single_matrix_total":{
           k:smallest(three,g["validate_min_denominator_scan_limit"]) for k,three in v.items()
        },
       "matrices_up_to_full_corpus_with_published_class_caps_allowing_either_positive_direction":{
           k:scan_for_corpus(three,g) for k,three in v.items()
        },
        "abstract_combined_accuracy_below_smallest_component_at_least":{
           "absolute":as_float(min(window(s)[0] for s in g["validation_abstract_combined"][:2])-window(g["validation_abstract_combined"][2])[1]),
           "percentage_points":as_float(100*(min(window(s)[0] for s in g["validation_abstract_combined"][:2])-window(g["validation_abstract_combined"][2])[1]))
        }
    }
}
assert all(not counts(t[k][2],cap) for k in t)
assert all(not counts(v[k][2],g["described_validation_n"]) for k in v)

z=d["zhang_nantong_2024"]
zhigh=z["high_thymoma"];zlow=z["low_thymoma"];zca=z["thymic_carcinoma"]
assert zhigh+zlow+zca==z["n"]
def sequence_fit(seq,den):
    return [list(counts(s,den,100)) for s in seq]
zout={}
for k,(p,n) in {"carcinoma":(zca,zlow+zhigh),"high_vs_low":(zhigh,zlow)}.items():
    aa=z[k]
    zout[k]={
      "full_class_margins": [p,n],
      "full_sensitivity_numerator_candidates":sequence_fit(aa["sensitivity_pct"],p),
      "full_specificity_numerator_candidates":sequence_fit(aa["specificity_pct"],n),
      "halved_class_margins_also_tested": [p//2,n//2],
      "half_sensitivity_numerator_candidates":sequence_fit(aa["sensitivity_pct"],p//2),
      "half_specificity_numerator_candidates":sequence_fit(aa["specificity_pct"],n//2)
    }
zout["carcinoma"]["first_sensitivity_nearest_published_full_class_ratio_pct"]=as_float(F(30*100,zca))
assert all(len(v)==1 for j,k in zout.items() for i in ("full_sensitivity_numerator_candidates","full_specificity_numerator_candidates") for ix,v in enumerate(k[i]) if not (j=="carcinoma" and i.startswith("full_sensitivity") and ix==0))

a=d["zhang_anhui_2023"]
assert a["high"]+a["low"]==a["n"]
data={}
for k,r in a.items():
    if not isinstance(r,dict):continue
    tp,=counts(r["sensitivity_pct"],a["high"],100)
    tn,=counts(r["specificity_pct"],a["low"],100)
    data[k]=as_matrix((tp,a["low"]-tn,a["high"]-tp,tn))
def pexact(b,c):
    return min(F(1),2*F(sum(comb(b+c,j) for j in range(min(b,c)+1)),2**(b+c)))
def marg_pa(a,b,n):
    r=[(a-x,b-x) for x in range(max(0,a+b-n),min(a,b)+1)]
    return [as_float(min(pexact(*v) for v in r)),as_float(max(pexact(*v) for v in r))]
ma=data["maximum_CT"]["TP_FP_FN_TN"]
df=data["difference_CT"]["TP_FP_FN_TN"]
aout={"matrices":data,"sensitivity_pair_exact_p_range":marg_pa(ma[0],df[0],a["high"]),
      "accuracy_pair_exact_p_range":marg_pa(ma[0]+ma[-1],df[0]+df[-1],a["n"])}

nf=d["zhao_nanfang_2024"]
def auc_points(raw,margins):
    p,n=margins
    return {"denominator_of_twice_Mann_Whitney":2*p*n,
            "matching_twice_Mann_Whitney_by_reported_AUC":[list(counts(s,2*p*n)) for s in raw]}
nout={part:auc_points(nf[f"{part}_AUC"],nf[f"{part}_counts_low_high"]) for part in ["training","validation"]}
rep=d["wang_huang_review_2025"]
assert rep["reported_Gao_validation_auc"]==g["combined_auc_validation"]
result={"Gao":result_g,"Zhang_Nantong":zout,"Zhang_Anhui":aout,"Zhao_Nanfang":nout,
        "Wang_Huang_review":{"actual_reference_number":rep["gao_reference"],"validation_AUC_as_published":rep["reported_Gao_validation_auc"]}}
print(json.dumps(result,ensure_ascii=False,indent=2,sort_keys=True))
