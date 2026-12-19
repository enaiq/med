#!/usr/bin/env python3
"""Exact arithmetic for Shi et al. (2022), Table 1 and Table 5."""
import argparse
import hashlib
import json
from fractions import Fraction as F
from collections import Counter
from math import comb
from pathlib import Path
from urllib.request import urlopen

def integer_round(value,scale):
    return int(scale*value+F(1,2))

def fractions_for_printed_accuracy(acc,cap):
    target=int(F(acc)*100)
    return [(k,n) for n in range(1,cap+1) for k in range(n+1)
            if integer_round(F(k,n),10000)==target]

def compositions(total,n):
    if n==1:
        yield (total,)
    else:
        for k in range(total+1):
            for tail in compositions(total-k,n-1):
                yield (k,)+tail

def matrix(scores,t,abstaining):
    a,b,c,d,e,f=scores[:6]
    u,v,w=scores[6:] if abstaining else (0,0,0)
    g,h,i=t[0]-a-b-u,t[1]-c-d-v,t[2]-e-f-w
    if min(g,h,i)<0:return None
    rows=[[g,a,b,u],[c,h,d,v],[e,f,i,w]]
    if not abstaining:
        rows=[r[:3] for r in rows]
    return rows

def metrics(rows,abstaining):
    truth=[sum(r) for r in rows]
    p=[sum(r[j] for r in rows) for j in range(3)]
    diag=[rows[j][j] for j in range(3)]
    f1s=[F(2*d,a+b) if (a+b) else F(0) for d,a,b in zip(diag,truth,p)]
    f1=sum(f1s)/3
    correct=sum(diag)
    defer=sum(r[3] for r in rows) if abstaining else 0
    discarded_truth=[t-r[3] for r,t in zip(rows,truth)] if abstaining else truth
    f1_excluding_deferred=sum(F(2*d,a+b) if a+b else F(0)
                              for d,a,b in zip(diag,discarded_truth,p))/3
    return f1,correct,defer,f1s,f1_excluding_deferred

def search(n,k,f_printed,abstaining):
    e=sum(n)-k
    wanted=int(F(f_printed)*1000)
    seen=0
    lo=F(1); hi=F(0)
    cases=Counter()
    closest={}; witness=None
    target=F(f_printed)
    for scores in compositions(e,9 if abstaining else 6):
        m=matrix(scores,n,abstaining)
        if m is None:continue
        f1,correct,deferred,f1s,f1_selected=metrics(m,abstaining)
        assert correct==k
        seen+=1
        lo=min(lo,f1); hi=max(hi,f1)
        delta=abs(f1-target)
        if not closest or delta<closest["distance"]:
            closest={"distance":delta,"matrix":m,"macro_F1":float(f1)}
        if integer_round(f1,1000)!=wanted:continue
        cases[deferred]+=1
        if witness is None or deferred < witness["deferred"]:
            coverage=sum(n)-deferred
            witness={"matrix":m,"correct":correct,"deferred":deferred,
                     "hard_misclassifications":e-deferred,
                     "coverage":coverage/sum(n),
                     "correct_rate_among_called_patients":correct/coverage,
                     "macro_F1_treating_deferred_as_FN":float(f1),
                     "macro_F1_excluding_deferred":float(f1_selected),
                     "class_F1_treating_deferred_as_FN":list(map(float,f1s))}
    if closest:closest["distance"]=float(closest["distance"])
    return {"enumerated_matrices":seen,
            "macro_F1_range":[float(lo),float(hi)],
            "matching_matrices":sum(cases.values()),
            "compatible_counts_by_number_deferred":dict(sorted(cases.items())),
            "nearest_matrix_to_exact_printed_F1":closest,
            "witness_with_fewest_deferred":witness}

def exact_binomial_equal_tail(k,n):
    return min(F(1),2*sum(F(comb(n,j),2**n) for j in range(min(k,n-k)+1)))

def pair_margins(n,a,b):
    return [{"both_correct":c,"base_correct_only":a-c,"normalized_correct_only":b-c,
             "two_sided_exact_mcnemar_p":float(exact_binomial_equal_tail(a-c,a+b-2*c))}
            for c in range(max(0,a+b-n),min(a,b)+1)]

def main():
    arg=argparse.ArgumentParser()
    arg.add_argument("--verify-published-equation-images",action="store_true")
    opt=arg.parse_args()
    source=json.loads(Path(__file__).with_name("published-inputs.json").read_text())
    if opt.verify_published_equation_images:
        for e in source["equation_images"].values():
            with urlopen(e["url"],timeout=30) as f:
                assert hashlib.sha256(f.read()).hexdigest()==e["sha256"]
    res={"doi":source["article"]["doi"],"class_order":source["true_class_order"],"results":{}}
    for split in ["internal","external"]:
        y=source["table_1"][split]["patients"]
        n=sum(y); wsi=sum(source["table_1"][split]["wsi"])
        rows={}
        for model,(acc,f1) in source["table_5"][split].items():
            possible=fractions_for_printed_accuracy(acc,n)
            k,= [k for k,m in possible if m==n]
            wsi_num=[k for k,m in fractions_for_printed_accuracy(acc,wsi) if m==wsi]
            row={"printed_accuracy_pct":acc,"printed_macro_F1":f1,
                 "possible_integer_accuracy_pairs_at_or_below_nominal_patient_n":possible,
                 "whole_slide_denominator":wsi,
                 "possible_integer_accuracy_numerators_at_full_wsi_n":wsi_num,
                 "complete_three_class_predictions":search(y,k,f1,False)}
            if split=="external":
                row["deferred_in_accuracy_as_incorrect_and_macro_F1_as_FN_only"]=search(y,k,f1,True)
            rows[model]=row
        res["results"][split]=rows
    res["external_pairwise_exact_mcnemar_range_given_reported_accuracy_margins"]=pair_margins(43,33,39)
    print(json.dumps(res,indent=2))

if __name__=="__main__":
    main()

