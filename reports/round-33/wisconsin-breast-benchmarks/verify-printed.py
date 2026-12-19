#!/usr/bin/env python3
"""Li–Zhang §4.2/Tables 6–8: exhaust integer counts using exact fractions.
Input is a small human transcription of the tables, no patient records."""
from fractions import Fraction as F
from itertools import product
import json

PAPER = {
 "WDBC":{"n_total":569,"n_train":369,"n_test":200,
         "train":["0.921","0.908","1.000","0.981"],"test":["0.950","0.835","0.755","0.975"],
         "gap":["0.02859","0.07286","0.24500","0.00603"]},
 "WPBC":{"n_total":198,"n_train":100,"n_test":98,
         "train":["0.783","0.773","1.000","0.855"],"test":["0.750","0.716","0.727","0.705"],
         "gap":["0.03181","0.05682","0.27272","0.15000"]}}
COLS = ["Algorithm 4", "OGD", "FTRL", "Batch Learning"]
TOL = F(1,100000)

def compatible(k,n,printed,mode):
    ratio=F(k,n)
    f=F(printed)
    step=F(1,10**len(printed.split(".")[1]))
    if mode=="nearest":
        return f-step/2<=ratio<f+step/2
    if mode=="truncation":
        return f<=ratio<f+step
    raise ValueError(mode)

def format_compatible(x,printed,mode):
    return compatible(x.numerator,x.denominator,printed,mode)

def decimal_interval(s, mode):
    f=F(s)
    step=F(1,10**len(s.split(".")[1]))
    if mode=="nearest":
        x,y=f-step/2,f+step/2
    elif mode=="truncation":
        x,y=f,f+step
    else:
        raise ValueError(mode)
    return x,y

def ceil(x):
    return -(-x.numerator//x.denominator)

def counts(n,items,mode):
    def possible(s):
        left,right=decimal_interval(s,mode)
        return list(range(max(0,ceil(left*n)),min(n+1,ceil(right*n))))
    return [possible(s) for s in items]

def nearest(n,items):
    def best(s):
        f=F(s); lo=int(f*n); hi=min(n,lo+1)
        return min((lo,hi),key=lambda i:abs(F(i,n)-f))
    return [best(s) for s in items]

def examine(d,a,b):
    n,m=d["n_train"],d["n_test"]
    nt,nv=nearest(n,d["train"]),nearest(m,d["test"])
    gaps=[abs(F(k,n)-F(l,m)) for k,l in zip(a,b)]
    return {"n_train":n,"n_test":m,"closest_counts_train":nt,"closest_counts_test":nv,
            "candidate_counts_train":a,"candidate_counts_test":b,
            "candidate_accuracy_train":[float(F(k,n)) for k in a],"candidate_accuracy_test":[float(F(k,m)) for k in b],
            "candidate_gaps":[float(f) for f in gaps],
            "table8_signed_report_minus_candidate":[float(F(s)-f) for s,f in zip(d["gap"],gaps)],
            "table8_half_up_matches":[format_compatible(f,s,"nearest") for f,s in zip(gaps,d["gap"])],
            "table8_truncation_matches":[format_compatible(f,s,"truncation") for f,s in zip(gaps,d["gap"])],
            "table8_deviation_at_most_1e_minus_5":[abs(F(s)-f)<=TOL for f,s in zip(gaps,d["gap"])],
            "table6_or_7_half_up":{"train":[compatible(k,n,s,"nearest") for k,s in zip(a,d["train"])],
                                  "test":[compatible(k,m,s,"nearest") for k,s in zip(b,d["test"])]}}

def search(d,mode):
    n=d["n_total"]
    return {str(i):counts(i,d["test"],mode) for i in range(1,n+1) if all(counts(i,d["test"],mode))}

out={"source":{"doi":"10.1360/SST-2022-0470","pdf_page":9,"article_page":1039},
     "algorithm_order":COLS,"paper_transcription":PAPER}
for name,d in PAPER.items():
    n,m=d["n_train"],d["n_test"]
    out[name]={"compatible_numerator_by_printed_denominator":{
              mode:{"train":counts(n,d["train"],mode),"test":counts(m,d["test"],mode)}
              for mode in ("nearest","truncation")},
              "declared_split_at_closest_counts":examine(d,nearest(n,d["train"]),nearest(m,d["test"])),
              "common_test_denominator_through_total":{"nearest":search(d,"nearest"),"truncation":search(d,"truncation")}}
    intervals={}
    for mode in ("nearest","truncation"):
        rows={}
        for col,s,t,g in zip(COLS,d["train"],d["test"],d["gap"]):
            a1,a2=decimal_interval(s,mode); b1,b2=decimal_interval(t,mode)
            a1,a2,b1,b2=max(a1,0),min(a2,1),max(b1,0),min(b2,1)
            diff_lo=max(F(0),a1-b2,b1-a2)
            diff_hi=max(a2-b1,b2-a1)
            gl,gh=decimal_interval(g,mode)
            rows[col]={"training_abs_diff_infimum":str(diff_lo),"training_abs_diff_supremum":str(diff_hi),
                       "separately_reported_gap_lower":str(gl),"separately_reported_gap_upper":str(gh),
                       "minimum_difference_minus_gap_upper":float(diff_lo-gh),
                       "compatible_ranges_interior":max(diff_lo,gl)<min(diff_hi,gh)}
        intervals[mode]=rows
    out[name]["table_gap_intervals_allowing_any_repeated_average"]=intervals
    if name=="WPBC":
        repeat_example={}
        for mode in ("nearest","truncation"):
            found=[]
            for r in range(1,41):
                a=counts(d["n_train"]*r,d["train"],mode)
                b=counts(d["n_test"]*r,d["test"],mode)
                if all(a) and all(b):
                    found.append(r)
                    if len(found)==1:
                        repeat_example[mode]={"first_compatible_equal_weight_repeats":r,
                                              "train_numerator_options":a,"test_numerator_options":b}
            repeat_example[mode]["eligible_repeats_up_to_40"]=found
        out[name]["repeated_means_table7_only"]=repeat_example
        cands=[]
        for n_all in (198,194):
            for ntest,corrects in out[name]["common_test_denominator_through_total"]["nearest"].items():
                ntest=int(ntest)
                if ntest>=n_all:
                    continue
                ntrain=n_all-ntest
                cand=dict(d,n_train=ntrain,n_test=ntest)
                for c in product(*corrects):
                    tested=list(c)
                    stats=examine(cand,nearest(ntrain,d["train"]),tested)
                    stats["n_total"]=n_all
                    stats["n_train_print_compatible"]=sum(stats["table6_or_7_half_up"]["train"])
                    stats["n_gaps_compatible_within_1e_5"]=sum(stats["table8_deviation_at_most_1e_minus_5"])
                    cands.append(stats)
        out[name]["complement_candidates_198_or_194"]=cands
print(json.dumps(out,indent=2,sort_keys=True))
