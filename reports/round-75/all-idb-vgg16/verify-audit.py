#!/usr/bin/env python3
"""Exact publication-table arithmetic. Python 3 standard library; no patient files."""
from fractions import Fraction as Q
import json

TABLE = {"train": ".9879", "validation": ".9805"}  # Zhang 2019 p. 4 Table 2
ORIGINAL = 260  # Zhang p. 4 section 3; Donida Labati 2011 section 3.2
RATIO = {"train": 4, "validation": 1}  # Zhang p. 4 section 2: 8:2
STEP = Q(1, 10_000)

def compatible(value, n, mode):
    x = Q(value)
    low = x - STEP/2 if mode == "nearest_4" else x
    high = low + STEP
    k = (n*low).__ceil__()
    return k if 0 <= k <= n and Q(k,n)<high else None

def supports(value, ceiling, mode):
    return [[k,n] for n in range(1,ceiling+1)
            if (k:=compatible(value,n,mode)) is not None]

def nearest(value,n):
    goal=Q(value)
    at=(goal*n).__floor__()
    return [{"fraction":str(Q(k,n)), "count":[k,n],
             "value":f"{float(Q(k,n)):.10f}",
             "absolute_difference":f"{float(abs(Q(k,n)-goal)):.10f}"}
            for k in (at,at+1)]

def solve(mode):
    allpairs={key:supports(v,ORIGINAL,mode) for key,v in TABLE.items()}
    minimum=sum(rows[0][1] for rows in allpairs.values())
    sum260=[[n1,n2] for _,n1 in allpairs["train"]
            for _,n2 in allpairs["validation"] if n1+n2==ORIGINAL]
    splits=[i for i in range(1,ORIGINAL//5+1)
            if all(compatible(TABLE[key],RATIO[key]*i,mode) is not None
                   for key in TABLE)]
    return {"all_integer_support_pairs_correct_then_total_n_at_most_260":allpairs,
            "smallest_disjoint_total":minimum,"disjoint_splits_summing_to_260":sum260,
            "exact_4_to_1_division_in_260_compatible_totals":[5*i for i in splits]}

def main():
    n={key:ORIGINAL*v//5 for key,v in RATIO.items()}
    rr=next(r for r in range(1,1001)
            if all(compatible(TABLE[key],r*n[key],"nearest_4") is not None
                   for key in TABLE))
    out={"published":{"image_count":ORIGINAL,"accuracy": TABLE,
                      "loss":{"train":".1767","validation":".5020"}},
         "implied_if_each_original_assigned_once": n,
         "bracketing_integer_accuracy":{key:nearest(v,n[key]) for key,v in TABLE.items()},
         "nearest_4":solve("nearest_4"),"truncate_4":solve("truncate_4"),
         "illustrative_repeated_equal_size_eval_not_attributed_to_authors":{
            "smallest_common_repeat":rr,
            "counts": {key:[compatible(TABLE[key],rr*n[key],"nearest_4"),rr*n[key]]
                       for key,v in TABLE.items()}}}
    print(json.dumps(out,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
