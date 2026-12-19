#!/usr/bin/env python3
"""Verify aggregate reader-average and cohort-count reconciliation, exact Decimal."""
from decimal import Decimal as D, ROUND_HALF_UP
import json
from math import ceil, floor

# Johnson (2012), Radiology p.405, Table 2; order is age >=65, age <65.
source = {
    "6mm": {
        "sensitivity": [("0.715",60),("0.813",150)],
        "specificity": [("0.858",417),("0.885",1904)],
        "yu": [165,278,45,2043],
    },
    "10mm": {
        "sensitivity": [("0.821",33),("0.915",76)],
        "specificity": [("0.834",444),("0.862",1978)],
        "yu": [97,347,12,2075],
    },
}
# Johnson Table 2 PPV/NPV headings use same per-age group n over all size columns.
ct_pos, ct_neg = [100,323], [377,1731]
src_pos, src_neg = sum(ct_pos),sum(ct_neg)
tol = D(".0005")


def nearest_int(x):
    return int(x.quantize(D("1"),rounding=ROUND_HALF_UP))


def row(pairs):
    rate_count=[(D(p),n) for p,n in pairs]
    central = sum(p*n for p,n in rate_count)
    n = sum(n for p,n in rate_count)
    detail=[{"reported":str(p),"n":n,"nearest_integer_at_printed_rate":nearest_int(p*n),
             "possible_direct_integer_numerators_in_rounding_interval":
             list(range(ceil(n*(p-tol)), floor(n*(p+tol))+1))}
            for p,n in rate_count]
    return {
        "central":str(central),"n":n,"nearest_of_central":nearest_int(central),
        "nearest_if_separately_rounded_then_summed":sum(nearest_int(p*n) for p,n in rate_count),
        "pooled_product_interval_if_all_rates_rounded":[str(central-n*tol),str(central+n*tol)],
        "detail":detail,
    }


data={}
all_impossible=0
for k,v in source.items():
    pos = row(v["sensitivity"])
    neg = row(v["specificity"])
    tp = pos["nearest_of_central"]
    tn = neg["nearest_of_central"]
    fp,fn=neg["n"]-tn,pos["n"]-tp
    obs_ct_positive = tp+fp
    implied_obs = [tp,src_pos-tp,fn,src_neg-fn]
    implied_spec = D(implied_obs[3])/neg["n"]
    combined = [tp,fp,fn,tn]
    assert combined == v["yu"]
    assert pos["n"]+neg["n"]==src_pos+src_neg
    impossible = sum(not r["possible_direct_integer_numerators_in_rounding_interval"]
                     for t in (pos,neg) for r in t["detail"])
    all_impossible += impossible
    data[k] = {
        "published_sensitivity":pos,"published_specificity":neg,
        "combined_nearest_integer_cells":combined,"yu_exact_cell_matches":4,
        "yu_implied_ct_positive":obs_ct_positive,
        "yu_minus_explicit_published_ppv_denominators":obs_ct_positive-src_pos,
        "age_metric_cells_without_direct_integer_possible":impossible,
        "hypothetical_cells_keeping_yu_tp_and_source_ct_positive_margin":implied_obs,
        "implied_specificity_if_keeping_yu_tp_and_source_margin":str(implied_spec.quantize(D(".000001"))),
    }
print(json.dumps({"source_ct_positive_by_age":ct_pos,"source_ct_negative_by_age":ct_neg,
                  "number_without_single_integer_across_eight_age_rates":all_impossible,
                  "thresholds":data},sort_keys=True,indent=2))
