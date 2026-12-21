#!/usr/bin/env python3
"""Integer counts, citation roles, and an empirical rank-grid check."""
import json
from fractions import Fraction
from pathlib import Path

def rounded(num, den, scale):
    return (2 * scale * num + den) // (2 * den)

def fr(x):
    return round(float(x), 9)

def fits_work_point(pos, neg, se, sp, scale):
    return [
        [tp, pos - tp, tn, neg - tn]
        for tp in range(pos + 1)
        for tn in range(neg + 1)
        if rounded(tp, pos, scale) == se and rounded(tn, neg, scale) == sp
    ]

def rank_points(pos, neg, printed_milli):
    den = 2 * pos * neg
    point = Fraction(printed_milli, 1000)
    k = (point * den).numerator // (point * den).denominator
    neighbors = [{"frac": [i, den], "value": fr(Fraction(i, den)), "rounded_milli": rounded(i, den, 1000)}
                 for i in (k, k + 1)]
    hits = [i for i in range(den + 1) if rounded(i, den, 1000) == printed_milli]
    return {"pos": pos, "neg": neg, "neighbors": neighbors, "matching_numerators": hits}

def solve(d):
    sun, duan, chen = (d[k] for k in ("sun", "duan", "chen"))
    p, n = sun["positive_ectopic"], sun["negative_gist"]
    accse_rows = []
    for label, acc, se, sp in sun["reader_rows"]:
        found = [(tp, tn) for tp in range(p+1) for tn in range(n+1)
                 if rounded(tp + tn, p+n, 100) == acc and rounded(tp, p, 100) == se]
        assert len(found) == 1
        tp, tn = found[0]
        accse_rows.append({
            "stage":label, "total_correct":[tp+tn,p+n], "tp":[tp,p], "tn":[tn,n],
            "specificity_value":fr(Fraction(tn,n)),
            "specificity_rounded_hundredths":rounded(tn,n,100),
            "specificity_truncated_hundredths":(100 * tn) // n,
            "specificity_printed_hundredths":sp
        })
    assert [r["specificity_rounded_hundredths"] for r in accse_rows] == [86,97,93,97]
    assert [r["specificity_printed_hundredths"] for r in accse_rows] == [86,97,93,96]
    pt, lo, hi = sun["auc_point_lower_upper_hundredths"]
    assert pt > hi >= lo
    tr, te, totals = duan["train_hp_gist"], duan["test_hp_gist"], duan["all_hp_gist"]
    assert [tr[i]+te[i] for i in range(2)] == totals
    se, sp = duan["sens_pct_tenths"], duan["spec_pct_tenths"]
    both = [fits_work_point(x,y,se,sp,1000) for x,y in [te,te[::-1]]]
    assert both == [[],[]]
    allfits = [{"margin":[x,sum(te)-x],"tp_fn_tn_fp":fits_work_point(x,sum(te)-x,se,sp,1000)}
               for x in range(1,sum(te))]
    allfits = [it for it in allfits if it["tp_fn_tn_fp"]]
    assert allfits == [{"margin":[13,13],"tp_fn_tn_fp":[[10,3,11,2]]}]
    ranks = [rank_points(x,y,duan["auc_thousandths"]) for x,y in [te,[13,13]]]
    assert all(not r["matching_numerators"] for r in ranks)
    cn = fits_work_point(*chen["hp_gist"][::-1],chen["sens_pct_tenths"],chen["spec_pct_tenths"],1000)
    assert cn == [[40,0,15,2]]
    return {
        "adult_sun":{
            "external_age":sun["adult_age_range"],"external_counts":[p,n],
            "auc_point_and_interval_hundredths":[pt,lo,hi],
            "point_above_printed_upper_hundredths":pt-hi,
            "point_above_printed_upper_even_with_rounding_hundredths":pt-hi-1,
            "reader_matrices_from_accuracy_and_sensitivity":accse_rows,
            "actual_citation_bindings":sun["citation_bindings"],
            "actual_bibliography_topics":sun["bibliography"]
        },
        "duan_published_aggregate":{
            "split":{"all":totals,"train":tr,"test":te},
            "test_work_point_count_candidates_each_positive_direction":both,
            "arithmetic_alternatives_on_n_26_not_inferred_actual":allfits,
            "empirical_auc_grids":ranks
        },
        "chen_abstract_control_gist_as_positive":cn
    }

if __name__ == "__main__":
    d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
    print(json.dumps(solve(d), ensure_ascii=False, indent=2))
