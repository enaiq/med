#!/usr/bin/env python3
"""Check published preoperative staging matrices with exact rational arithmetic."""

import json
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction as F
from pathlib import Path

inputs = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
study = inputs["ct65"]
n = study["n"]

def dec(value, digits):
    x = Decimal(value.numerator) / Decimal(value.denominator)
    return float(x.quantize(Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP))

def pct(x, y):
    return dec(F(100*x,y), 2)

metrics = {}
summary = {}
for axis, s in study["matrices_by_staging_axis"].items():
    matrix = s["counts"]
    rp = [sum(row) for row in matrix]
    cp = list(map(sum, zip(*matrix)))
    assert sum(rp) == sum(cp) == n
    summary[axis] = {
        "pathologic_row_totals":rp,
        "ct_column_totals":cp,
        "exact_stage_correct_count":sum(matrix[i][i] for i in range(len(rp))),
    }
    for i, label in enumerate(s["classes"]):
        tp = matrix[i][i]
        fn = rp[i]-tp
        fp = cp[i]-tp
        tn = n-tp-fn-fp
        path_ref = [pct(tp,tp+fn),pct(tn,tn+fp)]
        ct_ref = [pct(tp,tp+fp),pct(tn,tn+fn)]
        acc = pct(tp+tn,n)
        p_o = F(tp+tn,n)
        p_e = F((tp+fn)*(tp+fp)+(tn+fn)*(tn+fp),n*n)
        k = dec((p_o-p_e)/(1-p_e),3)
        literal = s["table4"][i]
        assert literal[3] == k
        assert literal[:2] == ct_ref
        metrics[label] = {
            "count_order_TP_FN_TN_FP":[tp,fn,tn,fp],
            "se_sp_pct_pathology_is_reference":path_ref,
            "se_sp_pct_ct_is_reference":ct_ref,
            "se_sp_pct_pathology_direction_matches_print":path_ref == literal[:2],
            "se_sp_pct_ct_direction_matches_print":ct_ref == literal[:2],
            "accuracy_pct_invariant_to_axis_swap":acc,
            "accuracy_pct_matches_print":acc == literal[2],
            "ordinary_kappa_invariant_to_axis_swap":k,
            "table4_literal":literal,
        }

same_path = [label for label,m in metrics.items() if m["se_sp_pct_pathology_direction_matches_print"]]
wrong_acc = [label for label,m in metrics.items() if not m["accuracy_pct_matches_print"]]
assert same_path == ["T2","N1"] and wrong_acc == ["T3"]
t3_possible = [i for i in range(n+1) if pct(i,n) == metrics["T3"]["table4_literal"][2]]
assert not t3_possible
abstract_n = study["abstract_N_report"]
a,b = abstract_n["first_annotated_numerator_denominator"]
assert pct(a,b) == 67.69 and pct(summary["N"]["exact_stage_correct_count"],n) == abstract_n["other_pct"]

intervals = inputs["zhou_adults_abstract"]["kappa_and_printed_interval_by_axis"]
checks = {key:{"printed_point_lower_upper":r,"printed_point_inside":r[1] <= r[0] <= r[2]} for key,r in intervals.items()}
assert [k for k,r in checks.items() if not r["printed_point_inside"]] == ["N_staging"]
print(json.dumps({
    "ct65_totals_by_axis":summary,"ct65_nine_one_vs_rest_rows":metrics,
    "ct65_both_axis_orders_match":same_path,"ct65_accuracy_mismatch_rows":wrong_acc,
    "ct65_t3_79_92_accuracy_integer_numerators_from_65":t3_possible,
    "ct65_abstract_n_first_literal_percent":abstract_n["first_pct"],
    "ct65_abstract_n_first_fraction_recomputed_pct":pct(a,b),
    "ct65_table2_exact_stage_pct":pct(summary["N"]["exact_stage_correct_count"],n),
    "zhou_adults_abstract_kappa_interval_check":checks
}, ensure_ascii=False, sort_keys=True, indent=2))
