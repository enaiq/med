#!/usr/bin/env python3
"""Cold reproduction from formal published aggregates with ordinary mathematics."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json
data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def ok(actual, printed):
    digits = len(printed.split(".")[1]) if "." in printed else 0
    return abs(F(actual) - F(printed)) <= F(1, 2 * 10 ** digits)

def num(x):
    return round(float(x), 9)

def classify(tp, p, tn, n):
    return {"se": F(100 * tp,p), "sp": F(100 * tn,n), "acc": F(100 * (tp+tn),p+n),
            "npv": F(100 * tn,tn+p-tp), "ppv": F(100 * tp,tp+n-tn)}

def cp(k, n):
    a = .025
    coeff = [comb(n,j) for j in range(n + 1)]
    def inverse(lo, hi, right_tail):
        for i in range(75):
            p = (lo + hi) / 2
            terms = range(k,n+1) if right_tail else range(k+1)
            tail = sum(coeff[j] * p**j * (1-p)**(n-j) for j in terms)
            if (right_tail and tail < a) or (not right_tail and tail > a):
                lo = p
            else:
                hi = p
        return (lo + hi) / 2
    return (0.0 if k == 0 else inverse(0.0,1.0,True), 1.0 if k == n else inverse(0.0,1.0,False))

def integer_hits(n, val):
    return [k for k in range(n+1) if ok(F(100*k,n), val)]

main = data["paper2023"]
rows = []
for q in main["rows"]:
    p,n,tp,tn = [q[k] for k in ("p","n","tp","tn")]
    assert integer_hits(p,q["se"]) == [tp] and integer_hits(n,q["sp"]) == [tn]
    est = classify(tp,p,tn,n)
    auc_binary = (F(tp,p) + F(tn,n)) / 2
    expect = cp(tp+tn,p+n) if q["ci"] else None
    endpoints = [round(float(x),3) == float(y) for x,y in zip(expect,q["ci"])] if q["ci"] else []
    rows.append({"model":q["model"],"partition":q["partition"],"counts_TP_FN_TN_FP":[tp,p-tp,tn,n-tn],
                 "n":p+n,"classified_correct":tp+tn,"computed_point_metrics_pct":{k:num(v) for k,v in est.items()},
                 "point_metrics_match_printed":{k:ok(v,q[k]) for k,v in est.items()},"binary_label_AUC":num(auc_binary),
                 "AUC_table_matches_rounding":ok(auc_binary,q["auc"]),"AUC_prose_matches_rounding":ok(auc_binary,q["auc_text"]),
                 "printed_AUC_interval":q["ci"],"point_accuracy_exact_binomial_interval":list(map(num,expect)) if expect else None,
                 "CI_endpoint_matches_at_printed_precision":endpoints})
tests = {(r["partition"],r["model"]): r for r in rows}
co = tests["test","combined"]
rad = tests["test","clinical_rad"]
cus = tests["test","clinical_cus"]
assert co["computed_point_metrics_pct"]["acc"] == 86 and rad["computed_point_metrics_pct"]["acc"] == 76
assert [co["computed_point_metrics_pct"][k] for k in ("sp","npv")] == main["prose_comparison_test_accuracy"]
c = sum(sum(r["CI_endpoint_matches_at_printed_precision"]) for r in rows)
nc = sum(len(r["CI_endpoint_matches_at_printed_precision"]) for r in rows)
mn = sum(sum(r["point_metrics_match_printed"].values()) for r in rows)
auc_count = sum(r["AUC_table_matches_rounding"] and r["AUC_prose_matches_rounding"] for r in rows)
assert (c,nc,mn,auc_count) == (17,18,50,10)
discordance_lb = abs(cus["counts_TP_FN_TN_FP"][0]-rad["counts_TP_FN_TN_FP"][0]) + abs(cus["counts_TP_FN_TN_FP"][2]-rad["counts_TP_FN_TN_FP"][2])
assert discordance_lb == 8
other = []
for row in data["paper2024_adult_control"]["rows"]:
    p,n = row["p"],row["n"]
    tps,tns = tuple(integer_hits(j,row[k]) for j,k in ((p,"se"),(n,"sp")))
    assert len(tps) == len(tns) == 1
    tp,tn = tps[0],tns[0]
    assert ok(F(100*(tp+tn),p+n),row["acc"])
    other.append({"comparison":row["comparison"],"TP_FN_TN_FP":[tp,p-tp,tn,n-tn],"correct_n":[tp+tn,p+n],
                  "binary_AUC_from_working_point":num((F(tp,p)+F(tn,n))/2),"reported_AUC":row["auc"]})
o = {"paper_2023":{
    "work_point_rows":rows,"matched_5_rate_fields":mn,"AUC_matches_2dp_table_and_prose":auc_count,
    "matching_CI_endpoints":c,"total_CI_endpoints":nc,
    "prose_comparison_specificity_pct":main["prose_comparison_test_specificity"],
    "prose_comparison_accuracy_pct":main["prose_comparison_test_accuracy"],
    "table_comparison_specificity": [co["computed_point_metrics_pct"]["sp"],rad["computed_point_metrics_pct"]["sp"]],
    "table_comparison_accuracy": [co["computed_point_metrics_pct"]["acc"],rad["computed_point_metrics_pct"]["acc"]],
    "combined_only_specificity_and_npv_pct": [co["computed_point_metrics_pct"]["sp"],co["computed_point_metrics_pct"]["npv"]],
    "equal_accuracy_models_minimum_discordance_at_their_own_reported_points":discordance_lb},
    "paper_2024_adult_control": {"ages":data["paper2024_adult_control"]["ages"],"diagnostic_rows":other}}
print(json.dumps(o, indent=2, ensure_ascii=False))
