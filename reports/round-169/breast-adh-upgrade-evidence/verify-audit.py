#!/usr/bin/env python3
"""Recompute published aggregates offline. python3 -I verify-audit.py [aggregate-inputs.json| -]."""
import json
import math
from fractions import Fraction
from pathlib import Path
import sys

fields = ("ppv", "npv", "fpr", "fnr", "sensitivity", "specificity")


def pct(x, n):
    return float(100 * Fraction(x, n))


def hits(n, p10):
    # nearest one decimal percentage with half-up boundary
    return [x for x in range(n + 1) if (2 * p10 - 1) * n <= 2000 * x < (2 * p10 + 1) * n]


def counts(tp, fp, fn, tn):
    return dict(TP=tp, FP=fp, FN=fn, TN=tn)


def metrics(tp, fp, fn, tn):
    fr = ((tp, tp+fp), (tn, tn+fn), (fp, fp+tn), (fn, tp+fn),
          (tp, tp+fn), (tn, fp+tn))
    return {k: (pct(a, b) if b else None) for k, (a, b) in zip(fields, fr)}


def min_or(a, b, c, d, max_dropped):
    # Removing denominator counts can only increase the odds ratio; leave them fixed.
    if max_dropped >= min(a, d):
        return Fraction(0)
    return min(Fraction((a-k)*(d-max_dropped+k), b*c) for k in range(max_dropped+1))


def chi_square(rows):
    (a, n), (c, m) = rows
    b, d = n-a, m-c
    tot = n + m
    diff = abs(a*d-b*c)
    den = n*m*(a+c)*(b+d)
    pearson = Fraction(tot*diff**2, den)
    u = Fraction(diff)-Fraction(tot, 2)
    yates = tot*max(Fraction(0), u)**2/den
    unbounded_yates = tot*u**2/den
    return {
        k: {"chi2": float(v), "p_df1": math.erfc(math.sqrt(v/2))}
        for k, v in (("pearson", pearson), ("yates_truncated", yates),
                     ("yates_untruncated_formula", unbounded_yates))
    }


def fisher_two_sided(rows):
    (a, n), (c, m) = rows
    total_n, positives = n+m, a+c
    den = math.comb(total_n, n)
    terms = {i: math.comb(positives, i)*math.comb(total_n-positives, n-i)
             for i in range(max(0, n-(total_n-positives)), min(n, positives)+1)}
    return float(Fraction(sum(v for v in terms.values() if v <= terms[a]), den))


def audit(z):
    huang = z["huang"]
    npos, nneg = huang["cohorts"]["training"]
    vpos, vneg = huang["cohorts"]["validation"]
    total_pos, total_n = npos+vpos, npos+nneg+vpos+vneg
    print_rows = {}
    for name, row in huang["table3_rows_order_ppv_npv_fpr_fnr_sens_spec"]:
        d = dict(zip(fields, row))
        print_rows[name] = {
            "fpr_plus_specificity_pct": round(d["fpr"]+d["specificity"], 10),
            "fnr_plus_sensitivity_pct": round(d["fnr"]+d["sensitivity"], 10),
            "npv_within_0_to_100": 0 <= d["npv"] <= 100,
        }
    rec = {}
    for name, cells in huang["for_conditional_integer_reconstruction"].items():
        if "fn_rate_pct_times10" in cells:
            tp_set = [npos-v for v in hits(npos, cells["fn_rate_pct_times10"])]
        else:
            tp_set = hits(npos, cells["sens_pct_times10"])
        if "fp_rate_pct_times10" in cells:
            tn_set = [nneg-v for v in hits(nneg, cells["fp_rate_pct_times10"])]
        else:
            tn_set = hits(nneg, cells["specificity_pct_times10"])
        m = []
        for tp in tp_set:
            for tn in tn_set:
                x = tp, nneg-tn, npos-tp, tn
                m.append({"counts":counts(*x),"recalculated_pct":metrics(*x)})
        rec[name] = m
    assert all(len(q)==1 for q in rec.values())
    low = rec["91.5"][0]["counts"]
    low_total = low["FN"]+low["TN"]
    rag = z["rageth_ref_2"]
    tmp = [(k, rag[k]*low_total//100) for k in rag]
    ort = {}
    budget5 = sum(npos+nneg-j for j in huang["training_five_final_predictor_availability"])
    overall = huang["missing_training_and_validation_in_results"]
    for it in huang["crude_or_inputs"]:
        a,b,c,d = it["a_b_c_d"]
        hi = Fraction(str(it["table2_univariate_or"])) + Fraction(1,2000)
        min_drop = next(i for i in range(min(a,d)+1) if min_or(a,b,c,d,i)<hi)
        detail = {"printed_univariate_or":it["table2_univariate_or"],"crude_or":float(Fraction(a*d,b*c)),
                  "inverse_crude_or":float(Fraction(b*c,a*d)),
                  "min_deletions_to_fall_strictly_below_printed_rounding_upper_edge":min_drop,
                  "lower_bound_after_at_most_final_five_predictors_missing_deletions":float(min_or(a,b,c,d,budget5)),
                  "lower_bound_after_at_most_printed_overall_missing_deletions":float(min_or(a,b,c,d,overall))}
        if "missing_by_outcome_now_total_positive_negative" in it:
            miss_p,miss_n=it["missing_by_outcome_now_total_positive_negative"]
            detail["lower_bound_any_assignment_of_missing_labels"] = float(Fraction(a*d, (b+miss_n)*(c+miss_p)))
        ort[it["term"]]=detail
    tri=huang["table2_duplicate_univariate_triplet"]
    implied_se = math.log(tri["ci"][1]/tri["ci"][0])/(2*1.959963984540054)
    val_true_neg=huang["abstract_validation_true_benign_low_score"]
    val_tp=huang["abstract_validation_upgrades_high_score"]
    val_four=counts(val_tp, vneg-val_true_neg, vpos-val_tp, val_true_neg)
    val_set=[val_four[k] for k in ("TP","FP","FN","TN")]

    liang=z["liang"]
    N=liang["total"]
    lx,pair_f=[],[]
    room=hits(N, liang["upgrade_total_pct_times10"])
    r1,r2 = liang["upgrade_two_groups_pct_times10"]
    k1,k2 = liang["residual_primary_group_and_candidate_second_group_pct_times10"]
    for a in range(1,N):
        b=N-a
        for x in hits(a,r1):
            for y in hits(b,r2):
                if x+y not in room:
                    continue
                lx.append({"group_sizes":[a,b],"upgrade_counts":[x,y]})
                for w in hits(a,k1):
                    for q in hits(b,k2):
                        pair_f.append({"residual_counts":[w,q], "total_pct":pct(w+q,N),
                                       "unweighted_means_pct":(pct(w,a)+pct(q,b))/2})
    assert len(lx)==len(pair_f)==1
    cand=pair_f[0]
    h=z["houssami"]
    qsrc={k:pct(*h[k]) for k in ("table3_total","table3_adh_dcis","table3_adh_dcis_or_invasive",
                              "table3_initially_dcis_invasive")}
    cmp=[[npos,npos+nneg],[vpos,vpos+vneg]]
    return {
      "huang":{"abstract_total_upgraded": [total_pos,total_n],
               "abstract_total_recalculated_pct":pct(total_pos,total_n),
               "abstract_printed_total_pct_candidate_numerators":hits(total_n,huang["abstract_total_upgrade_pct_times10"]),
               "training_validation_same_binary_endpoint":{"chi_square":chi_square(cmp),"fisher_two_sided":fisher_two_sided(cmp)},
               "training_validation_calcification_counts": [
                  {"ppv_pct":pct(tp,tp+fp),"pct_of_upgraded_with_calcifications":pct(tp,p)}
                  for (tp,fp),p in zip(huang["calcification_present"], (npos,vpos))],
               "final_five_predictors_missing_union_upper_bound":budget5,
               "univariate_or":ort,
               "duplicate_triplet_conditional_wald_p": math.erfc(abs(math.log(tri["or"])/implied_se)/math.sqrt(2)),
               "table3_reported_logical_identities":print_rows,
               "table3_reconstructed_from_selected_rates":rec,
               "table3_cut_91_5":{"proportion_of_all_upgrades_in_low_score_pct":pct(low["FN"],npos),
                                 "proportion_of_low_score_with_upgrade_pct":pct(low["FN"],low_total),
                                 "low_score_total":low_total,
                                 "upper_counts_if_both_consensus_endpoint_rates_hold":dict(tmp),
                                 "sum_of_endpoint_upper_counts_if_same_selected_stratum":sum(k for _,k in tmp)},
               "abstract_validation_conditional_counts":val_four,
               "abstract_validation_conditional_rates_pct":metrics(*val_set),
               "abstract_validation_total_low_score":[val_four["FN"]+val_four["TN"],vpos+vneg],
               "validation_model2_if_same_integer_denominators":{"tp":hits(vpos,huang["model2_validation_performance_pct_times10"][0]),
                                                                "tn":hits(vneg,huang["model2_validation_performance_pct_times10"][1])}},
      "liang":{"upgrade_candidate_counts":lx,
               "overall_residual_integer_numerators_at_reported_precision":hits(N,liang["residual_total_pct_times10"]),
               "residual_reinterpreted_as_such_candidate":cand,
               "equal_mean_of_the_two_already_printed_percentages_pct":(k1+k2)/20},
      "houssami":{"table3_recalculated_percentages":qsrc,
                  "imaging_statistic":chi_square(h["table4_imaging_groups"]),
                  "device_statistic":chi_square(h["table4_device_groups"]),
                  "p_from_printed_imaging_stat":math.erfc(math.sqrt(h["table4_reported_chisq_and_p"][0][0]/2)),
                  "adh_outcome_relabeling_pp":{
                      k:qsrc[k]-z["fu"]["reference_7_adh_labeled_value_pct"]
                      for k in ("table3_adh_dcis","table3_adh_dcis_or_invasive")}},
    }


def main():
    arg=sys.argv[1] if len(sys.argv)>1 else str(Path(__file__).with_name("aggregate-inputs.json"))
    data = json.load(sys.stdin) if arg=="-" else json.loads(Path(arg).read_text(encoding="utf-8"))
    print(json.dumps(audit(data), indent=2, ensure_ascii=False, sort_keys=True))

if __name__=="__main__":
    main()
