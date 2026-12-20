#!/usr/bin/env python3
"""Check published group counts and defined metrics; no patient files are inputs."""
import json
import math
from fractions import Fraction as Q
from pathlib import Path

A = json.loads(Path(__file__).with_name("source-values.json").read_text())


def decimal_interval_hits(x, y, printed):
    """Positive ordinary decimal rounding, x/y in the published numeric unit."""
    mid = Q(printed)
    half = Q(1, 2 * 10**len(printed.split(".")[-1]))
    return y != 0 and mid - half <= Q(x, y) < mid + half


def percent(x):
    return round(float(100*x), 8)


def ratio(n, d):
    return Q(n, d) if d else None


def bin_metrics(tp, fn, tn, fp):
    sens, spec = ratio(tp,tp+fn), ratio(tn,tn+fp)
    return {
        "accuracy": ratio(tp+tn,tp+fn+tn+fp),
        "recall": sens, "specificity": spec, "precision": ratio(tp,tp+fp),
        "npv": ratio(tn,tn+fn), "fpr": ratio(fp,tn+fp),
        "fdr": ratio(fp,tp+fp), "fnr": ratio(fn,tp+fn),
        "f1": ratio(2*tp,2*tp+fn+fp),
        "balanced_accuracy": (sens+spec)/2 if sens is not None and spec is not None else None
    }


def bsol(positive, negative, printed):
    fits = []
    for tp in range(positive + 1):
        if not decimal_interval_hits(100*tp, positive, printed["sensitivity"]):
            continue
        for tn in range(negative + 1):
            if decimal_interval_hits(100*tn, negative, printed["specificity"]) and decimal_interval_hits(
                    100*(tp+tn), positive+negative, printed["accuracy"]):
                fits.append([tp, positive-tp, tn, negative-tn])
    return fits


def matrix_summary(matrix):
    rows = list(map(sum, matrix))
    cols = list(map(sum, zip(*matrix)))
    n = sum(rows)
    correct = sum(matrix[i][i] for i in range(len(matrix)))
    classes = []
    counts = []
    for i,row in enumerate(rows):
        tp = matrix[i][i]
        values = (tp, row-tp, n-row-cols[i]+tp, cols[i]-tp)
        counts.append(values)
        classes.append(bin_metrics(*values))
    metrics = {k: percent(sum(x[k] for x in classes)/len(classes)) for k in
               ("recall","specificity","precision","npv","fpr","fdr","fnr","f1")}
    metrics["accuracy"] = percent(Q(correct,n))
    mcc_n = n*correct-sum(r*c for r,c in zip(rows,cols))
    mcc_d = math.sqrt((n*n-sum(r*r for r in rows))*(n*n-sum(c*c for c in cols)))
    metrics["mcc"] = percent(mcc_n/mcc_d)
    return {"n": n, "correct": correct, "true_category_n": rows, "predicted_category_n": cols,
            "macro_percent": metrics, "malignant_vs_rest_tp_fn_tn_fp": counts[-1]}


def t_prob_even_power(t, df):
    # x=sqrt(df)*tan(theta), with normalized even power cos(theta)^(df-1).
    def integral(n,theta):
        if n == 0:
            return theta
        return ((n-1)*integral(n-2,theta)+math.sin(theta)*math.cos(theta)**(n-1))/n
    assert df % 2 == 1
    return 1-integral(df-1,math.atan(t/math.sqrt(df)))/integral(df-1,math.pi/2)


def center2_solutions(nmax, report, order, min_metrics):
    for n in range(2,nmax+1):
        solutions = {}
        for p in range(1,n):
            assigned = {}
            for name,values in report.items():
                best = []
                n0 = n-p
                for tp in range(p+1):
                    if not decimal_interval_hits(tp*100, p, values[0]):
                        continue
                    for tn in range(n0+1):
                        if not decimal_interval_hits(tn*100,n0,values[1]):
                            continue
                        counts = [tp,p-tp,tn,n0-tn]
                        m = bin_metrics(*counts)
                        matches = 0
                        for k,v in zip(order,values):
                            if m[k] is not None:
                                m100 = 100*m[k]
                                matches += decimal_interval_hits(m100.numerator,m100.denominator,v)
                        if matches >= min_metrics:
                            best.append({"tp_fn_tn_fp": counts, "matched_metrics": matches})
                assigned[name] = best
            if all(assigned.values()):
                solutions[p] = assigned
        if solutions:
            return {"n": n, "solutions_by_positive_n": solutions}
    return None


b = A["basu_cvpr_2022"]
bh = b["test_by_category"]
assert [a+c for a,c in zip(b["train_by_category"],bh)] == b["images_by_category"]
basu = {k:bsol(bh[-1],sum(bh[:-1]),v) for k,v in b["binary_test_table_1_percent"].items()}

h = A["hasan_sr_2025"]
matrix = h["figure_10_matrix_true_rows_pred_columns"]
f = matrix_summary(matrix)
body_matrix = [list(x) for x in matrix]
body_matrix[-1][-1] = h["figure_10_malignant_diagonal_described_p11"]
fb = matrix_summary(body_matrix)
hprinted = h["metric_percent_table_3"]
hits = [i for i in range(f["n"]+1) if decimal_interval_hits(100*i,f["n"],hprinted["accuracy"])]
cap = sum(min(a,c) for a,c in zip(bh,f["true_category_n"]))
hasan = {
    "figure_10":f,"p11_using_printed_22_instead":fb,
    "printed_split_sum":sum(h["split_n_train_valid_test"]),
    "difference_to_printed_total":sum(h["split_n_train_valid_test"])-h["images"],
    "integer_correct_counts_matching_printed_accuracy_at_figure_n": hits,
    "adjacent_integer_count_percent": {str(i):percent(Q(i,f["n"])) for i in (120,121)},
    "difference_reported_minus_figure_percentage_points": round(float(hprinted["accuracy"])-f["macro_percent"]["accuracy"],8),
    "printed_fpr_minus_complement_of_printed_specificity_pp": float(Q(hprinted["fpr"])+Q(hprinted["specificity"])-100),
    "china_review_repeats_same_accuracy_value": A["yang_cjgs_2025"]["body_GBCHV_overall_accuracy_percent"] == hprinted["accuracy"],
    "conditional_test_split_finite_set": {"max_common_images":cap,
        "min_hasan_test_outside_basu_test":f["n"]-cap,"min_basu_test_outside_hasan_test":sum(bh)-cap}
}

y = A["yin_shsmu_2025"]
n,nt,nv = y["table_1_patients_all_train_test"]
nx,tr,te = y["table_1_slices_all_train_test"]
lo,hi = y["section_1_1_slices_per_patient"]
assert n==nt+nv and nx==tr+te and hi*n==nx and lo==hi-1
at = {k:Q(v[0]) for k,v in y["table_2_accuracy_5fold"].items()}
male,ma,mb = y["table_1_males_all_train_test"]
assert male==ma+mb
def chi_p(yates):
    stat=0
    for count,total in [(ma,nt),(mb,nv)]:
        for obs,expected in [(count,Q(total*male,n)), (total-count,Q(total*(n-male),n))]:
            diff=abs(obs-expected)
            if yates:
                diff=max(Q(),diff-Q(1,2))
            stat += diff*diff/expected
    return round(math.erfc(math.sqrt(float(stat)/2)),8)
yin = {
    "if_all_retained_under_stated_cap": {
        "patients_with_2_slices":nx-lo*n, "patients_with_1_slice":hi*n-nx,
        "expected_train_test_given_patient_split":[hi*nt,hi*nv],
        "printed_minus_expected_train_test":[tr-hi*nt,te-hi*nv],
        "minimum_slice_reallocations_to_match_margins":abs(tr-hi*nt)
    },
    "accuracy_ranking":list(sorted(at,key=at.get,reverse=True)),
    "VJK_minus_ConvNeXt_accuracy_percentage_points":percent(at["VJK-GIN"]-at["ConvNeXt"]),
    "test_male_share_percent":percent(Q(mb,nv)),
    "ordinary_Pearson_chi2_p_male":chi_p(False),
    "chi2_p_Yates_correction_male":chi_p(True)
}

l = A["li_zhou_plos_2025"]
other = l["table_1_GBCNet"]
own = l["table_1_ASGBC"]
m0,s0 = map(Q,other["accuracy"])
m1,s1 = map(Q,own["accuracy"])
nfold = l["reported_cv_iterations"]
lpairs={}
for name,merr in [("as_printed",Q()),("allow_three_decimal_rounding",Q(1,1000))]:
    dmax=abs(m0-m1)+merr
    dsmin=abs(s0-s1)-merr
    tmax=float(dmax/dsmin)*math.sqrt(nfold)
    lpairs[name]={"max_abs_t":round(tmax,8),"minimum_two_sided_p":round(t_prob_even_power(tmax,nfold-1),8)}
li = {
    "published_comparator_GBCNet_mean_sd_entries_equal_to_basu": sum(
        Q(b["GBCNet_cv_table_1_percent"][k][i])/100==Q(w) for k, vals in other.items() for i,w in enumerate(vals)),
    "p_bound_given_ten_paired_fold_values": lpairs,
    "Macro_F1_table_5_minus_table_1_percentage_points": [
        percent(Q(z[0])-Q(w[0])) for z,w in zip(l["table_5_macro_f1_baseline_full"],l["table_1_macro_f1_baseline_full"])
    ]
}
g = A["gupta_lansea_2026"]
ng = sum(b["patients_by_category"])
g0 = sum(b["patients_by_category"][:-1])
gt = g["external_centre_2_table_1_pct"]
gc = {k:v for k,v in gt.items() if k != "GAIA-MIL"}
gn = g["external_centre_2_table_1_n"]
order = ("recall","specificity","precision","npv","f1","balanced_accuracy")
gupta = {"archive_patient_folders_minus_original_patients":g["patient_folders"]-ng,
    "malignant_folders_minus_original_patients":g["malignant_folders"]-b["patients_by_category"][-1],
    "other_folders_minus_original_patients":g["patient_folders"]-g["malignant_folders"]-g0,
    "competitor_shared_integer_solution_up_to_printed_center_2_n":center2_solutions(gn,gc,order,6),
    "competitor_minimum_shared_integer_solution_if_n_can_increase":center2_solutions(2*gn,gc,order,6),
    "all_four_integer_solution_matching_at_least_5_metrics_each_first_fit":center2_solutions(2*gn,gt,order,5)
}
print(json.dumps({"basu_control_binary_tp_fn_tn_fp":basu,"hasan":hasan,"yin":yin,"li_zhou":li,"gupta":gupta},
                 indent=2,sort_keys=True,ensure_ascii=False))
