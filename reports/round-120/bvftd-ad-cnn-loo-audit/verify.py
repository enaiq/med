#!/usr/bin/env python3
"""复核公开汇总与合成对照。Python >=3.9；标准库；离线。"""
from fractions import Fraction
from itertools import combinations
import json

N = 86
AD = 47
BVFTD = 39
B = 1000

# 2024 printed p.198, Table 2. Precision follows visible table cells.
TABLE2 = {
    "LDA": ("55.81", "51.28"),
    "Bayes": ("81.40", "76.47"),
    "SVM1": ("75.58", "72.72"),
    "SVM2": ("82.56", "80"),
}
TABLE3 = {
    "1D-CNN": ("84.89", "82.74"),
    "2D-CNN": ("82.25", "79.89"),
    "GCN": ("79.63", "76.26"),
    "1D-ICNN": ("86.63", "84.52"),
}
SOURCE_2018 = {
    "all_rois_cnn_aal2": "82.6", "all_rois_cnn_harvard_oxford": "83.7",
    "ordinary_model_aal2": "75.6", "ordinary_model_harvard_oxford": "76.7",
    "selected_rois_aal2": "79.1", "selected_rois_harvard_oxford": "80.2",
}
P_PRINTED = {
    "table2_accuracy": {"LDA": "0.005", "Bayes": "0.001", "SVM1": "0.001", "SVM2": "0.001", "1D-ICNN": "0.001"},
    "table2_f1": {"LDA": "0.150", "Bayes": "0.001", "SVM1": "0.001", "SVM2": "0.001", "1D-ICNN": "0.001"},
    "table3_accuracy": {m: "0.001" for m in TABLE3},
    "table3_f1": {m: "0.001" for m in TABLE3},
}


def display_hit(x, printed, mode="nearest"):
    unit = Fraction(1, 10 ** len(printed.partition(".")[2]))
    p = Fraction(printed)
    if mode == "nearest":
        return abs(x - p) <= unit / 2  # both half-tie conventions admitted
    return p <= x < p + unit


def counts(k, pos, tp, total=N):
    fp = total - pos - (k - tp)
    fn = pos - tp
    tn = k - tp
    return (tp, fp, fn, tn)


def f1_percent(tp, fp, fn):
    return Fraction(200 * tp, 2 * tp + fp + fn)


def accuracy_k(p, total=N):
    return [k for k in range(total + 1) if display_hit(Fraction(100*k, total), p)]


def disjoint_enumeration(acc, f1, pos, mode):
    # Derive possible diagonal K and then enumerate feasible true positives.
    out = []
    for k in accuracy_k(acc):
        for tp in range(pos+1):
            tp,fp,fn,tn = counts(k, pos, tp)
            if min(tp, fp, fn, tn) >= 0 and display_hit(f1_percent(tp, fp, fn), f1, mode):
                out.append([tp, fp, fn, tn])
    return out


def crosscheck_enumeration(acc, f1, positive, mode):
    # Independent parametrization by true positives and false positives.
    out = []
    for tp in range(positive+1):
        for fp in range(N-positive+1):
            fn,tn = positive-tp, N-positive-fp
            if display_hit(Fraction(100*(tp+tn),N),acc) and display_hit(f1_percent(tp,fp,fn),f1,mode):
                out.append([tp,fp,fn,tn])
    return sorted(out)


def training_vectors(z):
    return [sum(z)-q for q in z]


def synthetic_global_control():
    # Only 4 invented observations, not from either publication.
    y = (1,1,0,0)
    all_z = [tuple(int(j in idx) for j in range(4)) for idx in combinations(range(4),2)]
    y_margins = training_vectors(y)
    matches = [z for z in all_z if training_vectors(z) == y_margins]
    assert matches == [y]
    # First LOO training part has indices 1,2,3. Move its sole positive to 2.
    before = y[1:]
    after = (0,1,0)
    assert before != after and sum(before) == sum(after)
    assert matches[0][1:] != after
    return {"all_size4_vectors_with_two_positives":len(all_z),
            "global_vectors_preserving_each_original_margin":len(matches),
            "can_change_a_local_training_vector_at_same_margin":True,
            "changed_local_vector_realizable_by_any_margin_preserving_global_vector":False,
            "original_synthetic_training_margins":y_margins}


def p_range(upper, plus1):
    limit = Fraction(upper)
    hits = [b for b in range(B+1) if (Fraction(b+1,B+1) if plus1 else Fraction(b,B)) < limit]
    return [min(hits),max(hits)] if hits else []


def result():
    standard={}
    truncation={}
    for name,(acc,f1) in TABLE2.items():
        standard[name] = {"printed_accuracy_pct":acc, "printed_f1_pct":f1,
                          "correct_count_candidates":accuracy_k(acc), "joint_candidates":{}}
        for label,pos in (("AD_positive",AD),("bvFTD_positive",BVFTD)):
            for mode in ("nearest","truncate_f1"):
                a = sorted(disjoint_enumeration(acc, f1, pos, mode))
                b = crosscheck_enumeration(acc, f1, pos, mode)
                assert a == b
                if mode=="nearest":
                    standard[name]["joint_candidates"][label] = a
                elif name=="SVM1":
                    truncation[label] = a
    assert standard["Bayes"]["joint_candidates"]=={"AD_positive":[],"bvFTD_positive":[[26,3,13,44]]}
    assert standard["SVM2"]["joint_candidates"]=={"AD_positive":[],"bvFTD_positive":[[30,6,9,41]]}
    assert standard["LDA"]["correct_count_candidates"]==[48]
    assert standard["SVM1"]["joint_candidates"]=={"AD_positive":[],"bvFTD_positive":[]}
    assert truncation == {"AD_positive":[[28,2,19,37]],"bvFTD_positive":[[28,10,11,37]]}

    # A constant predictor on a 47:39 class test pool, irrespective of permutations.
    acc = Fraction(AD,N)
    shuffled = [acc]*B
    b_gt = sum(t>acc for t in shuffled)
    b_ge = sum(t>=acc for t in shuffled)
    assert (b_gt,b_ge)==(0,1000)
    p_print = {}
    for key,d in P_PRINTED.items():
        p_print[key] = {m:{"printed_strict_upper":u, "literal_gt_B_exceedance_count_minmax":p_range(u,False),
                           "plus_one_ge_exceedance_count_minmax_if_used":p_range(u,True)} for m,u in d.items()}
    lt001 = sum(value=="0.001" for d in P_PRINTED.values() for value in d.values())
    unique = {(key.partition("_")[2],m) for key,d in P_PRINTED.items()
              for m,upper in d.items() if upper=="0.001"}
    assert lt001==16 and len(unique)==14
    accuracy_pct_old = {key:{"printed":value,"correct_counts_if_single_n86":accuracy_k(value)}
                        for key,value in SOURCE_2018.items()}
    x = Fraction(3725,4300)*100
    assert display_hit(x,"86.63")
    tables = {
        "table2_pooled_accuracy_f1_controls":standard,
        "confusion_matrix_column_order":["TP","FP","FN","TN"],
        "table2_svm1_f1_truncation_compatible":truncation,
        "table3_repeated_means_printed_pct": TABLE3,
        "one_repeat_n86_accuracy_candidates_if_applicable":{m:accuracy_k(v[0]) for m,v in TABLE3.items()},
        "constructed_50_repeat_icnn_accuracy_compatibility":{"correct":3725,"total_test_predictions":4300,"accuracy_pct":float(x)},
    }
    return {"2024_aggregate":{"AD":AD,"bvFTD":BVFTD,"total":N},
            "printed_test_spec":{"permutations":B,"training_N_each_fold":N-1,
                "fold_counts_by_training_AD":{46:47,47:39},"printed_lt_0_001_cells":lt001,
                "distinct_model_metric_pairs_in_those_cells":len(unique),"threshold_counts":p_print},
            "synthetic_tied_constant_majority_predictor":{
                "observed_and_permuted_accuracy_pct":float(100*acc),"strict_gt_count":b_gt,
                "inclusive_ge_count":b_ge,"literal_gt_share":float(Fraction(b_gt,B)),
                "inclusive_plus_one":float(Fraction(b_ge+1,B+1)),
                "minimum_inclusive_plus_one":float(Fraction(1,B+1))},
             "synthetic_global_permutation_control":synthetic_global_control(),
             "printed_SHAP_feature_sweep":{"range_inclusive":[3,15],"number_of_tested_subset_sizes":13,
                "chosen_subset_size":7,"best_printed_accuracy_pct":91.98,
                "all_120_rois_printed_mean_accuracy_pct":86.63,"printed_improvement_pp":5.35,
                "train_folds_containing_each_heldout_label_among_other_folds_if_full_loo":85,
                "train_contributions_if_50_complete_loo_runs":4250,
                "total_fold_contributions_if_50_complete_loo_runs":4300},
             "tables":tables,
             "2018_group_sizes":[AD,BVFTD],"2018_printed_accuracy_grid_control":accuracy_pct_old}

if __name__ == "__main__":
    print(json.dumps(result(), ensure_ascii=False, indent=2, sort_keys=True))
