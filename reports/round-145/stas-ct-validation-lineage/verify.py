#!/usr/bin/env python3
"""Cold replay of published aggregate values: no network, inputs, or third-party dependencies."""
import json
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, erfc, exp, log, sqrt

# TLCR 2025 Table 4, by matched algorithm name. Integers are thousandths.
# Columns are Recall, Accuracy, F1, MCC, AUROC.
LIU = {
    "SVM": ((74,826,187,178,739),(74,827,187,188,764),(92,829,194,217,801)),
    "CatBoost": ((300,829,368,325,724),(300,829,368,325,724),(351,822,407,329,700)),
    "RF": ((334,833,400,346,722),(534,833,600,455,722),(483,837,589,510,731)),
    "LGBM": ((352,795,371,261,639),(352,795,371,261,639),(395,825,441,354,702)),
    "XGB": ((371,816,403,320,685),(371,816,403,320,685),(524,846,545,468,752)),
    "GBDT": ((392,769,378,243,622),(392,769,378,243,622),(469,771,428,299,648)),
    "DecisionTree": ((410,771,387,259,630),(410,771,387,259,630),(451,771,411,285,641)),
    "AdaBoost": ((413,758,381,237,614),(413,758,381,237,614),(474,762,419,281,632)),
    "Logistic": ((584,825,545,452,724),(461,825,545,452,724),(589,829,540,462,737)),
    "NB": ((650,775,509,389,667),(650,775,509,389,667),(725,736,499,376,653)),
}
LIU_MODULES = ("tumour", "peritumour_3mm", "peritumour_5mm")
LIU_METRICS = ("recall", "accuracy", "F1", "MCC", "AUROC")


def df(x):
    return round(float(x), 10)


def equal_indices(x, y):
    return [name for name, a, b in zip(LIU_METRICS, x, y) if a == b]


def liu():
    pairs = {}
    for i, j in ((0,1),(0,2),(1,2)):
        by_alg = {k: equal_indices(row[i], row[j]) for k, row in LIU.items()}
        pairs[LIU_MODULES[i] + "::" + LIU_MODULES[j]] = {
            "matches": sum(map(len, by_alg.values())),
            "complete": sorted(k for k, v in by_alg.items() if len(v) == 5),
            "matching_columns": by_alg
        }
    assert [v["matches"] for v in pairs.values()] == [43, 1, 1]
    wrong_alg = Counter(len(equal_indices(a[0], b[1]))
                        for x, a in LIU.items() for y, b in LIU.items() if x != y)
    assert wrong_alg == {0: 88, 1: 2}
    bounds = {}
    for name, row in zip(LIU_MODULES, LIU["SVM"]):
        high_recall = Q(2*row[0] + 1, 2000)
        f1_upper = 2*high_recall/(1+high_recall)
        f1_low = Q(2*row[2] - 1, 2000)
        assert f1_low > f1_upper
        bounds[name] = {"upper_for_same_class_uniform_fold_mean_F1": df(f1_upper),
                        "lower_for_printed_F1": df(f1_low)}
    return {"printed_scale": 1000, "metric_order": LIU_METRICS, "module_order": LIU_MODULES,
            "table4_by_algorithm": LIU, "same_algorithm_summary": pairs,
            "mismatched_algorithm_tumour_vs_3mm": wrong_alg, "svm_fold_F1_bounds": bounds,
            "RF_3mm_train_table4_AUROC_mean": 0.722,
            "RF_3mm_abstract_AUROC_mean": 0.944}


def matches(value, printed, scale):
    return 2*printed - 1 <= 2*scale*value < 2*printed + 1


def evaluate(pos, neg, tp, tn):
    fn, fp = pos - tp, neg - tn
    return {"TP": tp, "FN": fn, "FP": fp, "TN": tn,
            "accuracy": Q(tp+tn, pos+neg), "Se": Q(tp, pos), "Sp": Q(tn, neg),
            "PPV": Q(tp, tp+fp) if tp+fp else None,
            "NPV": Q(tn, tn+fn) if tn+fn else None,
            "F1": Q(2*tp, 2*tp+fp+fn)}


def table_matches(pos, neg, columns, triples, scale):
    for tp, tn in product(range(pos + 1), range(neg + 1)):
        row = evaluate(pos, neg, tp, tn)
        if all(row[k] is not None and matches(row[k], d, scale)
               for k, d in zip(columns, triples)):
            yield row


def as_numbers(row):
    return {k: (df(v) if isinstance(v, Q) else v) for k, v in row.items()}


def pearson(table, continuity=False):
    n = sum(map(sum, table))
    col = list(map(sum, zip(*table)))
    chi = Q()
    for r in table:
        for o, c in zip(r, col):
            e = Q(sum(r)*c, n)
            distance = abs(o-e)
            if continuity:
                distance = max(Q(), distance - Q(1,2))
            chi += distance**2/e
    p = {1: lambda x: erfc(sqrt(x/2)), 2: lambda x: exp(-x/2)}[len(col)-1]
    return {"chi2": df(chi), "P": df(p(float(chi)))}


def fisher_equal_arms(size, pos1, pos2):
    k = pos1 + pos2
    probs = {a: comb(size, a)*comb(size, k-a)
             for a in range(max(0,k-size), min(size,k)+1)}
    return Q(sum(p for p in probs.values() if p <= probs[pos1]), comb(2*size, k))


def exact_paired(size, pos1, pos2):
    out = {}
    for both in range(max(0,pos1+pos2-size), min(pos1,pos2)+1):
        b, c = pos1 - both, pos2 - both
        p = min(Q(1), Q(2*sum(comb(b+c,i) for i in range(min(b,c)+1)), 2**(b+c)))
        out[both] = df(p)
    return out


def xu():
    fit = list(table_matches(100,169,("accuracy","Se","Sp","PPV","NPV"),
                             (751,780,734,634,849),1000))
    assert len(fit) == 1 and fit[0]["F1"] == Q(156,223)
    a = fit[0]
    assert matches(a["F1"],700,1000) and not matches(a["F1"],699,1000)
    coef = 1.380
    thromb, pleura = (6,0), (10,1)
    findings = {}
    for k, counts in (("table3_intravascular_tumour_thrombus", thromb),
                      ("table3_pleural_invasion", pleura)):
        n1, n2 = counts
        findings[k] = {"counts": counts, "group_sizes": [86,86],
                       "unpaired_pearson": pearson([[n1,86-n1],[n2,86-n2]]),
                       "unpaired_Yates": pearson([[n1,86-n1],[n2,86-n2]],continuity=True),
                       "unpaired_Fisher_two_sided": df(fisher_equal_arms(86,n1,n2)),
                       "paired_McNemar_exact_by_both_positive": exact_paired(86,n1,n2)}
    return {"full_sample_classes": [100,169], "ordinary_aggregate_solution": as_numbers(a),
            "F1_print": 0.699, "F1_truncate_3dp": int(1000*a["F1"])/1000,
            "F1_half_up_3dp": 0.700, "PSM": findings,
            "CTR_logit_coef": coef, "CTR_full_unit_OR": df(exp(coef)),
            "CTR_one_percentage_point_OR": df(exp(coef/100)),
            "CTR_per_point_transformed_published_OR_CI": [df(a**0.01) for a in (1.592,9.933)],
            "CTR_percentage_points_for_OR_three": df(100*log(3)/coef)}


def bassi():
    out = {}
    prints = {"clinical": (64,73,47), "radiomics": (68,77,53),
              "radiological": (74,81,61), "mixed": (78,89,64)}
    for model, triple in prints.items():
        actual_rates = list(table_matches(33,17,("accuracy","Se","Sp"),triple,100))
        predictive_values = list(table_matches(33,17,("accuracy","PPV","NPV"),triple,100))
        out[model] = {"table4_printed_percent": triple,
                      "ordinary_Se_Sp_matches": [as_numbers(row) for row in actual_rates],
                      "relabelled_PPV_NPV_matches": [as_numbers(row) for row in predictive_values]}
        if model == "clinical":
            assert len(actual_rates) == 1 and actual_rates[0]["TP"] == 24 and actual_rates[0]["TN"] == 8
        else:
            assert not actual_rates and len(predictive_values) == 1
    return {"external_population_classes": [33,17], "possible_matrices_tested_per_row": 34*18,
            "by_model": out,
            "results_text_percent_Se_Sp": {"radiomics":[77.4,52.6],
                                           "radiological":[81.3,61.1],
                                           "mixed":[89.2,63.6]}}


out = {"liu_training_fingerprints": liu(), "xu_DECT": xu(),
       "bassi_external_labels": bassi(),
       "chen_metric_reference": {"external_evaluation_population": 112,
                                 "original_external_AUC": 0.69,
                                 "bassi_discussion_label": "accuracy",
                                 "Li_Cui_2023_and_JTD_2026_label": "AUC"},
       "Li_Cui_2023_Bassi_radiomics_reference": {"accuracy": 0.68,
                                                 "printed_sensitivity_percent": 77.4,
                                                 "printed_specificity_percent": 52.6,
                                                 "Kim_1_06_twenty_step_OR": df(1.06**20)},
       "qi_CTR_control": {"classes": [47,143], "CTR_cutoff": 0.83,
                          "table_precision_Se_percent": df(100*Q(43,47)),
                          "table_precision_Sp_percent": df(100*Q(90,143))}}
print(json.dumps(out, ensure_ascii=False, sort_keys=True, indent=2))
