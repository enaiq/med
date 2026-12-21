"""Reproduce the audit from published aggregates only (Python 3 stdlib)."""
from fractions import Fraction as F
from itertools import product
from math import sqrt
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
A = json.loads((HERE / "aggregate-inputs.json").read_text(encoding="utf-8"))

def printed_band(text, ratio=False):
    d = len(text.partition(".")[2])
    v = F(text)
    half = F(1, 2 * 10**d)
    scale = 100 if ratio else 1
    return (v - half) / scale, (v + half) / scale

def ratio_candidates(text, n):
    low, high = printed_band(text, True)
    return [k for k in range(n + 1) if low <= F(k, n) <= high]

def pcent(value):
    return round(float(value) * 100, 9)

def original_roles(a):
    n_lms, n_alm = (a["analysis_group"][k] for k in ("LMS", "ALM"))
    x, y = (a["madc_print_percent"][k] for k in ("Se", "Sp"))
    lms_pos = (ratio_candidates(x, n_lms), ratio_candidates(y, n_alm))
    alm_pos = (ratio_candidates(x, n_alm), ratio_candidates(y, n_lms))
    assert lms_pos == ([], []) and alm_pos == ([77], [9])
    assert not any(ratio_candidates(x, n) for n in range(1, n_lms + 1))
    tp, tn = alm_pos[1][0], alm_pos[0][0]
    age = a["age_lms"]
    mean_lo = float(printed_band(age["mean"])[0])
    sd_hi = float(printed_band(age["sd"])[1])
    # With sigma calculated with divisor n, |min minus mean| <= sigma*sqrt(n-1).
    # A displayed sample SD with divisor n-1 allows an even tighter bound.
    minimum_age = mean_lo - sd_hi * sqrt(age["n"] - 1)
    assert minimum_age > 18
    controls = []
    for c in a["positive_controls"]:
        k, n = c["k"], c["n"]
        allowed = ratio_candidates(c["published_percent"], n)
        assert allowed == [k]
        controls.append({**c, "reproduced_percent": pcent(F(k, n))})
    eers = {k: ratio_candidates(v, n_lms) for k, v in a["other_print_sensitivities"].items()}
    assert eers == {"EER":[11], "MCER":[11]}
    return {
        "LMS_positive_candidates_Se_Sp": lms_pos,
        "ALM_positive_candidates_Se_Sp": alm_pos,
        "LMS_positive_madc_Se_on_any_subset_n_at_most_12": [],
        "relabelled_candidate_when_LMS_positive_TP_FN_TN_FP": [tp, n_lms - tp, tn, n_alm - tn],
        "relabelled_candidate_when_LMS_positive_Se_Sp_percent": [pcent(F(tp,n_lms)), pcent(F(tn,n_alm))],
        "relabelled_candidate_pp_between_Se_and_Sp": pcent(F(tn,n_alm)-F(tp,n_lms)),
        "LMS_sample_age_mean_lower_SD_upper": [mean_lo, sd_hi],
        "conditional_lower_bound_years_any_LMS_using_population_SD_convention": round(minimum_age, 9),
        "favorable_rate_max_percent_below_100_for_LMS_12_or_less": pcent(F(n_lms - 1, n_lms)),
        "nearby_LMS_sensitivity_rate_numerator_controls": eers,
        "direct_print_count_percentage_controls": controls,
    }

def model_rates(a, citation):
    m = a["same_score_point_print_percent"]
    total = sum(a["overall_pathology_groups"].values())
    n_negative = a["overall_pathology_groups"]["ALM"]
    n_positive = a["overall_pathology_groups"]["uterine_sarcoma"]
    assert m == citation
    for n in range(1, n_negative + 1):
        assert not ratio_candidates(m["Sp"], n)
    minimal_n = next(n for n in range(1, 10001) if ratio_candidates(m["Sp"], n))
    assert minimal_n == 667 and ratio_candidates(m["Sp"], minimal_n) == [666]
    assert not ratio_candidates(m["Se"], n_positive)
    assert not ratio_candidates(m["Acc"], total)
    def probability_from_odds(odds):
        return odds / (1 + odds)
    def ppv_path(se, sp, ppv):
        return probability_from_odds(ppv * (1-sp) / (se * (1-ppv)))
    def npv_path(se, sp, npv):
        return probability_from_odds(sp * (1-npv) / (npv * (1-se)))
    def acc_path(se, sp, acc):
        return (sp - acc) / (sp - se)
    def band(fn, target):
        extrema = [fn(s,t,v) for s,t,v in product(
            printed_band(m["Se"],True), printed_band(m["Sp"],True),
            printed_band(m[target],True))]
        return min(extrema), max(extrema)
    ppv_band = band(ppv_path, "PPV")
    npv_band = band(npv_path, "NPV")
    acc_band = band(acc_path, "Acc")
    assert ppv_band[1] < npv_band[0] and npv_band[1] < acc_band[0]
    center = {key: F(v) / 100 for key, v in m.items()}
    return {
      "joint_point_percentages_in_article_and_direct_citing_review": m,
      "specificity_candidates_with_88_negatives": [],
      "specificity_candidates_with_any_n_at_most_88": [],
      "max_specificity_below_100_with_any_n_at_most_88_percent": pcent(F(n_negative-1,n_negative)),
      "smallest_unweighted_specificity_n_for_printed_99_9_percent": minimal_n,
      "smallest_example_TN_total": [666, 667],
      "sensitivity_candidates_at_60_and_accuracy_candidates_at_148": {"Se_at_60": [], "Acc_at_148": []},
      "prevalence_percent_from_same_point_ppv": {"rounded_band":list(map(pcent, ppv_band)), "displayed_centers":pcent(ppv_path(center["Se"],center["Sp"],center["PPV"]))},
      "prevalence_percent_from_same_point_npv": {"rounded_band":list(map(pcent, npv_band)), "displayed_centers":pcent(npv_path(center["Se"],center["Sp"],center["NPV"]))},
      "prevalence_percent_from_same_point_accuracy": {"rounded_band":list(map(pcent, acc_band)), "displayed_centers":pcent(acc_path(center["Se"],center["Sp"],center["Acc"]))},
    }

def main():
    result = {"bi_cn":original_roles(A["bi_cn"]), "bi_ar":model_rates(A["bi_ar"],A["cam_2023_quote_percent"])}
    print(json.dumps(result,ensure_ascii=False,indent=2,sort_keys=True))

if __name__ == "__main__":
    main()
