#!/usr/bin/env python3
"""Reproduce clinical aggregate checks with Python's standard library, offline."""
from argparse import ArgumentParser
from fractions import Fraction as F
from math import comb, exp, log, log10, sqrt
from pathlib import Path
import json

THRESHOLDS = ["0.50", "0.55", "0.60", "0.65", "0.70", "0.75", "0.80"]
TABLE_WANG_2022 = [
    [["75.0","75.0","76.8","78.6","78.6","80.4","76.8"],
     ["83.8","83.8","83.8","81.1","78.4","78.4","73.0"],
     ["57.9","57.9","63.2","73.7","78.9","84.2","84.2"]],
    [["75.0","78.6","82.1","83.9","80.4","80.4","82.1"],
     ["83.8","83.8","83.8","83.8","78.4","78.4","75.7"],
     ["57.9","68.4","78.9","84.2","84.2","84.2","94.7"]],
    [["78.6","76.8","80.4","85.7","85.7","83.9","80.4"],
     ["86.5","83.8","83.8","83.8","83.8","81.1","73.0"],
     ["63.2","63.2","73.7","89.5","89.5","89.5","94.7"]]
]


def show(x, d=9):
    return round(float(x), d)


def bins(k, n, v, scale=100, places=1):
    pad = F(1, 2 * 10**places)
    return F(v)-pad <= scale * F(k,n) < F(v)+pad


def candidates(n, v, scale=100, places=1):
    return [k for k in range(n+1) if bins(k,n,v,scale,places)]


def wang_2025():
    m, n = 64, 42
    center = 51
    # Even allowing arbitrary mean rounding, SSE around the actual mean
    # cannot exceed the sum of squares around the fixed central age 51.
    printed_sd_lower = F("11.5")
    sq_inside = (62-center)**2
    sq_edge = (63-center)**2
    lower_budget = (m-1)*printed_sd_lower**2
    minimal_extreme_count = next(k for k in range(m+1)
        if k*sq_edge+(m-k)*sq_inside >= lower_budget)
    return {"cases_positive_negative": [m,n], "lesions":132,
            "patient_grid_TP":candidates(m,"78.1"),
            "patient_grid_TN":candidates(n,"83.3"),
            "accuracy_for_the_patient_grid":show(F(85,106)),
            "higher_grade_reported_age_min_max_mean_SD":[39,63,51,12],
            "conditional_minimum_age_endpoints_if_integer_full_group":minimal_extreme_count,
            "sample_SD_upper_from_age_range_only":show(12*sqrt(F(64,63)))}


def prism():
    rich = ["0.92","0.89","0.87"]
    clinical = ["0.77","0.80","0.71"]
    diff = [F(x)-F(y) for x,y in zip(rich,clinical)]
    return {
        "group_order":["training","same_center_later_validation","outside_hospital_test"],
        "group_n":[244,106,57],
        "AUC_PNET_PRISM":[float(x) for x in rich],
        "AUC_clinical_model":[float(x) for x in clinical],
        "AUC_delta_centers":[show(x) for x in diff],
        "AUC_delta_symmetric_rounding_envelopes":[[show(x-F(".01")),show(x+F(".01"))] for x in diff],
        "abstract_delta_range":[.15,.22],
        "NRI_results":[.406,.127,.318],
        "NRI_results_P":["<.001",".030",".070"],
        "abstract_nri_range":[.318,.406],
        "printed_lambda_and_log_lambda":[.0069,-2.673],
        "log_of_printed_lambda":[show(log(.0069)),show(log10(.0069))],
        "exp_of_printed_log_lambda":show(exp(-2.673)),
        "exp_over_printed_lambda":show(exp(-2.673)/.0069)
    }


def table_wang_2022():
    m,n = 37,19
    result = {}
    for g,(acc,sen,spe) in enumerate(TABLE_WANG_2022,start=1):
        out = {}
        for t,a,s,p in zip(THRESHOLDS,acc,sen,spe):
            (tp,) = candidates(m,s)
            (tn,) = candidates(n,p)
            assert bins(tp+tn,m+n,a)
            out[t]=[tp,n-tn,m-tp,tn]   # TP FP FN TN
        for x,y in zip(THRESHOLDS,THRESHOLDS[1:]):
            assert out[x][0]>=out[y][0] and out[x][3]<=out[y][3]
        result[f"group{g}"]=out
    return result


def mass(N,p):
    return [comb(N,k)*p**k*(1-p)**(N-k) for k in range(N+1)]


def boot_theory(table):
    # Candidate G2 at two thresholds; no patient-level scores are used.
    m,n=37,19
    low=m-table["group2"]["0.50"][0]
    high=table["group2"]["0.80"][0]
    between=table["group2"]["0.80"][3]-table["group2"]["0.50"][3]
    assert (low,high,between)==(6,28,7)
    block=20
    width=F(".017")
    top_two=sum(sorted(mass(block,F(high,high+low)),reverse=True)[:2])
    projection_sse_min=F(high*low,high+low)*F(between,n)**2
    se=sqrt(projection_sse_min/(m*(m-1)))
    pK=mass(m+n,F(m,m+n))
    fields={}
    for mode,k_prob in {
        "stratified_fixed_class_sizes":[(m,F(1))],
        "IID_56_draws_given_both_classes":list(enumerate(pK))[1:-1]
        }.items():
        event=F(0)
        for K, weight in k_prob:
            N=m+n-K
            enough_positions=sum(mass(K,F(high+low,m))[block:])
            enough_gap_negatives=sum(pm for J,pm in enumerate(mass(N,F(between,n)))
                                      if 2*F(J,K*N)>width)
            event += weight * enough_positions * enough_gap_negatives
        event/=sum(weight for _,weight in k_prob)
        upper=1-event*(1-top_two)
        # Type-7 2.5% and 97.5% quantiles enclose ranks 4..97;
        # union over which of the 100 draws is the first of an eligible window.
        scan100=min(F(1),100*sum(mass(99,upper)[93:]))
        fields[mode]={"block_and_gap_event_probability":show(event,12),
                      "any_width_0_017_window_probability_upper":show(upper,12),
                      "IID_100_any_window_contains_94_upper":float(f"{float(scan100):.10g}")}
    return {"positive_low_high_and_negative_middle":[low,high,between],
            "selected_positions":block,
            "maximum_conditional_top_two_rank_mass":show(top_two,12),
            "DeLong_SE_lower_same_full_cohort_fixed_scores":show(se,12),
            "DeLong_linear95_halfwidth_lower":show(1.95996398454*se,12),
            "outward_rounding_interval_width_used":show(width),
            "conditional_population_bootstrap":fields}


def meta(table):
    row=[31,2,6,17]
    match=[(group,t) for group,d in table.items() for t,r in d.items() if row==r]
    assert match==[("group3","0.65"),("group3","0.70")]
    return {
        "wang_extraction_TP_FP_FN_TN":row,
        "original_displayed_table4_exact_matches":match,
        "group2_TN_at_or_below_0_75_upper":table["group2"]["0.75"][3],
        "group2_TP_above_0_75_upper":table["group2"]["0.75"][0],
        "group2_selected_AUC_CI":[.875,.867,.883],
        "group3_candidate_AUC_CI":[.879,.869,.889],
        "meta_AUC_CI":[.88,.87,.89],
        "bian_CT_table1_n_by_label":[52,50],
        "bian_CT_table2_TP_FP_FN_TN":[49,19,3,33],
        "bian_CT_confusion_row_total":49+19+3+33,
        "bian_CT_displayed_specificity_compatible_TN_counts_if_N50":candidates(50,".63",1,2),
        "bian_CT_displayed_AUC_CI":[.86,.84,.85],
        "bian_CT_IF_retain_TN33_at_N50_specificity":show(F(33,50)),
        "bian_CT_IF_retain_FP19_at_N50_specificity":show(F(31,50))
    }


def main():
    p=ArgumentParser()
    p.add_argument("--check",action="store_true")
    opt=p.parse_args()
    table=table_wang_2022()
    out={"domestic_Wang_2025":wang_2025(), "PRISM_Li_2026":prism(),
         "West_China_Wang_2022_fixed_thresholds_TP_FP_FN_TN":table,
         "West_China_Wang_2022_conditional_CI_check":boot_theory(table),
         "meta_Liu_2024":meta(table)}
    if opt.check:
        saved=json.loads(Path(__file__).with_name("results.json").read_text(encoding="utf-8"))
        assert json.loads(json.dumps(out))==saved
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))


if __name__=="__main__":
    main()
