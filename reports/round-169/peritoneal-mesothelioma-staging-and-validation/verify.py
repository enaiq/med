#!/usr/bin/env python3
"""Offline aggregate-only checks of five papers on peritoneal mesothelioma."""
import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

Z_95 = 1.959963984540054
# Du 2023, print p403 (comparison as described in abstract; three-decimal limits).
DU = (
    ("exposure_history", "2.3", ".233", ".806", ".008"),
    ("PCI_ge_25", "2.9", ".200", ".612", "<.001"),
    ("Ki67_gt_10_percent", "5.90", ".072", ".401", "<.001"),
)
# Yan 2011 Table 1 and Abstract / Results T-factor.
YAN_TABLE = ((1,10,54), (11,20,106), (21,30,81), (31,39,53))
YAN_TEXT = ((1,10), (11,20), (21,30), (30,39))

def render(value):
    return {"exact": str(value), "decimal": round(float(value), 12)}

def r(value):
    return round(float(value), 12)

def window(s):
    d = len(s.split(".")[-1]) if "." in s else 0
    p = F(s)
    d = F(1, 2*10**d)
    return p-d, p+d

def mid_wald(lo, hi):
    beta = (math.log(lo)+math.log(hi))/2
    se = (math.log(hi)-math.log(lo))/(2*Z_95)
    return dict(log_beta=r(beta), se=r(se), point=r(math.exp(beta)),
                p_two_sided=r(math.erfc(abs(beta/se)/math.sqrt(2))))

def hr_checks():
    out = {}
    for name, reported_point, low, high, p_print in DU:
        pl, ph = window(reported_point)
        ll, lh = window(low)
        hl, hh = window(high)
        lo, hi = [float(F(x)) for x in (low,high)]
        direct_center = mid_wald(lo,hi)
        inv_lo, inv_hi = 1/hi, 1/lo
        inverse_center = mid_wald(inv_lo,inv_hi)
        inv_center_window = [1/math.sqrt(float(lh*hh)),1/math.sqrt(float(ll*hl))]
        assert float(pl)>float(hh)
        assert max(inv_center_window[0],float(pl))<min(inv_center_window[1],float(ph))
        if float(pl) <= inverse_center["point"] < float(ph):
            witness_low,witness_high=F(low),F(high)
        else:
            witness_point=F(reported_point)
            witness_high=F(high)
            witness_low=1/(witness_point**2*witness_high)
        assert ll <= witness_low < lh and hl <= witness_high < hh
        witness = mid_wald(1/float(witness_high),1/float(witness_low))
        assert float(pl)<=witness["point"]<float(ph)
        wp=witness["p_two_sided"]
        assert (wp<.001 if p_print=="<.001" else .0075<=wp<.0085)
        out[name] = dict(printed_point=reported_point, printed_interval=[low,high],
                         printed_p=p_print, interval_for_reverse_comparison=[r(inv_lo),r(inv_hi)],
                         direct_log_wald_center=direct_center, reverse_log_wald_center=inverse_center,
                         reverse_center_bounds_from_print_precision=list(map(r, inv_center_window)),
                         higher_risk_direction_log_wald_witness={
                             "lower_risk_direction_unrounded_interval":list(map(render,[witness_low,witness_high])),
                             **witness})
    return out

def du_ca125():
    numerator,n = 58,100
    p = F(".59")
    wanted = [d for d in range(numerator,n+1) if p-F(1,200) <= F(numerator,d) < p+F(1,200)]
    assert wanted == [98,99]
    return {"discussion_denominator":n,"numerator":numerator,
            "discussion_rate":render(F(numerator,n)),"abstract_rate":.59,
            "compatible_denominators_up_to_100_if_round_to_integer_percent":wanted}

def stage_options(i, bounds):
    return [x for x,(lo,hi) in enumerate(bounds,1) if lo<=i<=hi]

def stage_from_t(t,n,m):
    if n or m or t==4:
        return 3
    return 1 if t==1 else 2

def stage_checks():
    table=[(a,b) for a,b,c in YAN_TABLE]
    text=[stage_options(i,YAN_TEXT) for i in range(1,40)]
    assert [i for i in range(1,40) if len(text[i-1]) != 1] == [30]
    assert all(len(stage_options(i,table))==1 for i in range(1,40))
    assert sum(c for _,_,c in YAN_TABLE)==294
    ranked=[dict(pci=30,n=n,m=m,
                 clinical_stage_from_table1=[stage_from_t(t,n,m) for t in stage_options(30,table)],
                 clinical_stage_from_prose=sorted({stage_from_t(t,n,m) for t in stage_options(30,YAN_TEXT)}))
            for n,m in [(0,0),(0,1),(1,0),(1,1)]]
    return dict(source_table1=YAN_TABLE, prose_and_later_reported_bounds=YAN_TEXT,
                ambiguous_pci_scores=[30], consequences_for_same_pci_n_m=ranked,
                published_du_stage_totals=[10,45,45], shared_stage_counts_from_public_pathology_margins=[6+4,38+7,35+10],
                frontiers_2022_regions=13, frontiers_2022_region_maximum=3,
                maximum_of_13_region_average=3, maximum_of_13_region_sum=13*3)

def stage_sample_and_guideline():
    total, complete, bad_pci, bad_follow = 405,294,110,4
    union = total-complete
    overlaps_if_other_reasons_allowed=[a for a in range(bad_follow+1) if bad_pci+bad_follow-a<=union]
    assert overlaps_if_other_reasons_allowed == [3,4]
    counts = dict(parent=405, followup=401, received_reported_treatment_component=372,
                  median_os_months=53, five_year_os=.47)
    subgroup=dict(analysed=294, median_os_months=67, five_year_os=.52)
    return {
        "yan_2009_registry":counts, "yan_2011_staging_subset":subgroup,
        "actual_component_proportion_in_2009":render(F(372,405)),
        "residual_n_without_component_in_2009":33,
        "staging_parent_minus_analysed":union, "missing_PCI":bad_pci,
        "missing_followup":bad_follow,
        "staging_missing_overlap_if_those_are_exhaustive":bad_pci+bad_follow-union,
        "staging_missing_overlap_if_other_reasons_possible":overlaps_if_other_reasons_allowed,
        "stage_model_complete_case_n_upper_bound_if_cc_missing_is_excluded":294-82,
        "ars_referenced_publication":"10.1002/cncr.25640",
        "ars_numbers_match_doiregistry":"10.1200/JCO.2009.23.9640",
        "cc_exact_boundary_comparison":{
            "yan_cc1_upper_mm":2.5,"ars_table7_ccr_gt_1_lower_exclusive_mm":20,
            "ratio_mm":render(F(20)/F("2.5")), "illustrative_size_mm":5,
            "yan_cc_category_for_5mm_without_other_grouping":"CC-2",
            "ars_5mm_is_above_20mm":False
        }
    }

def su_bn():
    ntrain,ntest,known=107,47,44
    correct=14+18
    p = F(".727")
    near=lambda q: p-F(1,2000) <= q < p+F(1,2000)
    all_grids=[(a,b) for b in range(1,ntest+1) for a in range(b+1) if near(F(a,b))]
    assert all_grids==[(8,11),(16,22),(24,33),(32,44)]
    observed=[23,21]
    inferred_matrix_rows_observed=[[14,9],[3,18]]
    assert [sum(row) for row in inferred_matrix_rows_observed] == observed
    predicted = [sum(col) for col in zip(*inferred_matrix_rows_observed)]
    assert predicted == [17,27] and sum(predicted)==known
    return {
        "random_split_train_test": [ntrain,ntest],
        "test_with_prediction":known,"test_without_prediction":ntest-known,
        "model_correct_with_predictions":correct,
        "accuracy_among_those_given_predictions":render(F(correct,known)),
        "accuracy_counting_unclassified_as_unsuccessful":render(F(correct,ntest)),
        "accuracy_bound_if_eventual_accuracy_of_three_unclassified_unknown":
            [render(F(correct,ntest)),render(F(correct+ntest-known,ntest))],
        "all_accuracy_grids_at_most_47_matching_72_7_percent":all_grids,
        "reported_status_margins":observed,"reported_direction_denominators":predicted,
        "matrix_compatibility_if_23_21_observed_and_two_correct_counts_share_one_matrix":
            inferred_matrix_rows_observed,
        "condition_on_predictions_cited_in_text":[render(F(14,17)),render(F(18,27))],
        "condition_on_actual_status_under_the_same_matrix":[render(F(14,23)),render(F(18,21))],
        "published_percentage_pair":[82.3,66.7],
        "ordinary_one_decimal_percentage_pair_from_14_over_17_and_18_over_27":[82.4,66.7],
    }

def make():
    return dict(du_hr=hr_checks(),du_ca125=du_ca125(),su_test=su_bn(),
                pci_staging=stage_checks(),yan_and_ars=stage_sample_and_guideline())

if __name__ == "__main__":
    result = json.dumps(make(), indent=2, ensure_ascii=False, sort_keys=True) + "\n"
    if sys.argv[1:] == ["--check"]:
        baseline = Path(__file__).with_name("results.json").read_text(encoding="utf-8")
        if result != baseline:
            raise SystemExit("generated and frozen results differ")
        print("MATCH results.json")
    else:
        print(result, end="")
