#!/usr/bin/env python3
# Read published aggregates, test one rounding model exactly, and retain candidate roles.
from fractions import Fraction as Q
from math import erfc, sqrt
from pathlib import Path
from statistics import NormalDist
import json

D = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))

def rounded_interval(label):
    digits = len(label.partition(".")[2])
    half = Q(1, 2 * 10 ** digits)
    return Q(label) - half, Q(label) + half

def is_compatible(metric, label, scale=100):
    lo, hi = rounded_interval(label)
    return lo <= scale * metric <= hi

def possibilities(label, n_min, n_max):
    return [[k, n] for n in range(n_min, n_max + 1) for k in range(n + 1)
            if is_compatible(Q(k,n), label)]

def calc(cells):
    tp, fn, tn, fp = cells
    se, sp = Q(tp,tp+fn), Q(tn,tn+fp)
    return {"se":se, "sp":sp, "ppv":Q(tp,tp+fp), "npv":Q(tn,tn+fn),
            "accuracy":Q(tp+tn,sum(cells)), "balanced_accuracy":(se+sp)/2,
            "lr_plus":se/(1-sp) if sp < 1 else None, "lr_minus":(1-se)/sp if sp else None}

def display(values):
    return {k: None if q is None else {"fraction":str(q), "decimal":round(float(q),9)}
            for k,q in values.items()}

def reference_counts(cells):
    tp, fn, tn, fp = cells
    return [tp+fn, tn+fp]

def collapse(M, positive):
    flag = lambda x: x in positive
    return [sum(M[i][j] for i in range(3) for j in range(3)
                if (flag(i),flag(j)) == outcome)
            for outcome in [(True,True),(True,False),(False,False),(False,True)]]

def main():
    g = D["mother"]["clinical_groups"]
    ad, mci, hc = [g[k] for k in ("mild_probable_ad","amnestic_mci","healthy")]
    n = ad+mci+hc
    acc = {k:possibilities(v,n,n) for k,v in D["mother"]["accuracy_all_three_pct"].items()}
    assert acc == {"pal_total_errors_adjusted":[[47,58]],"cerad_delayed_recall":[[45,58]],"combined_pal_cerad":[[49,58]]}
    expected = [[ad,mci+hc],[ad+mci,hc]]
    case = []
    for row, ref in zip(D["review"]["rows"],expected):
        original = row["cells"]
        tp, fn, tn, fp = original
        transpose = [tp,fp,tn,fn]
        om, tm = calc(original),calc(transpose)
        assert sum(original) == n and reference_counts(original) != ref and reference_counts(transpose) == ref
        assert all(is_compatible(om[k],row[k]) for k in ("se","sp","ppv","npv"))
        assert all(om[k] == tm[nextk] for k,nextk in [("se","ppv"),("sp","npv"),("ppv","se"),("npv","sp")])
        case.append({"endpoint":row["endpoint"],"expected_clinical_pos_neg":ref,
                     "published_cells":original,"published_header_pos_neg":reference_counts(original),
                     "axis_transpose_candidate_cells":transpose,"published_cells_metrics":display(om),
                     "axis_transpose_candidate_metrics":display(tm),
                     "printed_auc_equals_binary_accuracy_at_display":is_compatible(om["accuracy"],row["auc"],1),
                     "printed_auc_equals_hard_label_roc_auc_at_display":is_compatible(om["balanced_accuracy"],row["auc"],1),
                     "printed_lr_plus_matches_stated_cell_order":is_compatible(om["lr_plus"],row["lr_plus"],1),
                     "printed_lr_plus_matches_transpose":is_compatible(tm["lr_plus"],row["lr_plus"],1),
                     "printed_lr_minus_matches_stated_cell_order":None if row["lr_minus"].count(".") != 1 else is_compatible(om["lr_minus"],row["lr_minus"],1)})
    assert [m["printed_lr_plus_matches_stated_cell_order"] for m in case] == [False,True]
    assert case[1]["printed_lr_minus_matches_stated_cell_order"]
    assert [m["printed_auc_equals_binary_accuracy_at_display"] for m in case] == [True,True]
    ca = D["cai"]
    assert all(ca[k] == D["review"]["rows"][1][k] for k in ("se","sp"))
    cgp = {"positive_n_le_mci":possibilities(ca["se"],1,mci),
           "negative_n_le_healthy":possibilities(ca["sp"],1,hc),
           "at_combined_clinical_positive_n":possibilities(ca["se"],ad+mci,ad+mci),
           "at_combined_clinical_negative_n":possibilities(ca["sp"],hc,hc),
           "se_any_n_up_to_mother_n":possibilities(ca["se"],1,n),
           "sp_any_n_up_to_mother_n":possibilities(ca["sp"],1,n)}
    assert cgp == {"positive_n_le_mci":[],"negative_n_le_healthy":[],"at_combined_clinical_positive_n":[],
                   "at_combined_clinical_negative_n":[],"se_any_n_up_to_mother_n":[[31,32]],
                   "sp_any_n_up_to_mother_n":[[21,26],[42,52]]}
    # One fixed three-class classifier, re-collapsed twice. These are hypothetical aggregate solutions.
    # Return only solutions' diagonals, never label an inverse solution as an original table.
    a,b = [r["axis_transpose_candidate_cells"] for r in case]
    ad_diag,hc_diag = a[0],b[2]
    mci_diag = acc["pal_total_errors_adjusted"][0][0]-ad_diag-hc_diag
    diag = [ad_diag,mci_diag,hc_diag]
    s = []
    for a1 in range(ad-ad_diag+1):
        for m0 in range(mci-mci_diag+1):
            for h0 in range(hc-hc_diag+1):
                M = [[ad_diag,a1,ad-ad_diag-a1],[m0,mci_diag,mci-mci_diag-m0],[h0,hc-hc_diag-h0,hc_diag]]
                if collapse(M,{0}) == a and collapse(M,{0,1}) == b:
                    s.append([M[i][i] for i in range(3)])
    assert s == [[18,8,21]]
    ctl = D["review_control_wiley"]
    check = calc(ctl["cells"])
    assert reference_counts(ctl["cells"]) == ctl["clinical_pos_neg"]
    assert all(is_compatible(check[k],ctl[k]) for k in ("se","sp"))
    lee = D["lee"]
    zlo,zhi = [float(x) for x in rounded_interval(lee["z"])]
    plo,phi = [float(x) for x in rounded_interval(lee["p_one_tail"])]
    sf = lambda z: erfc(z/sqrt(2))/2
    bounds = [sf(zhi),sf(zlo)]
    assert phi < bounds[0]
    res = {"mother_three_class_accuracy_candidates":acc,"review_recomputed_metrics":case,
           "cai_ordinary_rate_candidates_with_closed_rounding_boxes":cgp,
           "common_three_class_candidate_count":len(s),"common_three_class_candidate_diagonals":s,
           "wiley_neighboring_published_control":{"reference_pos_neg":ctl["clinical_pos_neg"],"cells":ctl["cells"],"metrics":display(check)},
           "lee_if_standard_normal_right_tail":{"point_p":round(sf(float(lee["z"])),9),
                                               "p_range_from_z_rounding":[round(x,9) for x in bounds],
                                               "printed_p_rounding_range":[plo,phi],
                                               "z_implied_by_printed_point_p":round(NormalDist().inv_cdf(1-float(lee["p_one_tail"])),9)}}
    print(json.dumps(res,ensure_ascii=False,indent=2,sort_keys=True))

if __name__ == "__main__":
    main()
