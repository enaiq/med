#!/usr/bin/env python3
"""Public aggregates: audit binary diagnostic directions and rounding."""
import json
from fractions import Fraction
from math import erfc, sqrt
from pathlib import Path


def show(x):
    return round(float(x), 12)


def allowed(n, printed, scale):
    # Half-unit closed window, so a tied last digit cannot manufacture a contradiction.
    if not n:
        return range(0)
    q = 2 * scale
    return range(max(0, ((2 * printed - 1) * n + q - 1) // q),
                 min(n, ((2 * printed + 1) * n) // q) + 1)


def ratios(c):
    tp, fn, fp, tn = c
    return {"accuracy": (tp + tn, sum(c)), "sensitivity": (tp, tp + fn),
            "specificity": (tn, tn + fp), "ppv": (tp, tp + fp), "npv": (tn, tn + fn)}


def pct(c):
    return {k: show(Fraction(a,b)*100) if b else None for k,(a,b) in ratios(c).items()}


def fits(p, n, conditions):
    if p <= 0 or n <= 0:
        return []
    cells = []
    for tp in allowed(p,*conditions["sensitivity"]):
        for tn in allowed(n,*conditions["specificity"]):
            c = [tp,p-tp,n-tn,tn]
            rs = ratios(c)
            if all(rs[k][0] in allowed(rs[k][1],*v) for k,v in conditions.items()):
                cells.append(c)
    return cells


def chi_sq_2x2(a, b, c, d):
    return Fraction((a+b+c+d)*(a*d-b*c)**2,(a+b)*(c+d)*(a+c)*(b+d))


def chi_df1_p(x):
    return erfc(sqrt(float(x) / 2))


def prevalence(s, t, a):
    return (a-t)/(s-t)


def main():
    x = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
    de, re, sh = (x[k] for k in ("deng_2021","ren_2019","aip_guideline"))
    order = ["PDAC","MFCP"]
    published = [sum(v[k] for v in de["cohorts"].values()) for k in order]
    n = sum(published)
    rr = de["radiologists_119_print"]
    all_fit = [c for p in range(1,n) for c in fits(p,n-p,rr)]
    assert all_fit == [[89,16,7,7]]
    wrong_axis = all_fit[0]
    transposed = [wrong_axis[i] for i in (0,2,1,3)]
    assert [sum(transposed[:2]),sum(transposed[2:])] == published
    model = {}
    for s, rows in de["table4"].items():
        group = de["cohorts"][s]
        p,q = [group[k] for k in order]
        g = model[s] = {}
        for k,m in rows.items():
            conditions = dict(zip(("sensitivity","specificity"), [(v,de["table4_rate_scale"]) for v in m]))
            g[k] = {"PDAC_positive":fits(p,q,conditions), "MFCP_positive":fits(q,p,conditions)}
    assert model["test"]["T1WI"] == {"PDAC_positive":[], "MFCP_positive":[[10,0,12,33]]}
    assert sum(bool(v["PDAC_positive"]) for rows in model.values() for v in rows.values()) == 9
    assert sum(bool(v["MFCP_positive"]) for rows in model.values() for v in rows.values()) == 1
    a = de["cohorts"]["training"]
    b = de["cohorts"]["test"]
    class_chi = chi_sq_2x2(a["PDAC"],a["MFCP"],b["PDAC"],b["MFCP"])
    intervals = []
    for k in de["pearson_in_text"]:
        c = k["chi2"]
        intervals.append({"where":k["where"], "chi2_print":c,"p_print":k["p"],
                          "df1_P":show(chi_df1_p(c)),
                          "df1_P_outer_3_digit_chi2_window":[show(chi_df1_p(c+.0005)),show(chi_df1_p(c-.0005))]})

    re_conditions = lambda v: dict(zip(re["published_rate_order"], [(u,re["rate_scale"]) for u in v]))
    re_out = {}
    for label,key,groups in (
            ("table4","table4",re["published_all"]),
            ("internal_text","internal_text",re["published_internal_selected"])):
        re_out[label] = {}
        for k,v in re[key].items():
            d = re_conditions(v)
            p,q = [groups[k] for k in order]
            out = {}
            for pos,ab in zip(order,[(p,q),(q,p)]):
                out[pos] = {
                    "any_sensitivity_specificity_matrices":fits(*ab,{k:d[k] for k in ("sensitivity","specificity")}),
                    "any_all_rate_matrices":fits(*ab,d)
                }
            midpoint_gap = min(v[0],v[1])-v[2]
            out["accuracy_below_both_rate_min_distance_percentage_points_with_rounding"] = max(0,midpoint_gap-1)
            re_out[label][k] = out
    assert re_out["table4"]["Model1"]["accuracy_below_both_rate_min_distance_percentage_points_with_rounding"] == 4
    assert re_out["internal_text"]["arterial"]["accuracy_below_both_rate_min_distance_percentage_points_with_rounding"] == 5
    assert all(not re_out["table4"]["combined"][tag]["any_sensitivity_specificity_matrices"] for tag in order)

    f,p = [sh["quoted_participant_totals"][tag] for tag in ("focal_AIP","PDAC")]
    total = f + p
    m = sh["metric_scale"]
    s,t,a = sh["printed"]
    half = Fraction(1,2*m)
    sf,tf,af = [Fraction(u,m) for u in (s,t,a)]
    pmin,pmax = prevalence(sf+half,tf+half,af-half),prevalence(sf-half,tf-half,af+half)
    positive_prevalence = Fraction(f,total)
    keep_ratio = sf * positive_prevalence + tf * (1-positive_prevalence)
    nmin,nmax = Fraction(f)/pmax,Fraction(f)/pmin
    totals = [n for n in range(f+1, total+1) if nmin <= n <= nmax]
    sh_out = {
       "sensitivity_numerators_if_denominator_42":list(allowed(f,s,m)),
       "specificity_numerators_if_denominator_334":list(allowed(p,t,m)),
       "accuracy_numerators_if_denominator_376":list(allowed(total,a,m)),
       "three_rate_implied_aip_share_percent_bounds":[show(v*100) for v in (pmin,pmax)],
       "aip_share_of_total_selected_percent":show(positive_prevalence*100),
       "weighted_accuracy_using_printed_Se_Sp_and_full_nominal_class_share_percent":[show((keep_ratio+u)*100) for u in (-half,Fraction(0),half)],
       "hypothetical_totals_if_42_positive_and_three_rates_share_matrix":totals,
       "applicable_specificity_numerators_with_42_positive_and_three_rate_share":[list(allowed(n-f,t,m)) for n in totals]
    }
    assert totals == [83] and not sh_out["applicable_specificity_numerators_with_42_positive_and_three_rate_share"][0]
    out = {
       "cells_order":["TP","FN","FP","TN"],
       "deng_2021":{
           "published_pathology_PDAC_MFCP":published,
           "five_rate_matrices_assume_same_119_unknown_reference_split":all_fit,
           "published_five_rate_reproduction_percent":pct(wrong_axis),
           "reference_split_implied_by_literal_five_rates":[sum(wrong_axis[:2]),sum(wrong_axis[2:])],
           "prediction_split_implied_by_literal_five_rates":[wrong_axis[0]+wrong_axis[2],wrong_axis[1]+wrong_axis[3]],
           "axis_transpose_candidate":transposed,
           "axis_transpose_candidate_rates_percent":pct(transposed),
           "axis_transpose_same_accuracy":ratios(transposed)["accuracy"]==ratios(wrong_axis)["accuracy"],
           "model_table_4":model,
           "p_check_status":intervals,
           "quoted_case_mix_pearson_positive_control":[show(class_chi),show(chi_df1_p(class_chi))]
        },
        "ren_2019":re_out,
        "guideline":sh_out,
        "deng_reference31_combined_ren_rates_match":de["cited_ren_31_combined_sensitivity_specificity"]==re["table4"]["combined"][:2]
    }
    print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))


if __name__ == "__main__":
    main()
