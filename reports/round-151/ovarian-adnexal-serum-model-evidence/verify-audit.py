#!/usr/bin/env python3
"""Round 151: arithmetic using published aggregate values only."""
from fractions import Fraction as F
from decimal import Decimal
from pathlib import Path
import json
import sys


def rf(q):
    return float(format(q.numerator / q.denominator, ".13g"))


def decimal_match(q, published):
    decimals = len(published.split(".")[1]) if "." in published else 0
    centre = F(published)
    pad = F(1, 2 * 10 ** decimals)
    return centre - pad <= q < centre + pad


def format_percent(q, decimal_places):
    scale = 10 ** decimal_places
    q = 100 * q
    n = (2 * q.numerator * scale + q.denominator) // (2 * q.denominator)
    return f"{Decimal(n) / Decimal(scale):.{decimal_places}f}"


def count_for_rate(n, s):
    return [x for x in range(n + 1) if decimal_match(F(100*x, n), s)]


def binary_metrics(tp, fn, fp, tn):
    return [F(tp, tp+fn), F(tn, tn+fp), F(tp+tn, tp+fp+fn+tn), F(tp, tp+fp), F(tn, tn+fn)]


def count_pairs(ordinal_groups):
    total_p = sum(p for p, _ in ordinal_groups)
    total_n = sum(n for _, n in ordinal_groups)
    twice_wins = 0
    negative_below = 0
    for pos, neg in ordinal_groups:
        twice_wins += (2*negative_below + neg) * pos
        negative_below += neg
    return twice_wins, 2*total_p*total_n


def analyse(d):
    c = d["consensus"]
    u = d["ueland_2011"]
    methods = {}
    for name, row in u["table3"].items():
        n = row["TP"] + row["FN"] + row["FP"] + row["TN"]
        qs = binary_metrics(row["TP"], row["FN"], row["FP"], row["TN"])
        qs.pop(2)
        computed = [format_percent(q, 0) for q in qs]
        assert computed == row["published"]
        methods[name] = {"analysis_n": n, "four_whole_percent_fields": computed, "rates_pct": [rf(100*q) for q in qs],
                         "matches_2024_consensus_four_fields": computed == c["section_2_8_ova1_cited_whole_percent"]}
    out = {"ova1": {"recruited":u["recruited"],"methods":methods,"reference_45_rmi_participants":
                    d["source_named_as_ref_45"]["benign"]+d["source_named_as_ref_45"]["malignant"]}}
    assert methods["clinician_plus_ova1"]["matches_2024_consensus_four_fields"]
    assert not methods["ova1_alone"]["matches_2024_consensus_four_fields"]

    se, sp, lr_pos_print, lr_neg_print, dor_print, sa_print = map(F,c["section_2_4_2_adnex_values"])
    lr_pos = se / (1-sp)
    lr_neg = (1-se) / sp
    lr_neg_alt = lr_pos_print / dor_print
    sp_alt = (lr_pos_print - 1)/(lr_pos_print - lr_neg_alt)
    se_alt = lr_pos_print*(1-sp_alt)
    assert decimal_match(se_alt, "0.95") and decimal_match(sp_alt, "0.78") and decimal_match(lr_neg_alt, "0.06")
    pad = F(1,200)
    odds = lambda x: x/(1-x)
    dor_limits = [odds(se+delta)*odds(sp+delta) for delta in (-pad,pad)]
    out["adnex_metric_labels"] = {
        "dor_limits_if_common_2x2_and_nearest_2_decimals_for_se_sp":[rf(x) for x in dor_limits],
        "published_outside_unit_interval":[k for k,v in zip(c["section_2_4_2_adnex_fields"],c["section_2_4_2_adnex_values"])
                                           if k!="diagnostic_odds_ratio" and not 0 <= F(v) <= 1],
        "plug_in_from_reported_sensitivity_and_specificity":{"lr_plus":rf(lr_pos),"lr_minus":rf(lr_neg),"dor":rf(lr_pos/lr_neg)},
        "one_algebraic_example_compatible_with_displayed_precision_if_relabelled":{
            "sensitivity":rf(se_alt),"specificity":rf(sp_alt),"lr_plus":rf(lr_pos_print),
            "lr_minus":rf(lr_neg_alt),"dor":rf(dor_print),"candidate_sroc_area":rf(sa_print)
        }
    }

    shi = d["shi_2023"]
    m = {}
    target = shi["malignant_threshold_first_positive_grade"]
    for key in ("base","ceus"):
        good = [counts for grade, counts in zip(shi["grade_order"],shi[f"table1_{key}"]) if grade >= target]
        bad = [counts for grade, counts in zip(shi["grade_order"],shi[f"table1_{key}"]) if grade < target]
        tp,fp = map(sum,zip(*good))
        fn,tn = map(sum,zip(*bad))
        rates = binary_metrics(tp,fn,fp,tn)
        w2,N2 = count_pairs(shi[f"table1_{key}"])
        assert all(decimal_match(100*q,s) for s,q in zip(shi[f"table2_{key}"],rates))
        assert decimal_match(F(w2,N2),shi[f"table2_{key}"][-1])
        metrics = [format_percent(q,1) for q in rates] + [shi[f"table2_{key}"][-1]]
        assert metrics == shi[f"table2_{key}"]
        m[key] = {"confusion":{"TP":tp,"FN":fn,"FP":fp,"TN":tn},"auc":rf(F(w2,N2)),
                  "half_tie_ranking_wins":rf(F(w2,2)),"ranking_pairs":N2//2,"display":metrics}
    assert [m[a]["display"][:3] for a in ("base","ceus")] == c["section_3_base_and_ceus_rates"]
    assert m["ceus"]["display"][:3] == c["section_2_6_2_ceus_rates"]
    out["shi_threshold_and_ordinal_roc"] = {"participants":shi["study_participants"],"methods":m,
         "reference_39_other_study":{"participants":d["source_named_as_ref_39"]["participants"],"lesions":d["source_named_as_ref_39"]["lesions"]}}
    iota = d["van_calster_2020"]
    at36 = iota["recruited"]-iota["withdrew_consent"]
    at17 = at36-iota["excluded_nineteen_centres"]
    main = at17-iota["already_in_follow_up"]
    assert at17==iota["after_quality_check_participants"] and main==iota["main_analysis_participants"]
    assert [iota["after_quality_check_centres"],main]==c["section_2_4_2_iota5_main"]
    out["iota5_flow"]={"recruitment":[iota["recruitment_centres"], iota["recruited"]],
        "after_consent_withdrawal":[iota["recruitment_centres"],at36],
        "after_centre_quality_selection":[iota["after_quality_check_centres"],at17],
        "primary_analysis":[iota["after_quality_check_centres"],main]}

    g = d["guo_2015"]
    bounds = {}
    for label, row in g["table2_fig1"].items():
        p,n = g["malignant"],g["benign"]
        tp,tn = row["TP"],row["TN"]
        lower = F(tp*tn,p*n)
        upper = 1-F((p-tp)*(n-tn),p*n)
        area = F(row["auc"])
        cap = area+F(1,2000)
        healthy = g["healthy"]
        feasible_healthy_tn_by_lower_bound = [k for k in range(healthy+1) if F(tp*(tn+k),p*(n+healthy)) < cap]
        bounds[label] = {"ordinary_auc_lower":rf(lower),"ordinary_auc_upper":rf(upper),"publication_rounding_upper_open":rf(cap),
            "gap_lower_minus_publication_centre":rf(lower-area),
            "gap_lower_minus_publication_rounding_upper":rf(lower-cap),
            "same_empirical_roc_excluded_by_bounds": lower>=cap or upper<area-F(1,2000),
            "minimum_additional_healthy_false_positives_to_clear_auc_lower_bound_if_included":
                 healthy-max(feasible_healthy_tn_by_lower_bound, default=-1)}
    assert bounds["HE4"]["same_empirical_roc_excluded_by_bounds"] and bounds["ROMA"]["same_empirical_roc_excluded_by_bounds"]
    assert not bounds["CA125"]["same_empirical_roc_excluded_by_bounds"]
    out["guo_auc_ordering_bounds"] = bounds

    g = d["gong_2019"]
    n = g["benign"]
    p = g["borderline"] + g["epithelial_ovarian_cancer"] + g["non_epithelial_ovarian_cancer"]
    alt = g["results_english_abstract_total"] - n
    target = g["public_english_abstract_sensitivity"]
    tp = [count_for_rate(p,s) for s in target]
    alt_tp = [count_for_rate(alt,s) for s in target]
    tn = [count_for_rate(n,s) for s in g["corroboration_table2_specificity"]]
    assert list(map(len,tp)) == [1]*4 and list(map(len,tn)) == [1]*4
    assert alt_tp == [[],[],[],[]]
    cross = {}
    for j,label in enumerate(g["table2_order"]):
        t, f = tp[j][0], tn[j][0]
        fn,fp=p-t,n-f
        _, _, _, ppv, npv = binary_metrics(t,fn,fp,f)
        assert decimal_match(100*ppv,g["corroboration_table2_ppv"][j])
        check_npv = g["corroboration_table2_npv"][j]
        assert check_npv is None or decimal_match(100*npv,check_npv)
        cross[label]={"TP":t,"TN":f,"FP":fp,"FN":fn,"predicted_ppv_pct":format_percent(ppv,1),"predicted_npv_pct":format_percent(npv,1),
                      "NPV_used_as_source_control":check_npv is not None}
    assert n+p==g["methods_abstract_total"]
    out["gong_abstract_coherence"]={"pathology_total":n+p,"positive_pathology_total":p,"positive_if_n710_and_same_benign":alt,
        "tp_candidates_if_n179":dict(zip(g["table2_order"],alt_tp)),
        "joint_denominator_candidates_between_179_and_188":[k for k in range(alt,p+1) if all(count_for_rate(k,s) for s in target)],
        "corroborating_table2_counts":cross}

    sh = d["shen_2017"]
    assert sum(sh["cohort_by_menopausal_status"][1:])==sh["cohort_by_menopausal_status"][0]==sh["recruited"]-sh["excluded"]
    matches = {}
    for name, n,b,se_s,sp_s in zip(sh["row_order"],sh["cohort_by_menopausal_status"],sh["benign_by_menopausal_status"],sh["reported_se"],sh["reported_sp"]):
        tc=count_for_rate(n-b,se_s)
        nc=count_for_rate(b,sp_s)
        assert len(tc)==len(nc)==1
        matches[name]={"positive":n-b,"benign":b,"TP":tc[0],"TN":nc[0]}
    for k in ("positive","benign","TP","TN"):
        assert matches["all"][k] == matches["premenopausal"][k] + matches["postmenopausal"][k]
    out["shen_positive_controls"] = matches
    return out


def main():
    if sys.argv[1:] == ["--stdin"]:
        data = json.load(sys.stdin)
    elif not sys.argv[1:]:
        data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
    else:
        raise SystemExit("Usage: python3 -I verify-audit.py [--stdin]")
    print(json.dumps(analyse(data), ensure_ascii=False, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
