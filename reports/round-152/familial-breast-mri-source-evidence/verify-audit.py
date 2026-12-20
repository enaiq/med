#!/usr/bin/env python3
"""Reproduce published aggregate arithmetics and specified source substitutions, offline."""
from math import exp, log, sqrt
from pathlib import Path
import json
import sys


def r(x):
    return float(format(x, ".13g"))


def totals(rows):
    return list(map(sum, zip(*rows)))


def rr_summary(theta, se):
    return [r(exp(theta)), r(exp(theta-1.959963984540054*se)), r(exp(theta+1.959963984540054*se))]


def mh_rr(rows):
    m = sum(a*b_n/(a_n+b_n) for a,a_n,b,b_n in rows)
    c = sum(b*a_n/(a_n+b_n) for a,a_n,b,b_n in rows)
    q = sum(((a+b)*a_n*b_n-a*b*(a_n+b_n))/(a_n+b_n)**2 for a,a_n,b,b_n in rows)
    return rr_summary(log(m/c),sqrt(q/(m*c)))


def dl_log_rr(rows):
    effects = [log(a/a_n)-log(b/b_n) for a,a_n,b,b_n in rows]
    variances = [1/a-1/a_n+1/b-1/b_n for a,a_n,b,b_n in rows]
    weights = [1/v for v in variances]
    fixed = sum(w*y for w,y in zip(weights,effects))/sum(weights)
    q = sum(w*(y-fixed)**2 for w,y in zip(weights,effects))
    tau2 = max(0., (q-(len(rows)-1))/(sum(weights)-sum(w*w for w in weights)/sum(weights)))
    w_re = [1/(v+tau2) for v in variances]
    mean = sum(w*y for w,y in zip(w_re,effects))/sum(w_re)
    return {"RR_CI":rr_summary(mean, sqrt(1/sum(w_re))),"tau2":r(tau2),"Q_log_IV":r(q)}


def subs(series, alternative):
    return [alternative.get(name,cells) for name,cells in series.items()
            if name not in alternative or alternative[name] is not None]


def report(d):
    m=d["Ding2023"]
    out={}
    berg=d["Berg2012"]
    n=berg["same_substudy_screened"]
    cancers=berg["same_subset_cancer_counts"]
    assert cancers["K_incremental_MRI_after_mammo_and_US"]==m["figure4"]["breast_cancer"]["Berg"][0]
    assert berg["mammography_only_full_count"]+berg["mammography_shared_positive_with_ultrasound_full_count"]==berg["mammography_positive_full_count"]
    assert berg["same_subset_recall_counts"]["MRI"]==m["figure5"]["recall"]["Berg"][0]
    assert berg["same_subset_recall_counts"]["combined_mammo_MRI"]==m["figure5"]["recall"]["Berg"][2]
    replacements={
        "figure2":[cancers["mammography"],n,cancers["MRI"],n],
        "figure4":[cancers["MRI"],n,cancers["combined_mammo_MRI"],n]
    }
    berg_by_source={}
    for f in ("figure2","figure4"):
        fr=m[f]
        bc=list(fr["breast_cancer"].values())
        two_subtypes=list(fr["DCIS"].values())+list(fr["invasive"].values())
        assert totals(bc)==fr["published_subtotal"]
        assert totals(bc+two_subtypes)==fr["published_grand_total"]
        matches=[k for k in sorted(fr["DCIS"])
                 if all(fr["DCIS"][k][i]+fr["invasive"][k][i]==fr["breast_cancer"][k][i] for i in (0,2))]
        assert all(fr["DCIS"][k][i]==fr["invasive"][k][i]==fr["breast_cancer"][k][i] for k in fr["DCIS"] for i in (1,3))
        berg_base=fr["breast_cancer"]["Berg"]
        berg_new=replacements[f]
        scenarios={"printed_breast_cancer_rows":{},"Podo_omitted":{"Podo":None},
                   "matched_Berg_replacing_them":{"Berg":berg_new},
                   "both_changes":{"Podo":None,"Berg":berg_new}}
        mh_fixed={name:{"totals":totals(rows),"RR_CI":mh_rr(rows)}
                  for name,x in scenarios.items() for rows in [subs(fr["breast_cancer"],x)]}
        out[f]={"published_breast_cancer_subtotal":totals(bc),"DCIS_subtotal":totals(list(fr["DCIS"].values())),
                "invasive_subtotal":totals(list(fr["invasive"].values())),
                "overall_including_subtypes_as_separate_rows":totals(bc+two_subtypes),
                "overall_MH_independent_row_arithmetic":mh_rr(bc+two_subtypes),
                "subtype_denominator_added_again_per_strategy":totals(two_subtypes)[1],
                "same_named_same_denominator_groups_in_both_subtypes":sorted(fr["DCIS"]),
                "two_subtype_numerator_sums_equal_all_cancers_for_both_strategies":matches,
                "MH_sensitivity_unadjusted_for_pairing_or_repeated_rounds":mh_fixed}
        berg_by_source[f]={"Ding_inputs":berg_base,"Berg_matched_same_612":berg_new,
            "Ding_RR":r((berg_base[0]/berg_base[1])/(berg_base[2]/berg_base[3])),
            "matched_marginal_RR":r((berg_new[0]/berg_new[1])/(berg_new[2]/berg_new[3]))}
    out["ACRIN6666_source_roles"]=berg_by_source
    base=m["section_3_2_MRI_crude_events_screenings"]
    a,A,b,B=m["figure4"]["published_subtotal"]
    assert [base[0]-a,base[1]-A]==m["figure2"]["breast_cancer"]["Bigenwald"][2:]
    out["section_3_2_rate_difference"]={"MRI_added_row_that_is_absent_from_figure4":[base[0]-a,base[1]-A],
        "text_MRI_per_1000":r(1000*base[0]/base[1]),"figure4_MRI_per_1000":r(1000*a/A),"figure4_combined_per_1000":r(1000*b/B),
        "text_arithmetic_difference_per_1000":r(1000*(b/B-base[0]/base[1])),
        "figure4_subtotal_crude_difference_per_1000":r(1000*(b/B-a/A))}
    p=d["Podo2002"]
    out["Podo_citation"]={"primary_early_phase_participants_and_all_cancers":[p["participants"],p["breast_cancers_total"]],
        "Ding_screen_and_cancer_numbers_for_citation":[m["Podo_table1_screen_units"],m["figure2"]["breast_cancer"]["Podo"][0],
           m["figure2"]["breast_cancer"]["Podo"][2],m["figure4"]["breast_cancer"]["Podo"][2]],
        "primary_screen_detected_mammo_MRI":[p["cancers_mammography"],p["cancers_MRI"]],
        "Ding_combined_over_all_primary_cancers":r(m["figure4"]["breast_cancer"]["Podo"][2]/p["breast_cancers_total"])}

    l=d["Leach2005"]
    mg=l["detected_in_mammo_only"]+l["detected_in_both"]
    mr=l["detected_in_mri_only"]+l["detected_in_both"]
    either=mr+l["detected_in_mammo_only"]
    detected = [mg,mr,either]
    assert detected==m["Leach_table1_cancer_count_order_mammo_MRI_dual"]
    original_pos=[a+b for a,b in zip(detected,l["false_positive"])]
    printed=m["Leach_table1_positive_count_order_mammo_MRI_dual"]
    assert original_pos[:2]==printed[:2] and original_pos[2]>printed[2]
    out["MARIBS"]={"paired_screenings":l["paired_screenings"],"single_strategy_and_either_cancers":detected,
        "original_screen_positive_totals":original_pos,"Ding_screen_positive_totals":printed,
        "original_specificities_pct":[r(100*(1-x/l["source_negative_screenings"])) for x in l["false_positive"]],
        "positive_screen_rates_pct":[r(100*x/l["paired_screenings"]) for x in original_pos],
        "false_negative_cancers":[either+l["interval"]-x for x in detected],
        "combined_missing_positive_screens_in_Ding":original_pos[2]-printed[2],
        "minimum_union_using_Ding_published_marginals":printed[1]+detected[2]-detected[1],
        "added_positive_screens_in_source":original_pos[2]-original_pos[1]}
    k=m["Kriege_table1_positive_count_order_mammo_MRI_dual"]
    kt=m["Kriege_table1_cancer_count_order_mammo_MRI_dual"]
    min_k=k[1]+kt[2]-kt[1]
    assert k[2]<k[1]<min_k
    out["Kriege_bound_if_either_positive_same_visit_score_cutoff"]={"mri_to_dual_printed_positives":[k[1],k[2]],
        "mri_to_dual_printed_detected_cancers":[kt[1],kt[2]],"minimum_dual":min_k,"deficit_below_bound":min_k-k[2]}

    f=m["figure5"]["recall"]
    assert totals(list(f.values()))==m["figure5"]["published_total"]
    lpos=f["Leach"].copy()
    lpos[2]=original_pos[2]
    out["figure5_recall_same_published_meta_inputs_except_specified_single_changes"]={
        "count_comparison":[f["Leach"],lpos],
        "Leach_printed_vs_source_marginal_RR":[r(f["Leach"][0]/f["Leach"][2]),r(lpos[0]/lpos[2])],
        "original":dl_log_rr(list(f.values())),
        "Leach_source_positive_screen_substitution":dl_log_rr(subs(f,{"Leach":lpos})),
        "Leach_source_and_exclude_questioned_Kriege":dl_log_rr(subs(f,{"Leach":lpos,"Kriege":None})),
        "model":"ordinary DerSimonian-Laird inverse-variance log-RR; screens treated as if independent for descriptive sensitivity only"}
    ch=d["Chiarelli2020"]
    assert m["results_total_description"]==sum(m["results_three_counts_described"])
    m_ch=m["figure2"]["breast_cancer"]["Chiarelli"]
    c_ch=m["figure4"]["breast_cancer"]["Chiarelli"]
    assert m_ch == [ch["cancers_mammography"],ch["screening_episodes"],ch["cancers_MRI"],ch["screening_episodes"]]
    assert c_ch == [ch["cancers_MRI"],ch["screening_episodes"],ch["cancers_either"],ch["screening_episodes"]]
    out["non_disjoint_detections"]={"Ding_arithmetic_summing_detection_marginals_across_three_modalities":sum(m["results_three_counts_described"]),
        "MARIBS_stratified_sum_vs_union_in_same_1881":[sum(detected),detected[-1]],
        "Chiarelli_stratified_sum_vs_union_in_same_20053":[ch["cancers_mammography"]+ch["cancers_MRI"]+ch["cancers_either"],ch["cancers_either"]],
        "Chiarelli_both_positive_detected":ch["cancers_mammography"]+ch["cancers_MRI"]-ch["cancers_either"]}

    f=d["FaMRIsc2019"]
    out["FaMRIsc_outcome_roles"]={"screen_detected_cases_per_1000_randomized":[r(1000*x/n) for x,n in zip(f["cancer_detections"],f["random_allocations"])],
        "registered_breast_cancer_deaths_total":sum(f["registered_breast_cancer_deaths"]),
        "breast_cancer_deaths_in_randomized_groups":f["randomized_breast_cancer_deaths"]}
    costs=d["Griebsch2006"]
    out["MARIBS_CostSubgroups"]={"GBP_per_additional_cancer":costs["incremental_GBP_per_additional_detected_cancer"],
        "BRCA1_additional_detections_combined_beyond_MRI":costs["BRCA1_cancer_count_order_mammo_MRI_dual"][2]-costs["BRCA1_cancer_count_order_mammo_MRI_dual"][1],
        "BRCA2_additional_detections_combined_beyond_MRI":costs["BRCA2_cancer_count_order_mammo_MRI_dual"][2]-costs["BRCA2_cancer_count_order_mammo_MRI_dual"][1]}
    return out


def main():
    if sys.argv[1:] == ["--stdin"]:
        x=json.load(sys.stdin)
    elif not sys.argv[1:]:
        x=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
    else:
        raise SystemExit("Usage: python3 -I verify-audit.py [--stdin]")
    print(json.dumps(report(x), ensure_ascii=False, indent=2, sort_keys=True))


if __name__=="__main__":
    main()
