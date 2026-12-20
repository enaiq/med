#!/usr/bin/env python3
"""Recompute published aggregate forest rows and input-scope checks offline."""
import json
import math
from pathlib import Path
from statistics import NormalDist

DATA = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
C = DATA["campo"]
z = NormalDist().inv_cdf(.975)


def triple(x, se, transform):
    return [transform(x), transform(x - z * se), transform(x + z * se)]


def endpoint(row, kind, lr_minus_variance="own"):
    vals = [row[key] for key in ("tp", "fn", "tn", "fp")]
    if 0 in vals:
        vals = [x + C["continuity_correction"] for x in vals]
    a, b, c, d = vals
    vp = 1 / a - 1 / (a + b) + 1 / d - 1 / (c + d)
    vn = 1 / b - 1 / (a + b) + 1 / c - 1 / (c + d)
    if kind == "lr_plus":
        return math.log((a / (a + b)) / (d / (c + d))), vp
    if kind == "lr_minus":
        return math.log((b / (a + b)) / (c / (c + d))), vp if lr_minus_variance == "plus" else vn
    if kind == "sensitivity":
        return math.log(a / b), 1 / a + 1 / b
    if kind == "specificity":
        return math.log(c / d), 1 / c + 1 / d
    if kind == "dor":
        return math.log((a * c) / (b * d)), 1 / a + 1 / b + 1 / c + 1 / d
    raise ValueError(kind)


def transform(kind):
    return (lambda x: 1 / (1 + math.exp(-x))) if kind in ("sensitivity", "specificity") else math.exp


def round8(seq):
    return [round(x, 8) for x in seq]


def matches_printed(vals, printed):
    # Three decimals in the public forest plot.
    return all(f"{v:.3f}" == f"{float(p):.3f}" for v, p in zip(vals, printed))


def pool(rows, kind, lr_minus_variance="own"):
    ev = [endpoint(r, kind, lr_minus_variance) for r in rows]
    fw = [1 / v for _, v in ev]
    fsum = math.fsum(fw)
    mean_f = math.fsum(w * y for w, (y, _) in zip(fw, ev)) / fsum
    q = math.fsum(w * (y - mean_f) ** 2 for w, (y, _) in zip(fw, ev))
    scale = fsum - math.fsum(w ** 2 for w in fw) / fsum
    tau = max(0.0, (q - (len(ev) - 1)) / scale)
    rw = [1 / (v + tau) for _, v in ev]
    rsum = math.fsum(rw)
    center = math.fsum(w * y for w, (y, _) in zip(rw, ev)) / rsum
    weights = {row["study"]: round(100 * w / rsum, 8) for row, w in zip(rows, rw)}
    return {
        "point_ci95": round8(triple(center, 1 / math.sqrt(rsum), transform(kind))),
        "tau_squared": round(tau, 8), "Q": round(q, 8),
        "Berger_weight_pct": weights.get("Berger")
    }


def rates(d):
    a, b, c, e = [d[k] for k in ("tp", "fn", "tn", "fp")]
    return {
        "total_classifications": a + b + c + e, "disease_classifications": a + b,
        "sensitivity_pct": round(100 * a / (a + b), 8),
        "specificity_pct": round(100 * c / (c + e), 8),
        "PPV_pct": round(100 * a / (a + e), 8),
        "NPV_pct": round(100 * c / (c + b), 8),
    }


def chera_rates(x):
    return {"ever_positive_group": rates({"tp":x["recurrences"],"fn":0,"tn":x["never_positive"],"fp":x["ever_positive"]-x["recurrences"]}),
            "two_consecutive_positive_group": rates({"tp":x["recurrences"],"fn":0,"tn":x["consecutive_twice_negative"],"fp":x["consecutive_twice_positive"]-x["recurrences"]})}


def binomial_tail(n, k, p, ge):
    indices = range(k,n+1) if ge else range(0,k+1)
    return math.fsum(math.comb(n,i)*p**i*(1-p)**(n-i) for i in indices)


def invert_tail(n,k,ge):
    lo,hi=0.,1.
    for _ in range(65):
        mid=(lo+hi)/2
        v=binomial_tail(n,k,mid,ge)
        if (v < .025) == ge:
            lo=mid
        else:
            hi=mid
    return (lo+hi)/2


def two_ci(n,k):
    frac=k/n
    denom=1+z*z/n
    center=(frac+z*z/(2*n))/denom
    half=z*math.sqrt(frac*(1-frac)/n+z*z/(4*n*n))/denom
    return {"exact_CP_pct":round8([100*(invert_tail(n,k,True) if k else 0),
                                    100*(invert_tail(n,k,False) if k<n else 1)]),
            "Wilson_pct":round8([100*(center-half),100*(center+half)])}


def main():
    rows = C["rows"]
    ttmv = [r for r in rows if r["method"] == "TTMV"]
    legacy = [r for r in rows if r["method"] == "ctHPVDNA"]
    n = DATA["berger"]
    fd = DATA["ferrandino"]
    ch = DATA["chera"]
    re = DATA["rettig"]
    ch_new = DATA["chera_corrected"]
    fit = []
    for row in rows:
        xp, vp = endpoint(row, "lr_plus")
        xm, vn = endpoint(row, "lr_minus")
        plus = triple(xp, math.sqrt(vp), math.exp)
        minus_cross = triple(xm, math.sqrt(vp), math.exp)
        minus_own = triple(xm, math.sqrt(vn), math.exp)
        fit.append({
            "study": row["study"],
            "positive_lr_standard_point_ci95": round8(plus),
            "positive_matches_Fig2": matches_printed(plus, row["fig2_lr_plus"]),
            "negative_lr_using_positive_log_variance_point_ci95": round8(minus_cross),
            "negative_matches_Fig2_with_positive_log_variance": matches_printed(minus_cross, row["fig2_lr_minus"]),
            "negative_lr_standard_point_ci95": round8(minus_own),
            "negative_matches_Fig2_with_own_log_variance": matches_printed(minus_own, row["fig2_lr_minus"]),
        })
    settings = {"all": rows, "commercial": ttmv,
                "all_without_Berger": [r for r in rows if r["study"] != "Berger"],
                "commercial_without_Berger": [r for r in ttmv if r["study"] != "Berger"]}
    corrected_chera = dict(study="Chera",method="ctHPVDNA",tp=ch_new["recurrences"],fn=0,tn=ch_new["consecutive_twice_negative"],fp=ch_new["consecutive_twice_positive"]-ch_new["recurrences"])
    current_rows = [corrected_chera if r["study"]=="Chera" else r for r in rows]
    settings["all_replace_only_Chera_with_official_correction"] = current_rows
    settings["all_current_Chera_without_Berger"] = [r for r in current_rows if r["study"]!="Berger"]
    sensitivity = {
        k: {"negative_lr_using_positive_log_variance": pool(r, "lr_minus", "plus"),
            "negative_lr_standard_variance": pool(r, "lr_minus"),
            "positive_lr_standard": pool(r, "lr_plus"),
            "specificity_standard": pool(r, "specificity"),
            "sensitivity_standard": pool(r, "sensitivity"),
            "dor_standard": pool(r, "dor")}
        for k, r in settings.items()
    }
    fdp = rates(fd["surveillance_per_patient_results"])
    fdt = rates(fd["surveillance_test_table2"])
    num_c = n["positive_known_clinical_recurrence"] + n["unknown_later_confirmed"]
    n_all_dict = {
        "per_row": {r["study"]: r["tp"] + r["fn"] + r["tn"] + r["fp"] for r in rows},
        "legacy_figure": sum(sum(r[k] for k in ("tp","fn","tn","fp")) for r in legacy),
        "commercial_figure": sum(sum(r[k] for k in ("tp","fn","tn","fp")) for r in ttmv),
        "all_figure": sum(sum(r[k] for k in ("tp","fn","tn","fp")) for r in rows),
        "all_study_n_printed_table1": sum(C["table1_study_ns"]),
        "commercial_count_from_positive_subset_only": fd["surveillance_people"] + 543 + n["patients_with_any_positive"]
    }
    output = {
        "exact_forest_checks": {
            "positive_matches": sum(r["positive_matches_Fig2"] for r in fit),
            "negative_matches_using_positive_log_variance": sum(r["negative_matches_Fig2_with_positive_log_variance"] for r in fit),
            "negative_matches_using_own_log_variance": sum(r["negative_matches_Fig2_with_own_log_variance"] for r in fit)},
        "forest_row_reproduction": fit,
        "DerSimonian_Laird_scenarios": sensitivity,
        "figure_counts": n_all_dict,
        "statement_comparison": {
            "commercial_specificity_body_matches_overall_figure": C["results_discussion_printed_commercial_specificity"] == C["published_fig1_overall_specificity"],
            "commercial_specificity_body_matches_commercial_figure": C["results_discussion_printed_commercial_specificity"] == C["published_fig1_commercial_specificity"],
            "DOR_log_CI_midpoint_from_fig3": round(math.sqrt(float(C["figure3_overall_dor"][1])*float(C["figure3_overall_dor"][2])), 8),
            "DOR_text": C["article_overall_dor"], "DOR_fig3": C["figure3_overall_dor"][0]},
        "Berger": {
            "patients_outside_any_positive_group": n["patients"] - n["patients_with_any_positive"],
            "first_status_and_later_confirmed_n": num_c,
            "positive_patient_followup_PPV_pct": round(100 * num_c / n["patients_with_any_positive"], 8),
            "PPV_pct_with_published_later_aggregate_update": round(100 * n["later_confirmation_same_original_positive_n"] / n["patients_with_any_positive"], 8),
            "negative_test_point_in_time_NPV_pct": round(100 * n["negative_tests_indeterminate_or_no_evidence"] / n["negative_tests"], 8),
            "Table3_totals_recomputed_order_as_published": [a+b for a,b in zip(n["negative_table3_active"],n["negative_table3_indeterminate_or_no_evidence"])],
            "Table3_totals_printed": n["negative_table3_total_printed"] },
        "Ferrandino": {
            "diagnosis_surveillance_intersection_inclusion_exclusion": fd["diagnosis_people"] + fd["surveillance_people"] - fd["unique_total"],
            "additional_tests_over_one_per_person": fdt["total_classifications"] - fd["surveillance_people"],
            "person_share_with_two_or_more_tests_pct": round(100 * fd["surveillance_sample_2plus_tests_people"] / fd["surveillance_people"], 8),
            "surveillance_test": fdt, "surveillance_patient": fdp,
            "sensitivity_tests_minus_people_pp": round(fdt["sensitivity_pct"] - fdp["sensitivity_pct"], 8),
            "NPV_tests_minus_people_pp": round(fdt["NPV_pct"] - fdp["NPV_pct"], 8),
            "printed_pathology_events_minus_patient_matrix_disease_classifications": fd["pathology_recurrences_prose"] - fdp["disease_classifications"],
            "lead_time_subset_size": fd["first_biomarker_of_pathology_confirmed_recurrence_people"]},
        "Chera": {"pre_2023_publication": chera_rates(ch), "ASCO_corrected_2023": chera_rates(ch_new),
                  "excluded_pct":round(100*ch_new["excluded_per_erratum"]/ch["n"],8),
                  "corrected_any_positive_ppv_ci_calculations":two_ci(ch_new["ever_positive"],ch_new["recurrences"]),
                  "corrected_two_consecutive_ppv_ci_calculations":two_ci(ch_new["consecutive_twice_positive"],ch_new["recurrences"])},
        "Rettig": {"first_triggered_workup_pct": round(100 * re["first_triggered_workup"]/re["recurrences"], 8),
                   "detected_at_or_before_recurrence_pct": round(100 * (re["first_triggered_workup"] + re["confirmed_standard_suspicion"]) / re["recurrences"],8),
                   "full_followup_n": re["eligible_and_consented"] - re["excluded_before_surveillance"]},
    }
    assert output["exact_forest_checks"] == {"positive_matches":12,"negative_matches_using_positive_log_variance":12,"negative_matches_using_own_log_variance":0}
    assert matches_printed(sensitivity["all"]["negative_lr_using_positive_log_variance"]["point_ci95"], C["printed_fig2_lr_minus"]["all"])
    assert matches_printed(sensitivity["commercial"]["negative_lr_using_positive_log_variance"]["point_ci95"], C["printed_fig2_lr_minus"]["commercial"])
    assert matches_printed(sensitivity["commercial"]["specificity_standard"]["point_ci95"], C["published_fig1_commercial_specificity"])
    assert matches_printed(sensitivity["all"]["specificity_standard"]["point_ci95"], C["published_fig1_overall_specificity"])
    print(json.dumps(output, ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
