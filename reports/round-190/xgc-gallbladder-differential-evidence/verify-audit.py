#!/usr/bin/env python3
"""Reproduce the gallbladder-differential audit from printed aggregates."""
import json
from decimal import Decimal
from fractions import Fraction
from math import erfc, log, sqrt
from pathlib import Path


def rounded(x):
    return round(float(x), 12)


def allowed(n, a, scale):
    # Include both exact ties in the half-unit window.
    q = 2 * scale
    return range(max(0, ((2 * a - 1) * n + q - 1) // q), min(n, ((2 * a + 1) * n) // q) + 1)


def fractions(c):
    tp, fn, fp, tn = c
    return {
        "accuracy": (tp + tn, sum(c)),
        "sensitivity": (tp, tp + fn),
        "specificity": (tn, tn + fp),
        "ppv": (tp, tp + fp),
        "npv": (tn, tn + fn),
    }


def serialized_rates(c):
    return {k: rounded(Fraction(*ab) * 100) if ab[1] else None for k, ab in fractions(c).items()}


def candidates(positive, negative, conditions, scale):
    for tp in allowed(positive, conditions["sensitivity"], scale):
        for tn in allowed(negative, conditions["specificity"], scale):
            c = [tp, positive - tp, negative - tn, tn]
            rs = fractions(c)
            if all(rs[k][1] and rs[k][0] in allowed(rs[k][1], v, scale) for k, v in conditions.items()):
                yield c


def age_pool(n, m, s):
    N = sum(n)
    mean = sum(a * b for a, b in zip(n, m)) / N
    within = sum((a - 1) * b * b for a, b in zip(n, s))
    between = (n[0] * n[1] / N) * (m[0] - m[1]) ** 2
    sd = sqrt((within + between) / (N - 1))
    mean_range = [rounded(mean - .05), rounded(mean + .05)]
    delta = abs(m[0] - m[1])
    ss_bounds = []
    for sign in (-1, 1):
        ws = sum((a - 1) * (b + .05 * sign) ** 2 for a, b in zip(n, s))
        bs = n[0] * n[1] / N * (max(0, delta + .1 * sign) ** 2)
        ss_bounds.append(rounded(sqrt((ws + bs) / (N - 1))))
    return {"pooled_mean_and_sample_sd": [rounded(mean), rounded(sd)], "mean_input_rounding_bounds": mean_range, "sd_input_rounding_bounds": ss_bounds}


def printed_interval(astr):
    a = Decimal(astr)
    h = Decimal(10) ** a.as_tuple().exponent / 2
    return float(a - h), float(a + h)


def wald(astr):
    a, lo, hi = map(float, astr)
    z95 = 1.959963984540054
    w = lambda l, h: log(h / l) / (2 * z95)
    p = lambda z: erfc(abs(z) / sqrt(2))
    ao, lu, hu = [printed_interval(s) for s in astr]
    se_min, se_max = w(lu[1], hu[0]), w(lu[0], hu[1])
    ln_abs = sorted([abs(log(v)) for v in ao])
    return {
        "ci_geometric_center": rounded(sqrt(lo * hi)),
        "se_inferred_from_reported_width": rounded(w(lo, hi)),
        "p_at_printed_point": rounded(p(log(a) / w(lo, hi))),
        "outer_p_interval_from_rounding": [rounded(p(ln_abs[1] / se_min)), rounded(p(ln_abs[0] / se_max))],
    }


def main():
    x = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
    d = x["zhejiang_dual_center_2024"]
    s = x["zhejiang_single_2023"]
    b = x["shanghai_bo_2019"]
    label_order = ["XGC", "GBC"]
    g = [d["train"][v] for v in label_order]
    adj = dict(zip(d["general_rates_order"], d["unqualified_performance_rates"]))
    base = {k: adj[k] for k in ("accuracy", "sensitivity", "specificity")}
    found = {}
    for tag, classes in zip(label_order, [g,g[::-1]]):
        found[tag] = {
            "accuracy_se_sp_matrices": list(candidates(*classes, base, d["rate_scale"])),
            "all_five_matrices": list(candidates(*classes, adj, d["rate_scale"])),
            "optimal_cutoff_se_sp_matrices": list(candidates(*classes, dict(zip(("sensitivity","specificity"),d["optimal_sensitivity_specificity"])), d["rate_scale"])),
        }
    assert found["XGC"]["accuracy_se_sp_matrices"] == [[71,22,15,182]]
    assert found["GBC"]["accuracy_se_sp_matrices"] == []
    assert all(not result["all_five_matrices"] for result in found.values())
    old = found["XGC"]["accuracy_se_sp_matrices"][0]
    # Re-express the very same classification with the other disease positive.
    flipped = [old[3],old[2],old[1],old[0]]
    assert found["GBC"]["optimal_cutoff_se_sp_matrices"] == [[175,22,13,80]]
    assert not found["XGC"]["optimal_cutoff_se_sp_matrices"]
    ag = d["aggregate_diagnostic_discussion"]
    calculated = {k: {"computed_percent": rounded(Fraction(v[0],v[1])*100), "printed_percent":v[2]} for k,v in ag.items()}
    assert sum(ag[k][0] for k in label_order) == ag["comprehensive_total"][0]
    assert sum(ag[k][1] for k in label_order) == ag["comprehensive_total"][1]
    wd = d["clinical_training_withdrawal"]
    nz = wd["XGC_initial"]-sum(wd["XGC_exclusions"]), wd["GBC_initial"]-sum(wd["GBC_exclusions"])

    n = [s["table1_age"][k]["n"] for k in label_order]
    ages = {}
    for source, group in (("table1",s["table1_age"]),("prose_section_2_1",s["prose_2_1_age"])):
        ages[source] = age_pool(n,[group[k]["mean"] for k in label_order],[group[k]["sample_sd"] for k in label_order])
    coarse = {}
    for k,v in s["frequency_for_odds"].items():
        a,c = v["GBC"],v["XGC"]
        crude = Fraction(a*(n[0]-c),(n[1]-a)*c)
        coarse[k]={"value":rounded(crude),"reverse":rounded(1/crude)}
    z = {}
    for k,v in s["table4_OR_values"].items():
        z[k] = wald(v["adj_point_low_high_decimal_strings"])
        z[k]["printed_P"]=v["adj_P"]
        if v["adj_P"].startswith("<"):
            z[k]["compatible_within_outer_rounding_interval"]=z[k]["outer_p_interval_from_rounding"][0] < float(v["adj_P"][1:])
        else:
            pmin,pmax=printed_interval(v["adj_P"])
            smin,smax=z[k]["outer_p_interval_from_rounding"]
            z[k]["compatible_within_outer_rounding_interval"]=max(pmin,smin) <= min(pmax,smax)
    assert not z["retroperitoneal_nodes"]["compatible_within_outer_rounding_interval"]

    modality_counts = {k:sum(v) for k,v in b["modalities_methods_XGC_GBC"].items()}
    distribution = {int(k):v for k,v in b["modalities_per_patient_results"].items()}
    people = sum(distribution.values())
    visits_by_method = sum(modality_counts.values())
    visits_by_person = sum(k*v for k,v in distribution.items())
    assert people == b["initial_people"]-b["excluded_incomplete_imaging"] == b["final_XGC"]+b["final_GBC"]
    assert (visits_by_method,visits_by_person)==(381,505)
    single_conditions = dict(zip(("sensitivity","specificity","ppv","npv"),b["single_CEUS_se_sp_ppv_npv_pct"]))
    first = None
    for tot in range(2, 1001):
        matches = [m for p in range(1,tot) for m in candidates(p,tot-p,single_conditions,100)]
        if matches:
            first = {"n":tot,"matrices":[{"tp_fn_fp_tn":m, "rates_percent":serialized_rates(m)} for m in matches]}
            break
    assert first and first["n"] == 224 and first["matrices"][0]["tp_fn_fp_tn"] == [69,8,11,136]
    ce = b["modalities_methods_XGC_GBC"]["CEUS"]
    locked = {k:list(candidates(*v,single_conditions,100)) for k,v in zip(label_order,[ce,ce[::-1]])}
    assert not any(locked.values())

    out = {
       "matrix_order":["TP","FN","FP","TN"],
       "zhejiang_dual_center_2024":{
            "results_training_count_from_exclusions":nz,
            "external_n":sum(d["external"].values()),
            "rates_rank_and_classes":found,
            "general_rates_reconstruction_XGC_positive_percent":serialized_rates(old),
            "same_general_rates_reconstruction_GBC_positive_percent":serialized_rates(flipped),
            "optimal_cutoff_reconstruction_GBC_positive_percent":serialized_rates(found["GBC"]["optimal_cutoff_se_sp_matrices"][0]),
            "discussion_subgroups_and_ct":calculated
        },
       "zhejiang_single_2023":{
            "total_computed_from_methods":s["method_XGC"]+s["GBC"],
            "total_computed_from_results_first_sentence":s["results_first_sentence_XGC"]+s["GBC"],
            "age_reversal":ages,
            "women_total_computed_percent":rounded(Fraction(s["table1_women"]["total_count"],s["tabulated_n"])*100),
            "simple_gbc_odds_ratios":coarse,
            "standard_log_wald_condition":z
        },
       "shanghai_bo_2019":{
            "method_counts_by_modality":modality_counts,"patients_from_distribution":people,
            "person_modalities_from_method_marginals":visits_by_method,
            "person_modalities_from_group_distribution":visits_by_person,
            "difference":visits_by_person-visits_by_method,
            "minimum_single_ceus_common_matrix":first,
            "method_ceus_pathology_split_compatible_matrices":locked,
            "abstract_with_ppv_npv_labeled":b["US_plus_CEUS_abstract_as_labeled"],
            "results_with_ppv_npv_labeled":b["US_plus_CEUS_results_as_labeled"],
        },
       "source_citation_check_xiao":s["reference_15_CEA_P"] == x["xiaocite"]["CEA_P"]
    }
    print(json.dumps(out,sort_keys=True,indent=2,ensure_ascii=False))


if __name__ == "__main__":
    main()
