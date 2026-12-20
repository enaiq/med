#!/usr/bin/env python3
"""Recompute published clinical aggregate identities; Python standard library."""
import json
from fractions import Fraction
from pathlib import Path

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def grid(k, n, v, scale):
    # Inclusive half-place interval; gives the print both tie endpoints.
    return n > 0 and abs(2 * k * scale - 2 * n * v) <= n

def numerators(n, v, scale):
    lo = ((2 * v - 1) * n + 2 * scale - 1) // (2 * scale)
    hi = ((2 * v + 1) * n) // (2 * scale)
    return range(max(0, lo), min(n, hi) + 1)

def denominators(metrics, cap, scale):
    return [n for n in range(1, cap + 1)
            if all(numerators(n, v, scale) for v in metrics)]

def mat(p, q, rates, scale):
    acc, se, sp, ppv, npv = rates
    for tp in numerators(p, se, scale):
        for tn in numerators(q, sp, scale):
            fp, fn = q - tn, p - tp
            if (grid(tp + tn, p + q, acc, scale)
                    and grid(tp, tp + fp, ppv, scale)
                    and grid(tn, tn + fn, npv, scale)):
                yield (tp, fp, fn, tn)

def cell_min(cells):
    if not cells:
        return None
    return {"min_p": min(x[0] + x[2] for x in cells),
            "min_q": min(x[1] + x[3] for x in cells),
            "min_n": min(sum(x) for x in cells),
            "least_n_example": list(min(cells, key=lambda x: (sum(x), x)))}

def bounds(v, s):
    return [Fraction(2 * v - 1, 2 * s), Fraction(2 * v + 1, 2 * s)]

def prevalence(se, sp, ppv):
    a = ppv * (1 - sp)
    return a / (a + se * (1 - ppv))

def expected_npv(se, sp, ppv):
    return 1 / (1 + (1 - se) * ppv * (1 - sp) / (sp * (1 - ppv) * se))

def floats(bounds_):
    return [round(float(x), 10) for x in bounds_]

def continuous_constraint(rates, scale):
    a, s, t, v, u = [bounds(k, scale) for k in rates]
    p = [prevalence(s[1], t[1], v[0]), prevalence(s[0], t[0], v[1])]
    compatible_acc = [min(s[0] * x + t[0] * (1 - x) for x in p),
                      max(s[1] * x + t[1] * (1 - x) for x in p)]
    compatible_npv = [expected_npv(s[0], t[0], v[1]), expected_npv(s[1], t[1], v[0])]
    return {"acc_from_Se_Sp_PPV_outer": floats(compatible_acc),
            "npv_from_Se_Sp_PPV_outer": floats(compatible_npv),
            "prevalence_from_Se_Sp_PPV": floats(p),
            "accuracy_outside_outer": a[0] > compatible_acc[1] or a[1] < compatible_acc[0],
            "npv_outside_outer": u[0] > compatible_npv[1] or u[1] < compatible_npv[0]}

def audit_yu24():
    y = d["yu_2024"]
    cohorts = y["cohort_by_split_and_class_SB_M"]
    cap, scale = sum(y["total"]), y["table_2_fraction_scale"]
    out = {}
    for k, sizes in cohorts.items():
        n = sum(sizes)
        row = y["table_2_Se_Sp"][k]
        se, sp = list(zip(*row))
        p_list, q_list = denominators(se, cap, scale), denominators(sp, cap, scale)
        valid_pairs = [[p, q] for p in p_list for q in q_list if p + q <= n]
        all_class_directions = {}
        for idx, label in enumerate(("SBOT_positive", "SMOT_positive")):
            p, q = sizes[idx], sizes[1 - idx]
            all_class_directions[label] = [
                {"Se_numerators": list(numerators(p, s, scale)),
                 "Sp_numerators": list(numerators(q, t, scale))}
                for s, t in row
            ]
        p, q = p_list[0], q_list[0]
        out[k] = {"print_class_SB_M": sizes, "print_n": n,
                  "published_class_directions": all_class_directions,
                  "all_3_Se_denominators_up_to_182": p_list,
                  "all_3_Sp_denominators_up_to_182": q_list,
                  "smallest_common_pair": [p, q],
                  "minimum_total": p + q,
                  "pairs_at_or_below_reported_split_n": valid_pairs,
                  "pairs_equal_reported_split_n": [pq for pq in valid_pairs if sum(pq) == n],
                  "rates_at_smallest_pair": [[list(numerators(p, s, scale)),
                                              list(numerators(q, t, scale))] for s, t in row]}
    out["p_contrast"] = {"training_printed_prose_upper": y["results_nomogram_vs_both_training_printed_upper_p"],
                         "training_table_nomogram_vs_others": y["table_2_AUC_comparison_p"]["train"][1:],
                         "validation_table_nomogram_vs_signature": y["table_2_AUC_comparison_p"]["validation"][2]}
    prev = d["yu_2021"]
    out["same_public_cohort_signature_as_2021_abstract"] = (
        prev["total_SB_M"] == y["total"]
        and prev["published_year_window"] == y["published_year_window"]
        and prev["split_total"] == [sum(cohorts[k]) for k in ("train", "validation")])
    return out

def audit_li22():
    z = d["li_2022"]
    scale, counts = z["table_2_fraction_scale"], z["cohort_total_HG_LG"]
    cap = sum(counts)
    cols = {}
    clinic = {}
    for name, training, validation in z["table_2_models"]:
        one = {}
        for k, rates in (("train", training), ("validation", validation)):
            cells = [x for p in range(1, cap) for q in range(1, cap - p + 1)
                     for x in mat(p, q, rates, scale)]
            one[k] = {"matrix_count_up_to_138": len(cells), "minima_if_any": cell_min(cells),
                      "outer_bounds": continuous_constraint(rates, scale)}
            if name == "clinical":
                clinic[k] = cells
        cols[name] = one
    tr = cols["clinical"]["train"]["minima_if_any"]
    va = cols["clinical"]["validation"]["minima_if_any"]
    combined = [tr["min_p"] + va["min_p"], tr["min_q"] + va["min_q"]]
    possible = {}
    for k, (p, q) in (("HG_positive", counts), ("LG_positive", counts[::-1])):
        possible[k] = sum(1 for a in clinic["train"] for b in clinic["validation"]
                          if a[0] + a[2] + b[0] + b[2] <= p
                          and a[1] + a[3] + b[1] + b[3] <= q)
    return {"independent_row_checks": cols, "clinic_disjoint_class_floor": combined,
            "clinic_disjoint_compatible_pairs_within_published_class_totals": possible}

def audit_yu25():
    y = d["yu_2025"]
    scale = y["table_3_fraction_scale"]
    out = {}
    for idx, name in enumerate(("train", "validation"), start=1):
        n = y["split_total"][idx - 1]
        matches = []
        for p in range(1, n):
            q = n - p
            by_model = {}
            for entry in y["table_3_models"]:
                model, cells = entry[0], entry[idx]
                auc, se, sp, acc, ppv, npv = cells
                hits = [list(x) for x in mat(p, q, (acc, se, sp, ppv, npv), scale)]
                if not hits:
                    break
                by_model[model] = hits
            if len(by_model) == len(y["table_3_models"]):
                matches.append({"p": p, "q": q, "TP_FP_FN_TN_by_model": by_model})
        out[name] = matches
    good = [out[k][0] for k in ("train", "validation")]
    out["summed_class_pair"] = [sum(item[key] for item in good) for key in ("p","q")]
    out["matches_published_totals_SMOT_as_positive"] = (
        out["summed_class_pair"] == y["cohort_total_SB_M"][::-1])
    l = d["liu_2022"]
    source_acc = [int(Fraction(a, 10) + Fraction(1, 2)) for a in l["table_4_accuracy_3decimals"]]
    out["liu_citation_field"] = {
        "quoted_as_AUC": y["discussion_reported_Liu_AUC_2decimals"],
        "matching_source_Acc_2decimals": source_acc,
        "source_AUC_2decimals": l["table_4_AUC_2decimals"],
        "matches_source_ACC_not_the_coronal_AUC": (
            source_acc == y["discussion_reported_Liu_AUC_2decimals"]
            and source_acc == l["results_abstract_coronal_accuracy_2decimals"]
            and source_acc != l["table_4_AUC_2decimals"])}
    return out

if __name__ == "__main__":
    y24, li22, y25 = audit_yu24(), audit_li22(), audit_yu25()
    assert y24["train"]["smallest_common_pair"] == [52, 71]
    assert y24["validation"]["smallest_common_pair"] == [25, 34]
    assert not any(y24[n]["pairs_equal_reported_split_n"] for n in ("train", "validation"))
    assert li22["clinic_disjoint_class_floor"] == [61, 46]
    assert all(v == 0 for v in li22["clinic_disjoint_compatible_pairs_within_published_class_totals"].values())
    assert len(y25["train"]) == len(y25["validation"]) == 1
    assert y25["matches_published_totals_SMOT_as_positive"]
    assert y25["liu_citation_field"]["matches_source_ACC_not_the_coronal_AUC"]
    print(json.dumps({"yu_2024": y24, "li_2022": li22, "yu_2025_and_liu_2022": y25},
                     ensure_ascii=False, indent=2, sort_keys=True))
