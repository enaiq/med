#!/usr/bin/env python3
"""Reproduce the laryngeal cartilage audit from published aggregates only."""
import json
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from math import comb, erfc, sqrt
from pathlib import Path


def fshow(x):
    return round(float(x), 12)


def at_precision(k, n, printed, scale):
    # Closed half-unit bounds, deliberately allowing both endpoint tie rules.
    return n > 0 and abs(2 * scale * k - 2 * printed * n) <= n


def ratios(c):
    tp, fn, fp, tn = c
    return {
        "accuracy": (tp + tn, sum(c)),
        "sensitivity": (tp, tp + fn),
        "specificity": (tn, tn + fp),
        "ppv": (tp, tp + fp),
        "npv": (tn, tn + fn),
    }


def enum_confusions(n, printed, scale, fixed_positive=None):
    positive_counts = [fixed_positive] if fixed_positive is not None else range(1, n)
    correct_counts = [
        k for k in range(n + 1)
        if "accuracy" not in printed or at_precision(k, n, printed["accuracy"], scale)
    ]
    keys = [name for name in ("accuracy", "sensitivity", "specificity") if name in printed]
    base, all_five_or_four = [], []
    for p in positive_counts:
        neg = n - p
        for tp in range(p + 1):
            if not at_precision(tp, p, printed["sensitivity"], scale):
                continue
            for cn in correct_counts:
                tn = cn - tp
                if not 0 <= tn <= neg:
                    continue
                c = [tp, p - tp, neg - tn, tn]
                rates = ratios(c)
                if not all(at_precision(*rates[k], printed[k], scale) for k in keys):
                    continue
                mismatches = [k for k in printed if not at_precision(*rates[k], printed[k], scale)]
                row = {
                    "tp_fn_fp_tn": c,
                    "positive_and_negative": [p, neg],
                    "computed_ppv_npv": [fshow(Fraction(*rates[k])) if rates[k][1] else None for k in ("ppv", "npv")],
                    "mismatches_using_closed_rounding_bins": mismatches,
                }
                base.append(row)
                if not mismatches:
                    all_five_or_four.append(c)
    return {"base_count": len(base), "base": base, "all_compatible": all_five_or_four}


def kappa(c):
    tp, fn, fp, tn = c
    n = sum(c)
    po = Fraction(tp + tn, n)
    pe = Fraction((tp + fn) * (tp + fp) + (fp + tn) * (fn + tn), n * n)
    return (po - pe) / (1 - pe)


def rounded_decimal(x, digits):
    unit = Decimal(10) ** -digits
    return (Decimal(x.numerator) / Decimal(x.denominator)).quantize(unit, rounding=ROUND_HALF_UP)


def overlap(n, a, b):
    return range(max(0, a + b - n), min(a, b) + 1)


def paired_stats(l, r):
    d = l + r
    if d == 0:
        return Fraction(0), Fraction(0), Fraction(1)
    delta = abs(l - r)
    return (
        Fraction(delta ** 2, d),
        Fraction(max(delta - 1, 0) ** 2, d),
        min(Fraction(1), Fraction(2 * sum(comb(d, i) for i in range(min(l, r) + 1)), 2 ** d)),
    )


def li_paired(ct, mr, chi2_target):
    a = overlap(ct[0] + ct[1], ct[0], mr[0])
    b = overlap(ct[2] + ct[3], ct[2], mr[2])
    possible = {k: set() for k in ("sensitivity", "specificity", "accuracy", "positive_rate")}
    for joint_tp in a:
        for joint_fp in b:
            x, y = ct[0] - joint_tp, mr[0] - joint_tp
            u, v = ct[2] - joint_fp, mr[2] - joint_fp
            for k, pair in {
                "sensitivity": (x, y),
                "specificity": (v, u),
                "accuracy": (x + v, y + u),
                "positive_rate": (x + u, y + v),
            }.items():
                possible[k].add(pair)
    out = {}
    for k, pairs in possible.items():
        stat = [(l, r, *paired_stats(l, r)) for l, r in sorted(pairs)]
        opts = {}
        for j, key in enumerate(("uncorrected", "continuity_corrected"), 2):
            s = [z[j] for z in stat]
            opts[key] = {
                "chi2_range": [fshow(min(s)), fshow(max(s))],
                "chi2_df1_p_range": [round(erfc(sqrt(float(max(s)) / 2)), 14), round(erfc(sqrt(float(min(s)) / 2)), 14)],
                "matches_print_chi2": [
                    {"ct_only_mri_only": [z[0], z[1]], "discordant_n": z[0] + z[1], "chi2": fshow(z[j]), "exact_two_sided_p": fshow(z[4])}
                    for z in stat if abs(z[j] - Fraction(chi2_target, 100)) <= Fraction(1, 200)
                ],
            }
        eps = [z[4] for z in stat]
        out[k] = {
            "distinct_discordance_tables": len(stat),
            "discordant_n_range": [min(l + r for l, r in pairs), max(l + r for l, r in pairs)],
            "exact_two_sided_p_range": [fshow(min(eps)), fshow(max(eps))],
            "chi2_variants": opts,
        }
    return out


def metrics_check_c(c, printed, scale):
    rates = ratios(c)
    return all(at_precision(*rates[k], value, scale) for k, value in printed.items())


def main():
    d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
    chen, li, qu, ku, be, shen = (d[k] for k in ("chen_2025", "li_2017", "qu_2020", "kuno_2018", "becker_2008", "shen_2025"))
    out = {"cells_order": ["TP", "FN", "FP", "TN"], "chen_2025": {}}
    co = out["chen_2025"]
    assert chen["enrolled_total"] == sum(v["n"] for v in chen["cohorts"].values())
    for set_name, group in chen["cohorts"].items():
        scale = chen["metric_scale"]
        rows = {k: enum_confusions(group["n"], dict(zip(chen["table_2_metric_order"], v)), scale) for k, v in group["rows"].items()}
        common = set.intersection(*({tuple(r["positive_and_negative"]) for r in v["base"]} for v in rows.values()))
        assert len(common) == 1
        p, q = next(iter(common))
        co[set_name] = {
            "published_n": group["n"],
            "common_class_split_from_acc_se_sp": [p, q],
            "all_metrics_compatible_rows": sum(bool(v["all_compatible"]) for v in rows.values()),
            "reported_rows": len(rows),
            "rows": rows,
        }
    assert [co[k]["all_metrics_compatible_rows"] for k in ("training", "internal", "external")] == [4, 5, 4]
    assert co["external"]["rows"]["reader1"]["base"][0]["tp_fn_fp_tn"] == [13, 10, 9, 29]
    assert co["external"]["rows"]["reader2"]["base"][0]["tp_fn_fp_tn"] == [11, 12, 7, 31]
    a, b, c = (Fraction(str(t)) for t in chen["external_reader2_auc"])
    co["reader2_external_auc"] = {"point": fshow(a), "reported_interval": [fshow(b), fshow(c)], "lower_minus_point": fshow(b - a)}
    f1 = co["external"]["rows"]["reader1"]["base"][0]["tp_fn_fp_tn"]
    r1 = ratios(f1)
    r2_print = dict(zip(chen["table_2_metric_order"], chen["cohorts"]["external"]["rows"]["reader2"]))
    co["external_reader2_print_on_reader1_matrix"] = {
        k: at_precision(*r1[k], r2_print[k], chen["metric_scale"])
        for k in ("ppv", "npv")
    }
    assert co["external_reader2_print_on_reader1_matrix"] == {"ppv": True, "npv": True}

    lo = out["li_2017"] = {}
    mats = []
    for modality in ("CT", "MRI"):
        printed = dict(zip(li["rate_order"], li[modality]))
        candidates = enum_confusions(li["public_author_abstract_n"], printed, li["rate_scale"], li["reference_positive"])["all_compatible"]
        assert len(candidates) == 1, candidates
        matrix = candidates[0]
        mats.append(matrix)
        k = kappa(matrix)
        m = ratios(matrix)
        lo[modality] = {
            "tp_fn_fp_tn": matrix,
            "accuracy": fshow(Fraction(*m["accuracy"])),
            "positive_rate": fshow(Fraction(matrix[0] + matrix[2], sum(matrix))),
            "kappa": fshow(k),
            "kappa_direct_half_up_2_places": str(rounded_decimal(k, 2)),
            "kappa_half_up_after_rounding_to_3_places": str(rounded_decimal(Fraction(rounded_decimal(k, 3)), 2)),
        }
    assert mats == [[36, 27, 19, 115], [59, 4, 17, 117]]
    assert sum(li["case_primary_sites"].values()) == li["public_author_abstract_n"]
    lo["pairing_feasibility"] = li_paired(*mats, li["paired_chi2_print_hundredths"])
    assert sum(bool(x["matches_print_chi2"]) for x in lo["pairing_feasibility"]["positive_rate"]["chi2_variants"].values()) == 2
    assert not any(
        x["matches_print_chi2"]
        for k, v in lo["pairing_feasibility"].items() if k != "positive_rate"
        for x in v["chi2_variants"].values()
    )
    lo["qu_tables_numeric_transfer"] = {
        "ct_reference_5_four_rates_identical": qu["table1_li_CT"] == li["CT"],
        "mri_reference_15_whole_thyroid_four_rates_identical_to_li_2017_abstract": qu["table2_li_MRI_any_thyroid_layer"] == li["MRI"],
    }

    ko = out["kuno_2018"] = {}
    table = ku["table_2"]
    ko["patients"] = ku["patients"]
    ko["cartilage_sites"] = sum(s["evaluations"] for s in table.values())
    for modality in ("CT", "MRI"):
        c_th = table["thyroid"][modality]
        c_all = [sum(s[modality][i] for s in table.values()) for i in range(4)]
        ko[modality] = {
            "thyroid_tp_fn_fp_tn": c_th,
            "all_sites_tp_fn_fp_tn": c_all,
            "thyroid_se_sp_ppv_npv_pct": [fshow(Fraction(*ratios(c_th)[k]) * 100) for k in li["rate_order"]],
            "all_sites_se_sp_ppv_npv_pct": [fshow(Fraction(*ratios(c_all)[k]) * 100) for k in li["rate_order"]],
        }
        assert metrics_check_c(c_th, dict(zip(("sensitivity", "specificity"), ku["abstract_thyroid_sensitivity_specificity"][modality])), 100)
        assert metrics_check_c(c_all, dict(zip(("sensitivity", "specificity"), ku["abstract_all_cartilage_sensitivity_specificity"][modality])), 100)
    ko["qu_table1_ct_matches"] = {
        "thyroid": metrics_check_c(ko["CT"]["thyroid_tp_fn_fp_tn"], dict(zip(li["rate_order"], qu["table1_kuno_2018_CT"])), 100),
        "all_cartilage": metrics_check_c(ko["CT"]["all_sites_tp_fn_fp_tn"], dict(zip(li["rate_order"], qu["table1_kuno_2018_CT"])), 100),
    }
    ko["later_bibliography_matches_original"] = shen["kuno_2018_citation_print"] == ku["printed_bibliography"]
    ko["qu_bibliography_matches_original"] = qu["kuno_2018_citation_print"] == ku["printed_bibliography"]
    out["becker_2008"] = {
        "qu_specificity_matches_new_all": qu["table2_becker_2008_specificity"] == be["specificity_all_old_new"][1],
        "qu_specificity_matches_new_thyroid": qu["table2_becker_2008_specificity"] == be["specificity_thyroid_old_new"][1],
    }
    print(json.dumps(out, ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
