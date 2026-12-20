#!/usr/bin/env python3
"""Deterministic replay from transcribed public figures and aggregate tables only."""
import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
from statistics import mean, stdev
from fractions import Fraction as F


def hash_sources(path):
    files = {
        "restrans.pdf": "cf04411f6a2ea7b878da89743c37cf8293c5e3b4ee906216755e7544c9b4e0df",
        "re-fig6.png": "bda1ffe1b77bef31989b4405e723f01f8d5a9be2895ad05bb51d5a61cb318a77",
        "re-fig7.png": "1dff4f9a29dd271297a9f6538ff0a9d932c5f3128366fe2e59c9c7b239463605",
        "re-fig8.png": "cd19a375172c099e8bf19c35dfc2756f50312b1a7ca96a71a6d4c408d5f22e1f",
        "yan.pdf": "b6c26d20cb62b3ba5442d36e87e4abb6e7701f761f3822e8dd37760789f04b75",
        "maia-readme.md": "3945200bf901309e23c4d3726e250fb20e28a5d1e1e146b9988f37a1b10f2a94",
        "maia-old-folds.md": "a747a23349b741e13b541e3618f67ca5f9b3ce14a08c7bcfd0159abe9f373101"
    }
    for name, expected in files.items():
        h = hashlib.sha256((path / name).read_bytes()).hexdigest()
        if h != expected:
            raise ValueError(f"{name}: SHA256 {h}, expected {expected}")


def unit(s):
    # Table 6 prints 100 exactly, represented at its other columns' precision.
    return F(1, 10 ** (len(s.split(".", 1)[1]) if "." in s else 2))


def matches(percentage, s):
    h = unit(s) / 2
    return percentage is not None and F(s) - h <= percentage < F(s) + h


def successes(n, s):
    h = unit(s) / 2
    low = math.ceil((F(s) - h) * n / 100)
    high = math.ceil((F(s) + h) * n / 100)
    return list(range(max(0, low), min(n + 1, high)))


def pct(a, b):
    return F(100 * a, b) if b else None


def shown(q):
    return None if q is None else round(float(q), 8)


def mean_f(xs):
    xs = list(xs)
    return sum(xs, F(0)) / len(xs)


def transpose(m):
    return [list(col) for col in zip(*m)]


def metrics(tp, fn, fp, tn):
    n = tp + fn + fp + tn
    return [pct(tp + tn, n), pct(tp, tp + fp), pct(tp, tp + fn),
            pct(tn, tn + fp), pct(2 * tp, 2 * tp + fp + fn)]


def binary_solutions(n, printed):
    out = []
    for c in successes(n, printed[0]):
        for tp in range(c + 1):
            tn = c - tp
            for fp in range(n - c + 1):
                fn = n - c - fp
                v = metrics(tp, fn, fp, tn)
                hits = [matches(x, s) for x, s in zip(v, printed)]
                if sum(hits) >= 4:
                    out.append({"matrix_true_rows_normal_oscc": [[tp, fn], [fp, tn]],
                                "matched_columns_strict_rounding": sum(hits),
                                "percent_acc_ppv_recall_spec_f1": list(map(shown, v)),
                                "true_normal": tp + fn, "predicted_normal": tp + fp})
    return out


def class_metrics(m):
    r, c = list(map(sum, m)), list(map(sum, zip(*m)))
    d = [m[i][i] for i in range(len(m))]
    return r, c, d, list(zip(*(metrics(t, ri - t, ci - t, sum(r) - ri - ci + t)[1:]
                               for t, ri, ci in zip(d, r, c))))


def analysis_of_matrix(m):
    r, c, d, vs = class_metrics(m)
    macro = [pct(sum(d), sum(r))] + list(map(mean_f, vs))
    return {
        "true_row_counts": r, "predicted_col_counts": c, "correct": sum(d),
        "acc_macro_ppv_recall_spec_f1_percent": list(map(shown, macro)),
        "per_class_ppv_recall_spec_f1_percent": [list(map(shown, v)) for v in zip(*vs)]
    }


def compositions3(s):
    for a in range(s + 1):
        for b in range(s - a + 1):
            yield [a, b, s - a - b]


def offdiag_matrices(d, rowerr, colerr):
    for x in range(rowerr[0] + 1):  # x is m[0][1]
        m02 = rowerr[0] - x
        m21 = colerr[1] - x
        m20 = rowerr[2] - m21
        m10 = colerr[0] - m20
        m12 = rowerr[1] - m10
        if min(m21, m20, m10, m12) >= 0 and m02 + m12 == colerr[2]:
            yield [[d[0], x, m02], [m10, d[1], m12], [m20, m21, d[2]]]


def fixed_margin_search(n, printed, support, fixed_col):
    # The fixed margin plus the trace and macro precision (column-fixed) or
    # recall (row-fixed) eliminates most diagonal vectors exactly.
    out = []
    for correct in successes(n, printed[0]):
        e = n - correct
        for fixed in compositions3(e):
            d = [s - k for s, k in zip(support, fixed)]
            if min(d) < 0:
                continue
            if not matches(mean_f(pct(t, s) for t, s in zip(d, support)),
                           printed[1 if fixed_col else 2]):
                continue
            for free in compositions3(e):
                if any(a + b > e for a, b in zip(fixed, free)):
                    continue
                other = [a + b for a, b in zip(d, free)]
                if min(other) <= 0 or max(other) >= n:
                    continue
                if not matches(mean_f(pct(t, s) for t, s in zip(d, other)),
                               printed[2 if fixed_col else 1]):
                    continue
                r, c, er, ec = (other, support, free, fixed) if fixed_col else (support, other, fixed, free)
                spec = mean_f(pct(n - ri - ci + t, n - ri) for t, ri, ci in zip(d, r, c))
                f1 = mean_f(pct(2 * t, ri + ci) for t, ri, ci in zip(d, r, c))
                if not (matches(spec, printed[3]) and matches(f1, printed[4])):
                    continue
                mats = list(offdiag_matrices(d, er, ec))
                if mats:
                    out.append({"true_rows": r, "predicted_cols": c, "diagonal": d,
                                "matrices_in_family": len(mats), "one_compatible_matrix": mats[0]})
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-dir", type=Path, help="optional integrity check of seven source snapshots")
    args = parser.parse_args()
    x = json.loads(Path(__file__).with_name("source-values.json").read_text())
    if args.source_dir:
        hash_sources(args.source_dir)
    s, u, y = x["sobahi"], x["p_ndb_ufes_comparators"], x["yan"]
    m6, m7, m8 = (s["figure6_normal_oscc"], s["figure7_oscc_normal_as_drawn"],
                  s["figure8_oscc_with_without"])
    m7n = [m7[1][::-1], m7[0][::-1]]
    n6, n7, n8 = [sum(map(sum, m)) for m in [m6, m7, m8]]
    ds2 = sum(u["front_oncol_1957542_table2_all_oscc_with_without"])
    bins = {f'{k}x': {name: binary_solutions(n, printed) for name, printed in
                     s[f'table{t}_print_percent_acc_ppv_recall_spec_f1'].items()}
            for k, t, n in [(100, 6, n6), (400, 7, n7)]}
    assert bins["100x"]["ResTransNet"][0]["matrix_true_rows_normal_oscc"] == m6
    assert bins["400x"]["ResTransNet"][0]["matrix_true_rows_normal_oscc"] == m7n

    tests = {}
    for k, fig, table in [(100, m6, 6), (400, m7, 7), ('p_ndb_ufes', m8, 8)]:
        n = sum(map(sum, fig))
        prop = sum(fig[i][i] for i in range(len(fig)))
        baseline, = successes(n, s[f'table{table}_print_percent_acc_ppv_recall_spec_f1']["ResNet18"][0])
        tests[str(k)] = (n, prop, baseline)
    b, c = s["table10_b_c"]
    pair_subsets = {}
    for k in range(1, len(tests) + 1):
        for subset in itertools.combinations(tests, k):
            n, prop, base = [sum(v) for v in zip(*(tests[i] for i in subset))]
            pair_subsets["+".join(subset)] = {
                "n": n, "correct_res_trans": prop, "correct_res_net": base,
                "correct_difference": prop-base, "discordant_upper_bound": 2*n-prop-base,
                "fits_printed_pair": abs(prop-base) == abs(b-c) and b+c <= 2*n-prop-base}
    chi = F((abs(b-c)-1)**2, b+c)
    cv = [float(n) for n in s["table5_5_recall"]]
    cv_count = [{str(n): successes(n,a) for n in [ds2//5, math.ceil(ds2/5)]}
                for a in s["table5_5_accuracy"]]
    cv_pairs = [(int(n), hits[0]) for row in cv_count for n,hits in row.items() if hits]
    assert len(cv_pairs)==5 and sum(n for n,_ in cv_pairs)==ds2
    test3 = u["front_oncol_1957542_table2_test_oscc_with_without"]
    m3 = s["table8_print_percent_acc_ppv_recall_spec_f1"]
    result = {
        "sobahi_binary": {
            "fixed_n_and_at_least_4_5_matching_matrix_search": bins,
            "figure6_by_printed_axes": analysis_of_matrix(m6),
            "figure6_if_axes_transposed": analysis_of_matrix(transpose(m6)),
            "figure7_reordered_normal_oscc_by_printed_axes": analysis_of_matrix(m7n),
            "rahman_n_raw_quarter": [sum(s["dataset1_rahman"][f"{i}x_original_normal_oscc"])/4 for i in (100, 400)],
            "rahman_normal_raw_quarter": [s["dataset1_rahman"][f"{i}x_original_normal_oscc"][0]/4 for i in (100, 400)]
        },
        "sobahi_three_class": {
            "figure8_by_printed_axes": analysis_of_matrix(m8),
            "figure8_if_axes_transposed": analysis_of_matrix(transpose(m8)),
            "printed_abstract_possible_correct_of_627": successes(n8, s["abstract_dataset2_accuracy"]),
            "table8_vit_possible_correct_of_627": successes(n8, m3["ViT"][0]),
            "figure8_column_minus_predefined_test_vector": [a-b for a,b in zip(map(sum,zip(*m8)),test3)],
            "figure8_row_minus_predefined_test_vector": [a-b for a,b in zip(map(sum,m8),test3)],
            "resnet18_exact_macro_solutions_at_627_fixed_true_as_frontiers": fixed_margin_search(n8, m3["ResNet18"], test3, False),
            "resnet18_exact_macro_solutions_at_627_fixed_true_as_printed_figure8": fixed_margin_search(n8, m3["ResNet18"], list(map(sum,m8)), False),
            "resnet18_exact_macro_solutions_at_627_fixed_columns_as_frontiers": fixed_margin_search(n8, m3["ResNet18"], test3, True),
            "published_patch_pool": ds2, "figure8_test_fraction_percent": shown(pct(n8, ds2)),
            "test_quarter_of_3763_exact": ds2/4,
            "ten_runs_common_n_le_public_pool": {str(n): [successes(n,t)[0] for t in s["table4_10_accuracy"]]
                 for n in range(1,ds2+1) if all(successes(n,t) for t in s["table4_10_accuracy"])},
            "five_folds_candidates_if_near_equal_partition_3763": cv_count,
            "five_fold_accuracy_weighted_correct": sum(k for _,k in cv_pairs),
            "five_fold_recall_mean_sd": [round(mean(cv), 8), round(stdev(cv), 8)],
            "table12_minus_table5_class_mean_recall_pp": round(float(s["table12_proposed_bcc"])-mean(cv),8),
            "previously_published_lineage": u
        },
        "sobahi_mcnemar": {
            "b_minus_c": b-c, "b_plus_c": b+c,
            "continuity_corrected_chi_square": shown(chi),
            "p_1df": round(math.erfc(math.sqrt(float(chi)/2)), 8),
            "compatibility_named_single_runs_or_distinct_poolings": pair_subsets
        },
        "bray_vs_intro": {
            "cited": x["bray_2022_table1"],
            "ratio_printed_approx_over_cited_lip_oral": [
              round(a/b,8) for a,b in zip(s["intro_approx_global_oral_incidence_death"],x["bray_2022_table1"]["lip_oral_incidence_death"])]
        }
    }
    dev, held = y["reported_development_test_people"]
    p, v, t = y["methods_train_validation_test_h_and_e_parents"]
    per_class = y["figure3_tissues_per_class"]
    ok, = successes(per_class, y["figure3_accuracy_each_class_percent"])
    reviewers = y["reviewers"]
    assert (p+v,t)==(2*dev,2*held)
    assert sum(y["methods_train_validation_test_raman_regions"]) == per_class*2*8
    g = y["figure4_tumor_groups"]
    for labels in [("T1_T2","T3_T4"),("node_positive","node_negative"),
                   ("well_differentiated","moderately_differentiated","poorly_differentiated"),
                   ("smoking_positive","smoking_negative")]:
        assert [sum(g[k][i] for k in labels) for i in range(2)] == [ok,per_class]
    result["yan"] = {
        "development_test_people": [dev, held], "h_and_e_parents_train_validation_test":[p,v,t],
        "regions_train_validation_test": y["methods_train_validation_test_raman_regions"],
        "reader_figure3_correct_by_tissue_class_per_reader": [ok,per_class],
        "reader_figure3_correct_reviews_any_partition": [ok*2*reviewers,per_class*2*reviewers],
        "only_possible_held_out_correct_tissue_review_count_bounds": [
            max(0,ok-(per_class-held))*2*reviewers, min(ok,held)*2*reviewers, held*2*reviewers],
        "figure4_margins": g,
        "minimum_development_source_in_subgroup_given_3_held_out_tumors": {
            name: max(0,total-held) for name,(_,total) in g.items()}
    }
    print(json.dumps(result, sort_keys=True, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
