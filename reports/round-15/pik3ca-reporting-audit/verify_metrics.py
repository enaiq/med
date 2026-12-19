#!/usr/bin/env python3
"""Recompute the published PIK3CA metrics from PMC JATS and figure transcription."""
import argparse
import csv
import hashlib
import json
import re
import urllib.request
import xml.etree.ElementTree as ET
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13059889.1/"
HERE = Path(__file__).resolve().parent
XML = "PMC13059889.1.xml"
SOURCES = {
    XML: "0fad3f637c164a90559e42ce1d9641670c8762aa080207196bb5af25c3814ef1",
    "cbm-23-03-430-g002.jpg": "b595f9550b1fd910f12041daf98cec9b65c04bffef5a04fdb3cebf6714687fca",
    "cbm-23-03-430-g003a.jpg": "e3db606d04f542081802fb8653814880590c66c472939a8c16b16d7a0b27ad9c",
    "cbm-23-03-430-g003b.jpg": "b1a6751a4d3ae1fcbc167d2e42b97988ebdabaf4daa0287b520d59873385b7b1",
    "cbm-23-03-430-g004a.jpg": "023ecbb308e7ebf2604414f2dfe0d3211e835f1cf4e83c314f1d4271cbffa929",
    "cbm-23-03-430-g004b.jpg": "e384ed2e4fed0778a8d4d423245c1e2aa13d54d7eae63cf7b16760a4fb660c5b",
    "cbm-23-03-430-g005a.jpg": "e8486a33c37da01e37c74c09d0ff55b571433e0b05cb44f6f5336776848e5c5f",
    "cbm-23-03-430-g005b.jpg": "52a1b783d4ce08a679900fff9b489a9f32808f3023df4111b9d92ca5f003935b",
}
COHORTS = ["TCGA test set", "HBMU", "CMU", "SCU"]
MODELS = ["histopathology", "clinical", "mpm"]
HALF = Q("0.0005")


def fetch(name, src):
    if src:
        # Local names in the working cache may differ from publication names.
        alternate = "pik.xml" if name == XML else "pik-" + name.split("-")[-1]
        path = src / name
        blob = (path if path.is_file() else src / alternate).read_bytes()
    else:
        with urllib.request.urlopen(BASE + name, timeout=30) as f:
            blob = f.read()
    checksum = hashlib.sha256(blob).hexdigest()
    if checksum != SOURCES[name]:
        raise ValueError(f"{name}: SHA-256 {checksum} != {SOURCES[name]}")
    return blob


def xml_rows(root, tid):
    return [
        ["".join(s.itertext()).strip() for s in tr if s.tag in {"td", "th"}]
        for tr in root.findall(f".//table-wrap[@id='{tid}']//tr")
    ]


def digest_table4(root):
    selected = None
    table = {}
    for row in xml_rows(root, "tb004"):
        if row[0] in COHORTS:
            selected = row[0]
        elif selected and row[0].endswith("(95% CI)"):
            k = row[0].split()[0].lower()
            for model, cell in zip(MODELS, row[1:]):
                triple = re.findall(r"[0-9]+\.[0-9]+", cell)
                assert len(triple) == 3, cell
                table.setdefault((selected, model), {})[k] = list(map(Q, triple))
    assert len(table) == 12
    return table


def digest_table1(root):
    rows = {r[0]: r[1:] for r in xml_rows(root, "tb001")}
    return {
        site: [int(rows["PIK3CA wild type"][i].split()[0]), int(rows["PIK3CA mutant"][i].split()[0])]
        for i, site in enumerate(COHORTS)
    }


def metrics(tn, fp, fn, tp):
    return {
        "acc": Q(tn + tp, tn + fp + fn + tp),
        "sen": Q(tp, fn + tp),
        "spec": Q(tn, tn + fp),
        "f1": Q(2 * tp, 2 * tp + fp + fn),
    }


def accuracy(sen, spec, positive_fraction):
    return positive_fraction * sen + (1 - positive_fraction) * spec


def implied_positive_rate(acc, sen, spec):
    assert abs(spec - sen) > 2 * HALF
    limits = [(a - s) / (t - s) for a, t, s in
              product((acc - HALF, acc + HALF),
                      (sen - HALF, sen + HALF),
                      (spec - HALF, spec + HALF))]
    return min(limits), max(limits)


def number(q):
    """Round for JSON only, after exact-fraction decisions."""
    return round(float(q), 9)


def within_lattice(values, m, w, tied):
    # AUC is U/(m*w), with integer U without ties, half-integer U with ties.
    N = m * w * (2 if tied else 1)
    compatible = []
    for x in values:
        u = x * N
        lo = u.numerator // u.denominator
        nearest = min(abs(x - Q(lo, N)), abs(x - Q(lo + 1, N)))
        compatible.append(nearest <= HALF)
    return compatible


def audit(root, rows):
    t1, t4 = digest_table1(root), digest_table4(root)
    assert all(set(r) == {"auc", "acc", "f1", "sen", "spec"} for r in t4.values())
    entries = {}
    for r in rows:
        site, model = r["cohort"], r["model"]
        tn, fp, fn, tp = (int(r[k]) for k in ("tn", "fp", "fn", "tp"))
        w, m = tn + fp, fn + tp
        v = list(map(Q, [r[f"auc{i}"] for i in range(1, 6)]))
        tsum = t4[(site, model)]
        ap, lo, hi = tsum["auc"]
        midpoint_sequence = [lo + i * (hi - lo) / 4 for i in range(5)]
        a, s, t = (tsum[k][0] for k in ("acc", "sen", "spec"))
        expected_w, expected_m = t1[site]
        candidates = {}
        for label, p in (("mutant", Q(expected_m, expected_w + expected_m)),
                         ("wild_type", Q(expected_w, expected_w + expected_m))):
            value = accuracy(s, t, p)
            delta = a - value
            candidates[label] = {
                "expected_acc": number(value),
                "published_minus_expected_acc": number(delta),
                "consistent_at_display_precision": abs(delta) <= 2 * HALF,
                "consistent_allowing_half_a_percentage_point_per_metric": abs(delta) <= Q("0.010"),
            }
        if site == COHORTS[0]:
            # Whole cohort counts are not exact held-out TCGA counts.
            candidates = {}
        fm = metrics(tn, fp, fn, tp)
        rm = metrics(tp, fn, fp, tn)
        entries[r["panel"]] = {
            "source": r["source"],
            "model": model,
            "cohort": site,
            "true_wild_type_and_mutant": [w, m],
            "figure_matrix_true_rows_wild_type_then_mutant": [[tn, fp], [fn, tp]],
            "figure_metrics_mutant_positive": {k: number(v_) for k, v_ in fm.items()},
            "figure_metrics_wild_type_positive": {k: number(v_) for k, v_ in rm.items()},
            "table_4_point": {k: number(v_[0]) for k, v_ in tsum.items()},
            "table_4_positive_fraction_interval_from_acc_sen_spec": [
                number(x) for x in implied_positive_rate(a, s, t)
            ],
            "table_4_cf_fixed_same_cohort_interpretations": candidates,
            "figure_auc_fold_1_to_5": list(map(number, v)),
            "figure_auc_five_exact_arithmetic_grid_points": all(
                v[i] - v[i - 1] == v[1] - v[0] for i in range(2, 5)),
            "table_4_auc_ci": [number(lo), number(hi)],
            "figure_auc_exact_table_4_interval_grid": v == midpoint_sequence,
            "figure_auc_endpoints_equal_table_4_ci": min(v) == lo and max(v) == hi,
            "figure_auc_center_equals_table_4_auc": v[2] == ap,
            "figure_auc_average_minus_table_4_auc": number(sum(v) / 5 - ap),
            "figure_auc_no_ties_lattice_consistent_given_figure_margins": within_lattice(v, m, w, False),
            "figure_auc_half_pair_lattice_consistent_given_figure_margins": within_lattice(v, m, w, True),
        }
        assert accuracy(fm["sen"], fm["spec"], Q(m, m + w)) == fm["acc"]
        assert accuracy(rm["sen"], rm["spec"], Q(w, m + w)) == fm["acc"]
        if site != COHORTS[0]:
            assert [w, m] == t1[site], r["panel"]
    assert set(entries) == set("3C 3D 3E 3F 4C 4D 4E 4F 5A 5B 5C 5D".split())

    reported_split = [742, 195, 110]  # Figure 2, TCGA train / validation / test patient counts.
    n = sum(t1[COHORTS[0]])
    assert sum(reported_split) == n
    tcga_split = {
        "figure_2_patient_n": reported_split,
        "figure_2_wsi_n": [777, 225, 110],
        "figure_2_patient_percent": [number(Q(100 * count, n)) for count in reported_split],
        "methods_patient_percent": [80, 10, 10],
        "table_1_wild_type_and_mutant_n": t1[COHORTS[0]],
        "table_1_mutation_percent": number(Q(100 * t1[COHORTS[0]][1], n)),
        "figure_3c_4c_5a_mutation_percent": [
            number(Q(100 * entries[p]["true_wild_type_and_mutant"][1],
                     sum(entries[p]["true_wild_type_and_mutant"])))
            for p in ("3C", "4C", "5A")
        ],
    }
    endpoint_matches = [p for p, e in entries.items() if e["figure_auc_endpoints_equal_table_4_ci"]]
    exact_ci_grid = [p for p, e in entries.items() if e["figure_auc_exact_table_4_interval_grid"]]
    strict_fail = []
    generous_fail = []
    for p, e in entries.items():
        orientations = e["table_4_cf_fixed_same_cohort_interpretations"].values()
        if orientations and not any(o["consistent_at_display_precision"] for o in orientations):
            strict_fail.append(p)
        if orientations and not any(o["consistent_allowing_half_a_percentage_point_per_metric"] for o in orientations):
            generous_fail.append(p)

    # Arithmetic positive/negative controls: five models over common 26/26 patients.
    controls = [metrics(15 + i, 11 - i, 13 - i, 13 + i) for i in range(5)]
    means = {k: sum(m[k] for m in controls) / 5 for k in ("acc", "sen", "spec")}
    ans = accuracy(means["sen"], means["spec"], Q(1, 2))
    assert ans == means["acc"] and abs(ans - (means["acc"] - Q("0.01"))) > 2 * HALF
    assert strict_fail == ["3D", "4D", "4E", "4F", "5B", "5C", "5D"]
    assert exact_ci_grid == ["5A", "5C", "5D"]
    assert endpoint_matches == ["4C", "4E", "5A", "5B", "5C", "5D"]
    return {
        "source_sha256": {BASE + k: v for k, v in SOURCES.items()},
        "table_1_true_wild_type_and_mutant": t1,
        "tcga_patient_split": tcga_split,
        "external_table_4_denominator_comparisons": {
            "reported_external_models_times_cohorts": 9,
            "rows_failing_either_positive_class_within_printed_precision": strict_fail,
            "rows_failing_either_positive_class_with_up_to_0_005_per_metric": generous_fail,
        },
        "auc_annotation_comparisons": {
            "panels": 12,
            "fold_min_max_equal_table_4_bootstrap_interval": endpoint_matches,
            "all_five_match_four_equal_subdivisions_of_interval": exact_ci_grid,
        },
        "panels": entries,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-dir", type=Path, help="Directory with downloaded official files")
    parser.add_argument("--verify-figures", action="store_true", help="Also byte-verify source JPGs")
    args = parser.parse_args()
    root = ET.fromstring(fetch(XML, args.source_dir))
    if args.verify_figures:
        for name in SOURCES:
            if name != XML:
                fetch(name, args.source_dir)
    with (HERE / "figure-transcription.csv").open(newline="", encoding="utf8") as f:
        report = audit(root, list(csv.DictReader(f)))
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
