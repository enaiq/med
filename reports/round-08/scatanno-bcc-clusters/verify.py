#!/usr/bin/env python3
"""Recompute the published BCC metric and partition with four pinned public files.

No third-party libraries, proprietary data, or execution of the author's code.
Use --source-dir /path/to/inputs to read the local files listed in INPUTS.
"""
import argparse
import ast
from collections import Counter
import csv
from fractions import Fraction
import gzip
import io
import itertools
import json
from hashlib import sha256
from pathlib import Path
import re
from urllib.request import Request, urlopen

COMMIT = "a45de92bc98ff2e7fb6ab9146c12c895ae399ed4"
GH = "https://raw.githubusercontent.com/Yijia-Jiang/scATAnno-main/" + COMMIT + "/"
INPUTS = {
    "tutorial": (
        "scat/doc/tutorials/demo_BCC_multiple_samples.ipynb",
        GH + "doc/tutorials/demo_BCC_multiple_samples.ipynb",
        "a59a7f2e6baf5ae64e359cbf2d7b7489f38f0d743d748bc1ac976f78212f365d"),
    "implementation": (
        "scat/scATAnno/scATAnno_assignment.py",
        GH + "scATAnno/scATAnno_assignment.py",
        "b8adaa6424c082770056012d8af67bb57e0afe34d6aa25737f11d255f139cc69"),
    "upstream_GEO_metadata": (
        "satpathy-TME-all.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE129nnn/GSE129785/suppl/"
        "GSE129785_scATAC-TME-All.cell_barcodes.txt.gz",
        "408196c20665ae779c88ef5904bff67aa04ad0d06b7306ea12a2acf8739ea80a"),
    "figure_3": (
        "scat-fig3.webp",
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC13568823.1/qzaf108f3.webp",
        "eb7844f158789c584b3bff2b4621fcf95b266b59ca808f072ba19a1c4cc3b3a9"),
}
SAMPLES = ("SU007_Total_Post", "SU010_Total_Pre")
FIG3G_SUPPORT = [147, 140, 118, 102, 51, 48, 44, 29, 25, 23, 23, 21, 19, 16]
NUMBER = r"([0-9]+[.][0-9]+)"
PERF_ROW = re.compile(r"^\s*[0-9]+\s+(.+?)\s+" + r"\s+".join([NUMBER] * 5) + r"\s*$")


def load_inputs(source_dir):
    files, provenance = {}, {}
    for key, (relpath, url, expected) in INPUTS.items():
        if source_dir:
            raw = (source_dir / relpath).read_bytes()
        else:
            with urlopen(Request(url, headers={"User-Agent": "Reproducibility audit/1.0"}),
                         timeout=40) as response:
                raw = response.read(16 * 1024 * 1024 + 1)
            if len(raw) > 16 * 1024 * 1024:
                raise ValueError(key + " exceeds expected size")
        obtained = sha256(raw).hexdigest()
        if obtained != expected:
            raise ValueError(f"SHA-256 mismatch for {key}: {obtained}")
        files[key] = raw
        provenance[key] = dict(url=url, sha256=obtained, bytes=len(raw), local_path=relpath)
    return files, provenance


def outputs(cell):
    return "\n".join("".join(block.get("data", {}).get("text/plain", block.get("text", [])))
                     for block in cell["outputs"])


def audit(files):
    tutorial = json.loads(files["tutorial"])
    cells = {c["execution_count"]: c for c in tutorial["cells"]
             if c["cell_type"] == "code" and c["execution_count"] is not None}
    source = {i: "".join(c["source"]) for i, c in cells.items()}
    for i in (17, 36):
        assert "BCC_study_metadata.csv" in source[i]
        assert "left_index=True, right_index=True" in source[i]
        assert all(s in source[i] for s in SAMPLES)
    for i in (20, 39):
        assert re.search(r'scATAnno_cluster_assign\(.*cluster_col\s*=\s*"Clusters",\s*UMAP=False', source[i])
    assert '["cluster_annotation"] == "Immune Cells"' in source[22]
    assert "isin(immune_cells.index)" in source[27]
    assert 'paper_anno_col="true_label"' in source[43]
    assert 'cluster_anno_col = "cluster_annotation"' in source[43]
    assert "cell_level_df.mean()" in source[46]
    assert '["f1_score"]' in source[46] and '"weighted avg"' in source[46]
    implementation = files["implementation"].decode()
    tree = ast.parse(implementation)
    parts = implementation.splitlines()
    defs = {n.name: "\n".join(parts[n.lineno-1:n.end_lineno]) for n in tree.body
            if isinstance(n, ast.FunctionDef)}
    vote = defs["cluster_annotation_anndata"]
    branch = defs["scATAnno_cluster_assign"]
    assert "groupby(cluster_col)[prediction_col].value_counts()" in vote
    assert "np.argmax" in vote and "cluster_group_anno[key]" in vote
    assert "true_label" not in vote and "true_label" not in branch
    assert "if cluster_col is None:" in branch and "sc.tl.leiden" in branch
    assert 'cluster_col = cluster_col, prediction_col = "2.corrected_celltype"' in branch

    both = outputs(cells[27])
    selected_counts = tuple(int(re.search(re.escape(sample) + r"\n.*?= ([0-9]+) ×",
                                           both, re.DOTALL).group(1)) for sample in SAMPLES)
    assert int(re.search(r"Total immune cells: (\d+)", both).group(1)) == sum(selected_counts)
    total_cells = list(map(int, re.findall(r"View of AnnData object with n_obs × n_vars = ([0-9]+) ×",
                                          outputs(cells[6]))))
    assert len(total_cells) == 2
    # Cell 6 prints SU010 then SU007; maintain SAMPLES order in all outputs.
    assert source[6].index("print(SU010_Total_Pre)") < source[6].index("print(SU007_Total_Post)")
    documented_totals = tuple(reversed(total_cells))

    needed = ("Group", "Clusters")
    with io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(files["upstream_GEO_metadata"])),
                          encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        assert set(needed).issubset(reader.fieldnames)
        geo = Counter(tuple(row[key] for key in needed) for row in reader if row["Group"] in SAMPLES)
    labels = sorted({label for _, label in geo}, key=lambda label: int(label.removeprefix("Cluster")))
    counts = {label: tuple(geo[s, label] for s in SAMPLES) for label in labels}
    original_totals = tuple(sum(col) for col in zip(*counts.values()))
    assert original_totals == documented_totals == (666, 1071)

    per_class = {}
    for line in outputs(cells[44]).splitlines():
        m = PERF_ROW.fullmatch(line)
        if m:
            label, precision, recall, f1, support, _ = m.groups()
            per_class[label] = dict(precision=Fraction(precision), recall=Fraction(recall),
                                    f1=Fraction(f1), support=int(Fraction(support)))
    true_classes = {label: values for label, values in per_class.items()
                    if label not in {"macro avg", "weighted avg"} and values["support"] > 0}
    assert len(true_classes) == 14
    assert per_class["unknown"]["support"] == 0
    assert sorted(v["support"] for v in true_classes.values()) == sorted(FIG3G_SUPPORT)
    assert {k for k, v in true_classes.items() if v["recall"] != 1} == {"Th1"}
    assert true_classes["Th1"]["support"] == 23 and true_classes["Th1"]["recall"] == 0
    outcomes = source[41]
    assert '== "unknown"' in outcomes and '"Consistent"' in outcomes
    n = sum(v["support"] for v in true_classes.values())
    same = sum(v["recall"] * v["support"] for v in true_classes.values())
    weighted_f1 = sum(v["f1"] * v["support"] for v in true_classes.values()) / n
    balanced = sum(v["recall"] for v in true_classes.values()) / len(true_classes)
    micro = same / n
    assert n == sum(selected_counts) == 806
    assert balanced == Fraction(13, 14) and micro == weighted_f1 == Fraction(783, 806)
    assert re.search(r"Accuracy\s+0[.]928571", outputs(cells[47]))
    assert re.search(r"Weighted F1\s+0[.]971464", outputs(cells[47]))

    def pair_for(group):
        return tuple(sum(col) for col in zip(*(counts[label] for label in group)))

    candidates = [(group, pair_for(group)) for group in itertools.combinations(labels, len(true_classes))]
    exact = [group for group, pair in candidates if pair == selected_counts]
    assert exact == [tuple(f"Cluster{i}" for i in range(1, 15))]
    assert sorted(sum(counts[label]) for label in exact[0]) == sorted(FIG3G_SUPPORT)
    cls = lambda size: [name for name, v in true_classes.items() if v["support"] == size]
    return {
        "sample_order": SAMPLES,
        "published_notebook_cells": dict(metadata_joins=[17, 36], prior_cluster_votes=[20, 39],
                                         stage1_selection=[22, 27], metrics=[43, 44, 45, 46, 47]),
        "full_counts": original_totals,
        "selected_counts": selected_counts,
        "reconstructed_immune_partition": exact[0],
        "excluded_count": sum(original_totals) - n,
        "whole_cluster_search": dict(n_clusters=len(labels), choose=len(true_classes),
                                     combinations=len(candidates), joint_count_matches=len(exact),
                                     first_sample_only_matches=sum(pair[0] == selected_counts[0]
                                                                   for _, pair in candidates),
                                     combined_total_only_matches=sum(sum(pair) == n for _, pair in candidates),
                                     shifted_same_total_target=(619, 187),
                                     shifted_joint_matches=sum(pair == (619, 187) for _, pair in candidates)),
        "upstream_clusters": [dict(cluster=label, counts=counts[label], total=sum(counts[label]),
                                   included=label in exact[0],
                                   size_compatible_class_labels=cls(sum(counts[label])) if label in exact[0] else [])
                              for label in labels],
        "published_class_support_counts": {k: v["support"] for k, v in true_classes.items()},
        "all_unknown_category": {"label": "Th1", "count": 23},
        "metrics": {
            label: dict(exact=str(value), decimal=float(value))
            for label, value in {"figure_3H_accuracy": balanced, "weighted_F1": weighted_f1,
                                 "micro_cell_accuracy": micro}.items()
        },
        "figure_3G_manual_support_transcription": FIG3G_SUPPORT,
        "source_quality_controls": {
            "all_GEO_counts_match_notebook": True,
            "both_notebook_stages_supply_original_clusters": True,
            "vote_implementation_uses_predictions_not_true_label": True,
            "all_notebook_class_supports_match_publisher_figure": True,
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    args = parser.parse_args()
    inputs, provenance = load_inputs(args.source_dir)
    result = {"paper_doi": "10.1093/gpbjnl/qzaf108", "author_code_commit": COMMIT,
              "source_provenance": provenance, **audit(inputs)}
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
