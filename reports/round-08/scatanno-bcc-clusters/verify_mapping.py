#!/usr/bin/env python3
"""Check cluster type mapping plus conditional atlas donor-split sensitivity."""
import argparse
from collections import Counter
import csv
import gzip
from hashlib import sha256
import io
from itertools import combinations
import json
from pathlib import Path
from urllib.request import Request, urlopen

from verify import COMMIT, INPUTS, SAMPLES, audit, load_inputs

LABEL_IMAGE = "https://raw.githubusercontent.com/Yijia-Jiang/scATAnno-main/" + COMMIT + (
    "/doc/_static/img/1.Reference_details-TIL.png"
)
LABEL_SHA = "69ede6b3c6d350a94b65329221d6b79a044cf9224d5cbb6710cbabe9a7954f4b"
# Manual transcription of the 20 numbered labels in the upstream figure reprinted
# in the authors' reference details. The 14 immune classes are rows 1–14.
LABELS = [
    "Naive CD4 T", "Th17", "Tfh", "Treg", "Naive CD8 T", "Th1", "Memory CD8 T",
    "CD8 TEx", "Effector CD8 T", "NK1", "NK2", "B", "Plasma B", "Myeloid",
    "Endothelial", "Fibroblasts", "Tumor 1", "Tumor 2", "Tumor 3", "Tumor 4",
]
SAME_DONOR_OTHER_VISIT = "SU010_Total_Post"
ATLAS_N_SAMPLES = 17
ATLAS_N_CELLS = 22008


def verify(source_dir):
    files, _ = load_inputs(source_dir)
    original = audit(files)
    if source_dir:
        label_image = (source_dir / "til-details.png").read_bytes()
    else:
        with urlopen(Request(LABEL_IMAGE, headers={"User-Agent": "Reproducibility audit/1.0"}),
                     timeout=40) as r:
            label_image = r.read(1024 * 1024)
    if sha256(label_image).hexdigest() != LABEL_SHA:
        raise ValueError("Reference illustration checksum mismatch")
    mappings = {f"Cluster{i}": label for i, label in enumerate(LABELS, 1)}
    class_checks = []
    for cluster in original["upstream_clusters"]:
        if not cluster["included"]:
            continue
        label = mappings[cluster["cluster"]]
        n = original["published_class_support_counts"][label]
        assert n == cluster["total"]
        class_checks.append(dict(cluster=cluster["cluster"], upstream_label=label,
                                 included_counts=cluster["counts"], published_support=n))
    with io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(files["upstream_GEO_metadata"])),
                          encoding="utf-8", newline="") as fh:
        geo = Counter(row["Group"] for row in csv.DictReader(fh, delimiter="\t")
                      if row["Clusters"] in original["reconstructed_immune_partition"])
    query_holdout = sorted(s for s in geo if s not in SAMPLES)
    donor_holdout = [s for s in query_holdout if s != SAME_DONOR_OTHER_VISIT]
    assert all(s.split("_")[0] not in {t.split("_")[0] for t in SAMPLES} for s in donor_holdout)

    def summarize(x):
        subsets = [(sum(geo[s] for s in subset), subset)
                   for subset in combinations(x, ATLAS_N_SAMPLES)]
        exact = [subset for n, subset in subsets if n == ATLAS_N_CELLS]
        return {
            "eligible_upstream_samples": len(x),
            "combinations": len(subsets),
            "exact_if_all_original_immune_cells_per_included_sample": len(exact),
            "exact_matches_including_test_donor_other_visit": sum(SAME_DONOR_OTHER_VISIT in s for s in exact),
            "at_least_target_if_cells_may_be_subset": sum(n >= ATLAS_N_CELLS for n, _ in subsets),
        }

    splits = {"exclude_two_query_samples": summarize(query_holdout),
              "exclude_all_samples_from_both_query_donors": summarize(donor_holdout)}
    assert splits["exclude_two_query_samples"]["exact_if_all_original_immune_cells_per_included_sample"] == 2
    assert splits["exclude_two_query_samples"]["exact_matches_including_test_donor_other_visit"] == 2
    assert splits["exclude_all_samples_from_both_query_donors"]["at_least_target_if_cells_may_be_subset"] == 4622
    return {
        "source_figure": "https://www.nature.com/articles/s41587-019-0206-z/figures/4",
        "source_figure_open_reproduction": LABEL_IMAGE,
        "source_figure_open_reproduction_sha256": LABEL_SHA,
        "upstream_GEO_sha256": INPUTS["upstream_GEO_metadata"][2],
        "sample_order": SAMPLES,
        "cluster_to_label_checks": class_checks,
        "atlas_sensitivity": {
            "reported_reference_samples": ATLAS_N_SAMPLES,
            "reported_reference_cells": ATLAS_N_CELLS,
            "other_visit_original_immune_cells": geo[SAME_DONOR_OTHER_VISIT],
            "observed_atlas_membership": "not determined",
            **splits,
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.source_dir), indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
