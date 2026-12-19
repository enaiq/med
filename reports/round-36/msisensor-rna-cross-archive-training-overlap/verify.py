#!/usr/bin/env python3
"""Reconcile public ICGC/PCAWG and NCI GDC metadata. Print aggregates only."""
import argparse
import csv
import hashlib
import io
import json
import re
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile
from openpyxl import load_workbook

HERE = Path(__file__).resolve().parent
OUT = json.loads((HERE / "sources.json").read_text(encoding="utf-8"))
TUMOR = 6
POPULAR = 8
POS = "MSI-H"
CANCERS = ("CRC", "STAD", "UCEC")
PROJECT = dict(CRC={"COAD-US", "READ-US"}, STAD={"STAD-US"}, UCEC={"UCEC-US"})


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def load(name, frozen):
    src = OUT["source_files"][name]
    if frozen:
        raw = (frozen / src["filename"]).read_bytes()
    else:
        req = urllib.request.Request(src["url"], headers={"User-Agent": "Scientific reproducibility audit/1.0"})
        with urllib.request.urlopen(req, timeout=90) as f:
            raw = f.read()
    if "canonical_sha256" in src:
        obj = json.loads(raw)["data"]
        # The API response order can vary; its linkage content must stay frozen.
        canonical = json.dumps(
            sorted((d["case_id"], d["submitter_id"], d["project"]["project_id"],
                    sorted((s["sample_id"], s["submitter_id"],
                            sorted((a["aliquot_id"], a["submitter_id"])
                                   for p in s.get("portions", [])
                                   for n in p.get("analytes", [])
                                   for a in n.get("aliquots", [])))
                           for s in d.get("samples", [])))
                   for d in obj["hits"]),
            separators=(",", ":"),
        ).encode()
        assert sha(canonical) == src["canonical_sha256"], (name, sha(canonical), "GDC mapping content changed")
        assert obj["pagination"]["total"] == len(obj["hits"])
        return obj["hits"]
    assert sha(raw) == src["sha256"], (name, sha(raw))
    return raw


def table(z, n):
    with ZipFile(io.BytesIO(z)) as zz:
        wb = load_workbook(io.BytesIO(zz.read(f"Table S{n}-done.xlsx")), read_only=True, data_only=True)
        try:
            return [r for r in wb.active.values if r[0] is not None]
        finally:
            wb.close()


def case(barcode):
    return "-".join(barcode.split("-")[:3])


def sample(barcode):
    return "-".join(barcode.split("-")[:4])


def auc(rows, column):
    notpos = [r[column] for r in rows if r[4] != POS]
    pos = [r[column] for r in rows if r[4] == POS]
    if not pos or not notpos:
        return None
    higher = sum(a > b for a in pos for b in notpos)
    ties = sum(a == b for a in pos for b in notpos)
    return (higher + 0.5 * ties) / (len(pos) * len(notpos))


def subset_result(rows):
    return {
        "rows": len(rows), "MSI_H_rows": sum(r[4] == POS for r in rows),
        "tumor_specific_auc": auc(rows, TUMOR), "MSI_popular_auc": auc(rows, POPULAR),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir", type=Path)
    a = p.parse_args()
    root = ET.fromstring(load("article", a.source_dir))
    texts = ["".join(e.itertext()) for e in root.findall(".//body//p")]
    method = next(t for t in texts if "1848 independent samples" in t and "SVM model" in t)
    results = next(t for t in texts if "247 independent samples from ICGC and CPTAC" in t)
    assert "247 RNA-seq" in method and "AUC value of 0.997" in results
    z = load("article_supplement", a.source_dir)
    ss8, ss9 = table(z, 8), table(z, 9)
    header, ss8 = ss8[1], ss8[2:]
    assert header[0] == "Sample ID" and header[12] == "Is in training set?"
    assert len(ss8) == 1675 and len({r[0] for r in ss8}) == 1675
    tcga = {r[0].upper(): r for r in ss8 if r[3] == "TCGA"}
    assert all(r[12] == "Yes" and r[1] == "Tumor" for r in tcga.values())
    icgc = {r[0].lower(): r for r in ss8 if r[3] == "ICGC"}
    cptac = [r for r in ss8 if r[3] == "CPTAC"]
    assert all(r[12] == "No" and r[1] == "Tumor" for r in [*icgc.values(), *cptac])
    assert (len(tcga), len(icgc), len(cptac)) == (1428, 141, 106)
    assert all(re.fullmatch(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-\d{2}[A-Z]-\d{2}[A-Z]-[A-Z0-9]{4}-\d{2}", k) for k in tcga)
    train_cases = {case(k) for k in tcga}
    train_samples = {sample(k) for k in tcga}

    sheet = csv.DictReader(io.StringIO(load("pca_sample_sheet", a.source_dir).decode()), delimiter="\t")
    by_pca_aliquot = defaultdict(list)
    for r in sheet:
        by_pca_aliquot[r["aliquot_id"].lower()].append(r)
    gdc = load("gdc_biospecimen", a.source_dir)
    by_gdc_aliquot = {}
    by_gdc_donor = {}
    for d in gdc:
        did, dbar = d["case_id"].lower(), d["submitter_id"].upper()
        assert did not in by_gdc_donor
        by_gdc_donor[did] = dbar
        for s in d.get("samples", []):
            for n in s.get("portions", []):
                for m in n.get("analytes", []):
                    for x in m.get("aliquots", []):
                        u = x["aliquot_id"].lower()
                        assert u not in by_gdc_aliquot
                        by_gdc_aliquot[u] = (did, dbar, s["sample_id"], s["submitter_id"].upper(),
                                              x["submitter_id"].upper(), d["project"]["project_id"])
    all_counts = defaultdict(Counter)
    score_counts = Counter()
    label_transition = Counter()
    sub = defaultdict(list)
    mapped_donors = set()
    mapped_samples = set()
    mapped_barcodes = set()
    for i, r in icgc.items():
        pp, = by_pca_aliquot[i]
        did, dbar, sid, sbar, abar, project = by_gdc_aliquot[i]
        assert did == pp["submitter_donor_id"].lower() and by_gdc_donor[did] == dbar
        assert case(abar) == dbar and sample(abar) == sbar
        assert pp["dcc_project_code"] in PROJECT[r[2]]
        assert project.removeprefix("TCGA-") == pp["dcc_project_code"].removesuffix("-US")
        assert pp["library_strategy"] == "RNA-Seq" and pp["dcc_specimen_type"] == "Primary tumour - solid tissue"
        mapped_donors.add(did)
        mapped_samples.add(sid)
        mapped_barcodes.add(abar)
        d_hit, s_hit, a_hit = dbar in train_cases, sbar in train_samples, abar in tcga
        for c in (r[2], "ALL"):
            out = all_counts[c]
            out["ICGC_test_rows"] += 1
            out["PCAWG_unique_aliquot_match"] += 1
            out["PCAWG_project_" + pp["dcc_project_code"]] += 1
            out["GDC_aliquot_and_donor_match"] += 1
            out["shared_TCGA_donor"] += d_hit
            out["shared_TCGA_tissue_sample_barcode"] += s_hit
            out["shared_TCGA_full_aliquot_barcode"] += a_hit
            sub[c, "all_ICGC"].append(r)
            if not d_hit:
                sub[c, "no_training_donor_match"].append(r)
            else:
                sub[c, "same_training_donor"].append(r)
        assert (d_hit, s_hit, a_hit) in {(True, True, True), (False, False, False)}
        if a_hit:
            old = tcga[abar]
            assert old[2] == r[2]
            label_transition[(old[4], r[4])] += 1
            score_counts["tumor_specific_exact"] += old[TUMOR] == r[TUMOR]
            score_counts["MSI_popular_exact"] += old[POPULAR] == r[POPULAR]
            score_counts["both_exact"] += old[TUMOR] == r[TUMOR] and old[POPULAR] == r[POPULAR]
    assert len(mapped_donors) == len(mapped_samples) == len(mapped_barcodes) == len(icgc)
    # Stratified positive control: eight external S9 study/cancer AUROCs exactly
    # reproduce from continuous scores in S8; non-matching cases are a negative linkage control.
    positive_control = []
    for r in ss9[2:]:
        if r[0] not in {"ICGC", "CPTAC"} or r[2] not in {
            "MSIsensor-RNA (tumor-specific model)", "MSIsensor-RNA (MSI-popular model)"
        }:
            continue
        data = cptac if r[0] == "CPTAC" else sub[r[3], "all_ICGC"]
        score_col = TUMOR if "tumor-specific" in r[2] else POPULAR
        computed = auc(data, score_col)
        assert len(data) == r[1] and abs(computed - r[4]) < 1e-12
        positive_control.append({"source": r[0], "cancer": r[3], "model": r[2], "reported": r[4], "recomputed": computed})
    assert len(positive_control) == 8
    clean = sub["ALL", "no_training_donor_match"]
    overlap = all_counts["ALL"]["shared_TCGA_full_aliquot_barcode"]
    return {
        "universe": {"TCGA_train_rows": len(tcga), "TCGA_train_distinct_donors": len(train_cases),
                     "TCGA_train_distinct_tissue_sample_barcodes": len(train_samples),
                     "ICGC_test_rows": len(icgc), "CPTAC_test_rows": len(cptac),
                     "GDC_queried_projects": 4, "GDC_case_records": len(by_gdc_donor),
                     "GDC_aliquot_records": len(by_gdc_aliquot),
                     "declared_external_bulk_RNAseq_rows": len(icgc) + len(cptac),
                     "verified_overlap_aliquot_rows_lower_bound": overlap,
                     "verified_overlap_fraction_lower_bound": overlap / (len(icgc) + len(cptac))},
        "linkage_by_cancer": all_counts,
        "score_matches_for_exact_aliquot_pairs": score_counts,
        "label_crosswalk_for_exact_aliquot_pairs": {"train_" + k[0] + "__test_" + k[1]: v for k, v in label_transition.items()},
        "external_scores_from_S8": {c: {kind: subset_result(sub[c,kind]) for kind in
                                       ("all_ICGC", "no_training_donor_match", "same_training_donor")}
                                    for c in (*CANCERS, "ALL")},
        "CPTAC_only": subset_result(cptac),
        "descriptive_pool_CPTAC_and_ICGC_without_training_donor_match": subset_result(cptac + clean),
        "positive_control_published_S9_AUC_matches": positive_control,
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, sort_keys=True))
