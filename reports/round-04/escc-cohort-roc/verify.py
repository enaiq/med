#!/usr/bin/env python3
"""Recompute cohort identity and published summary contrasts. Python 3.10+ & openpyxl."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import sha256
from io import BytesIO
import itertools
import json
from math import exp, log, sqrt
from pathlib import Path
import re
from statistics import NormalDist
from time import sleep
from urllib.request import Request, urlopen
from zipfile import ZipFile

SERIES = ("GSE53622", "GSE53624", "GSE53625")
Z95 = NormalDist().inv_cdf(.975)
T95 = {1: 12.706204736432095, 2: 4.302652729696142, 3: 3.182446305284263}
ACC = re.compile(r"^\^SAMPLE = (GSM[0-9]+)$")
TITLE = re.compile(r"^!Sample_title = (cancer|normal) tissue from patient (\S+)$")
IDS = re.compile(r"^!Series_sample_id = (GSM[0-9]+)$")


def check(condition, message):
    if not condition:
        raise ValueError(message)


def verified_bytes(name, record, source_dir):
    wanted = record["sha256"]
    if source_dir:
        b = (source_dir / name).read_bytes()
        actual = sha256(b).hexdigest()
        check(actual == wanted, f"{name}: SHA-256 {actual} != {wanted}")
        return b
    errors = []
    for attempt in range(3):
        for url in (u for u in (record["url"], record.get("alt_url")) if u):
            try:
                req = Request(url, headers={"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) Chrome/135.0"})
                with urlopen(req, timeout=25) as f:
                    b = f.read()
                actual = sha256(b).hexdigest()
                check(actual == wanted, f"{name}: SHA-256 {actual} != {wanted}")
                return b
            except (OSError, ValueError) as exc:
                errors.append(f"{url}: {exc}")
        sleep(attempt + 1)
    raise RuntimeError(f"{name}: " + "; ".join(errors))


def source_blobs(m, source_dir, verify_publications):
    wanted = [(name, item) for name, item in m["sources"].items()
              if item["role"] == "compute" or verify_publications]
    def get(pair):
        name, item = pair
        return name, verified_bytes(name, item, source_dir)
    with ThreadPoolExecutor(max_workers=8) as pool:
        return dict(pool.map(get, wanted))


def read_samples(series, sample_soft, series_soft):
    lines = sample_soft.decode("utf-8").splitlines()
    parsed = {}
    current = None
    headers = set()
    for line in lines:
        acc = ACC.fullmatch(line)
        if acc:
            current = acc[1]
            check(current not in headers, f"{series}: duplicate GSM block")
            headers.add(current)
        if line.startswith("!Sample_title = "):
            match = TITLE.fullmatch(line)
            check(match is not None and current is not None and current not in parsed,
                  f"{series}: unexpected SOFT title or record")
            parsed[current] = (match[1], match[2])
    series_lines = series_soft.decode("utf-8").splitlines()
    geo_series_list = {e[1] for row in series_lines if (e := IDS.fullmatch(row))}
    check(headers == parsed.keys() == geo_series_list, f"{series}: series and GSM listings differ")
    pairs = Counter(parsed.values())
    pids = {p for _, p in pairs}
    check(all(pairs[("cancer", p)] == pairs[("normal", p)] == 1 for p in pids),
          f"{series}: inconsistent paired specimen counts")
    return parsed, pids


def read_clinical(blob, sheet, geo_pids):
    from openpyxl import load_workbook
    wb = load_workbook(BytesIO(gzip.decompress(blob)), read_only=True, data_only=True)
    try:
        rows = iter(wb[sheet].values)
        hdr = next(rows)
        id_col = hdr.index("Patient ID")
        mon_col = hdr.index("Survival time(months)")
        event_col = hdr.index("Death at FU")
        raw = {}
        invalid = 0
        short = 0
        eligible = set()
        for row in rows:
            if not any(x is not None for x in row):
                continue
            sample = re.fullmatch(r"ec([0-9]+)", str(row[id_col]).strip(), re.I)
            check(sample is not None and sample[1] not in raw, "Unexpected clinical case code")
            pid = sample[1]
            tm, status = row[mon_col], str(row[event_col]).strip().lower()
            raw[pid] = None
            if not isinstance(tm, (float, int)) or status not in {"yes", "no"}:
                invalid += 1
            elif tm < 1:  # Original workbook months reflect 30-day units.
                short += 1
            else:
                eligible.add(pid)
        check(raw.keys() == geo_pids, "Clinical patient IDs and paired-case titles differ")
        return eligible, {"patients": len(raw), "missing_status_or_time": invalid,
                          "OS_lt_one_30_day_month": short, "eligible": len(eligible)}
    finally:
        wb.close()


def token_hash(values):
    return sha256(("\n".join(sorted(values)) + "\n").encode()).hexdigest()


def hk_sensitivity(values):
    yi = [log(r["hr"]) for r in values]
    vi = [((log(r["high"]) - log(r["low"])) / (2 * Z95)) ** 2 for r in values]
    k = len(values)
    w = [1 / v for v in vi]
    wt = sum(w)
    estimate = sum(a * b for a, b in zip(w, yi)) / wt
    q = sum(a * (b - estimate) ** 2 for a, b in zip(w, yi))
    c = wt - sum(a * a for a in w) / wt
    tau2_dl = max(0., (q - k + 1) / c)
    w = [1 / (v + tau2_dl) for v in vi]
    wt = sum(w)
    estimate = sum(a * b for a, b in zip(w, yi)) / wt
    hksj_scale = sum(a * (b - estimate) ** 2 for a, b in zip(w, yi)) / (k - 1)
    delta = T95[k - 1] * sqrt(hksj_scale / wt)
    return {"cohorts": [r["cohort"] for r in values], "hr": round(exp(estimate), 6),
            "hk_95ci": [round(exp(estimate - delta), 6), round(exp(estimate + delta), 6)],
            "Q": round(q, 6), "tau_squared_dl": round(tau2_dl, 6)}


def audit(m, blobs):
    rs = {k: read_samples(k, blobs[k+".samples.soft"], blobs[k+".series.soft"]) for k in SERIES}
    pat = {k: v[1] for k, v in rs.items()}
    check(pat["GSE53625"] == pat["GSE53624"] | pat["GSE53622"], "Patient set union mismatch")
    check(not (pat["GSE53624"] & pat["GSE53622"]), "Children share patient tokens")
    check(rs["GSE53625"][0] == (rs["GSE53624"][0] | rs["GSE53622"][0]),
          "SuperSeries GSM mappings differ from the two child series")
    cohorts = {}
    overlaps = {}
    for k, (d, p) in rs.items():
        cohorts[k] = {"GSM_records": len(d), "tumour_GSM_records": sum(t == "cancer" for t, _ in d.values()),
                      "paired_patients": len(p), "GSM_list_SHA256": token_hash(d)}
    for a,b in itertools.combinations(SERIES, 2):
        overlap = set(rs[a][0]) & set(rs[b][0])
        overlaps[a + "/" + b] = {"GSM_records": len(overlap), "patients": len(pat[a] & pat[b])}
    eligible = {}
    filter_stats = {}
    for name, item in m["cohort_source_deposition"]["clinical"].items():
        eligible[name], filter_stats[name] = read_clinical(blobs[item["file"]], item["sheet"], pat[name])
        eligible[name+"-genomic"] = {g for g,(role,p) in rs[name][0].items()
                                    if role == "cancer" and p in eligible[name]}
    U = len(pat["GSE53625"])
    p = m["primary"]
    ntrain, nextgeo = p["geo_training_n"], p["geo_reported_external_n"]
    train = eligible["GSE53622"] | eligible["GSE53624"]
    val = eligible["GSE53624"]
    check(len(train) == ntrain and len(val) == nextgeo, "Clinical reconstruction misses article counts")
    matches = []
    for row in p["roc_readings"]:
        for t1,t2,v1,v2 in zip(row["years_time_label"], row["years_figure_7"],
                              row["auc_time_label"], row["auc_figure_7"]):
            matches.append((t1,t2,v1,v2))
    forest = m["accompanying"]["transcribed_forest_rows"]
    check(all(len(pat[r["cohort"]]) == r["n"] for r in forest if r["cohort"] in pat),
          "Forest counts and registered patient totals differ")
    forest_g = [row for row in forest if row["cohort"] in pat]
    jtd_low = ntrain + nextgeo - U
    wtrain = m["accompanying"]["training_n"]
    check(wtrain + m["accompanying"]["testing_n"] == U, "Wang split totals differ from parent")
    if "wang-forest.docx" in blobs:
        with ZipFile(BytesIO(blobs["wang-forest.docx"])) as z:
            observed = sha256(z.read("word/media/image1.tiff")).hexdigest()
        check(observed == m["accompanying"]["image_sha256"], "Supplementary Figure S1 image hash mismatch")
    return {
        "GEO": {"cohorts": cohorts, "overlaps": overlaps,
                "GSE53625_exact_union_of_disjoint_children_at_GSM_and_patient_level": True},
        "JTD": {"public_count_bound": {"min_training_overlap": jtd_low, "max_training_overlap": nextgeo,
                                      "denominator": nextgeo, "min_fraction": round(jtd_low / nextgeo, 8)},
                "clinical_filter": filter_stats,
                "clinical_reconstruction": {"train": len(train), "reported_external": len(val),
                                            "overlap": len(train & val),
                                            "filtered_external_tumour_GSM_list_SHA256": token_hash(eligible["GSE53624-genomic"])},
                "same_printed_AUC_values": sum(x[2]==x[3] for x in matches),
                "AUC_values_compared": len(matches),
                "different_time_labels": sum(x[0]!=x[1] for x in matches),
                "scope": "Visual transcription comparisons; reconstruction uses stated clinical filters."},
        "Wang_2025": {"forest_row_total": sum(r["n"] for r in forest),
                      "maximum_unique_people": U + forest[-1]["n"],
                      "GEO_patients_appearing_twice": U,
                      "training_overlap_in_child_union": wtrain,
                      "training_overlap_child_bounds": {k: [max(0, wtrain + len(pat[k]) - U), min(wtrain, len(pat[k]))]
                                                         for k in SERIES[:2]},
                      "original_GEO_percentage_weight": round(sum(r["weight_percent"] for r in forest_g),4),
                      "presented_all_rows_approximation": hk_sensitivity(forest),
                      "sensitivity_parent_and_TCGA": hk_sensitivity([forest[0],forest[-1]]),
                      "sensitivity_two_disjoint_children_and_TCGA": hk_sensitivity(forest[1:]),
                      "scope": "Sensitivity uses rounded printed row HR/95% CIs and DL/HK; deduplicating rows does not establish external validation."},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=Path(__file__).with_name("sources.json"))
    parser.add_argument("--source-dir", type=Path, help="Use local originals named as keys in sources.json")
    parser.add_argument("--verify-publications", action="store_true",
                        help="Also check paper, image and supplement binary SHA-256s")
    arguments = parser.parse_args()
    m=json.loads(arguments.manifest.read_text(encoding="utf-8"))
    blobs=source_blobs(m, arguments.source_dir, arguments.verify_publications)
    print(json.dumps(audit(m,blobs), indent=2, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
