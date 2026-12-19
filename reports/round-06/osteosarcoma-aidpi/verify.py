#!/usr/bin/env python3
"""Read-only reproduction of the GSE21257/GSE33382 specimen crosswalk.

Python 3.10+ and NumPy. Default fetches two GEO matrices (~37 MB).
--publications verifies linked publication files (~31 MB).
--raw-prefix independently repeats 212 small range requests (~14 MB).
--raw-full fetches six complete file pairs, ~140 MB compressed.
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import time
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
import zlib
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlparse

import numpy as np


HERE = Path(__file__).resolve().parent
TISSUE_PREFIX = "High-grade osteosarcoma pre-chemotherapy biopsy "
RAW_SUFFIX = re.compile(r"^(?P<barcode>\d+_[A-F])_(?P<chip>[12])\.txt\.gz$")
N_PREFIX = 65536


def sha(b):
    return hashlib.sha256(b).hexdigest()


def download(url, prefix_bytes=None):
    headers = {"Accept-Encoding": "identity", "User-Agent": "Open GEO audit verification"}
    if prefix_bytes:
        headers["Range"] = f"bytes=0-{prefix_bytes - 1}"
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=45) as r:
                data = r.read()
                if not prefix_bytes:
                    return data, len(data)
                cr = r.headers.get("Content-Range", "")
                assert r.status == 206 and len(data) == prefix_bytes, (url, r.status)
                assert cr.startswith(f"bytes 0-{prefix_bytes - 1}/"), (url, cr)
                return data, int(cr.split("/")[-1])
        except (OSError, AssertionError):
            if attempt == 2:
                raise
            time.sleep(attempt + 1)


def read_source(where, size, digest):
    b, n = download(where)
    assert n == size and sha(b) == digest, (where, n, sha(b))
    return b


def parse_matrix(spec):
    binary = read_source(spec["url"], spec["size"], spec["sha256"])
    hdr, matrix = gzip.decompress(binary).decode("utf-8").split(
        "!series_matrix_table_begin\n", 1
    )
    metadata = {}
    for row in csv.reader(io.StringIO(hdr), delimiter="\t"):
        if len(row) > 1 and row[0].startswith("!Sample_"):
            metadata.setdefault(row[0], []).append(row[1:])
    reader = csv.reader(io.StringIO(matrix), delimiter="\t")
    numbers = next(reader)[1:]
    assert numbers == metadata["!Sample_geo_accession"][0]
    assert len(numbers) == len(set(numbers))
    probes = {}
    for row in reader:
        if len(row) == 1:
            assert row[0] == "!series_matrix_table_end"
            break
        assert len(row) == len(numbers) + 1 and row[0] not in probes
        probes[row[0]] = np.asarray(row[1:], dtype=np.float64)
    return metadata, probes


def tissue_metadata(meta, index):
    return {
        k: v for l in meta["!Sample_characteristics_ch1"]
        for k, colon, v in [l[index].partition(": ")] if colon
    }


def chip_files(meta):
    out = {}
    for i, gsm in enumerate(meta["!Sample_geo_accession"][0]):
        for tag in meta["!Sample_supplementary_file"]:
            url = tag[i].replace("ftp://ftp.", "https://ftp.", 1)
            filename = urlparse(url).path.split("/")[-1]
            assert filename.startswith(f"{gsm}_"), (gsm, filename)
            suffix = filename.removeprefix(f"{gsm}_")
            assert RAW_SUFFIX.fullmatch(suffix), suffix
            assert suffix not in out, "duplicate exact physical chip within one registry"
            out[suffix] = (i, url)
    return out


def pearson(a, b):
    a = a - a.mean(axis=0)
    b = b - b.mean(axis=0)
    a = a / np.linalg.norm(a, axis=0)
    b = b / np.linalg.norm(b, axis=0)
    return a.T @ b


def compare_matrices(sources, expected):
    sources = sources["geo_matrices"]
    with ThreadPoolExecutor(2) as ex:
        (am, a), (bm, b) = ex.map(parse_matrix, (sources["GSE21257"], sources["GSE33382"]))
    ai, bi = am["!Sample_geo_accession"][0], bm["!Sample_geo_accession"][0]
    ta, tb = am["!Sample_title"][0], bm["!Sample_title"][0]
    assert len(ai) == 53 and len(bi) == 87 and not set(ai) & set(bi)
    assert set(am["!Sample_platform_id"][0]) == {"GPL10295"}
    assert set(bm["!Sample_platform_id"][0]) == {"GPL10295"}
    ats = [tissue_metadata(am, i) for i in range(len(ai))]
    bts = [tissue_metadata(bm, j) for j in range(len(bi))]
    biopsies = {j for j, v in enumerate(bts) if v["type"] == "biopsy"}
    assert len(biopsies) == 84
    ra, rb = chip_files(am), chip_files(bm)
    assert (len(ra), len(rb), len(set(ra) & set(rb))) == (106, 174, 106)
    matched = {}
    for k in sorted(ra):
        i, ua = ra[k]
        j, ub = rb[k]
        barcode = RAW_SUFFIX.fullmatch(k)["barcode"]
        matched.setdefault((i, j, barcode), []).append((k, ua, ub))
    assert len(matched) == len(ai) == len({m[0] for m in matched}) == len({m[1] for m in matched})
    assert all(len(vals) == 2 and m[1] in biopsies for m, vals in matched.items())
    probe_order = sorted(set(a) & set(b))
    assert len(probe_order) == len(a) == len(b) == 48701
    x = np.stack([a[k] for k in probe_order])
    y = np.stack([b[k] for k in probe_order])
    assert np.isfinite(x).all() and np.isfinite(y).all()
    corr = pearson(x, y)
    n1, n2 = corr.argmax(axis=1), corr.argmax(axis=0)
    vals = []
    seen = set()
    absent = corr.copy()
    table = []
    for (i, j, bc), files in sorted(matched.items()):
        assert n1[i] == j and n2[j] == i
        vals.append(float(corr[i, j]))
        absent[i, j] = np.nan
        seen.add(j)
        display_match = (ta[i] == tb[j].removeprefix(TISSUE_PREFIX).removesuffix("int"))
        row = {
            "gse21257_gsm": ai[i],
            "gse33382_gsm": bi[j],
            "beadchip_barcode_and_section": bc,
            "title_matches_after_normalization": "yes" if display_match else "no",
            "pearson_48701": float(corr[i, j]),
        }
        for chip, (suffix, aa, bb) in enumerate(files, start=1):
            assert RAW_SUFFIX.fullmatch(suffix)["chip"] == str(chip)
            row[f"gse21257_part{chip}_url"] = aa
            row[f"gse33382_part{chip}_url"] = bb
        table.append(row)
        assert ats[i]["age"] == bts[j]["age"]
        assert (ats[i]["group"] == "No metastases") == (bts[j]["metastasis within 5yrs"] == "no")
    assert sum(bool(t.get("metastasis within 5yrs")) for t in bts) == 53
    assert all(not bts[j].get("metastasis within 5yrs") for j in biopsies - seen)
    assert set(ra) == set(ra) & set(rb)
    assert len(table) == len(expected)
    for computed, published in zip(table, expected):
        assert computed.keys() == published.keys()
        for k in computed:
            if k == "pearson_48701":
                assert abs(computed[k] - float(published[k])) < 1e-10
            else:
                assert computed[k] == published[k], (k, computed[k], published[k])
    sex_equal = sum(ats[i].get("gender") == bts[j].get("gender") for i, j, _ in matched)
    huvos_equal = sum(ats[i].get("huvos grade") == bts[j].get("huvos grade") for i, j, _ in matched)
    return {
        "GSE21257_records": len(ai),
        "GSE33382_records": len(bi),
        "GSE33382_biopsies": len(biopsies),
        "GSE33382_osteoblasts": len(bi) - len(biopsies),
        "identical_GSMs": len(set(ai) & set(bi)),
        "overlapping_barcode_and_section": len(matched),
        "matching_raw_filenames_without_GSM_prefix": len(set(ra) & set(rb)),
        "title_matches_after_normalization": sum(z["title_matches_after_normalization"] == "yes" for z in table),
        "common_probes": len(probe_order),
        "exactly_reciprocal_nearest_neighbours": len(vals),
        "pearson_matched_range": [min(vals), max(vals)],
        "pearson_other_range": [float(np.nanmin(absent)), float(np.nanmax(absent))],
        "paired_vs_next_nearest_minimum_gap": min(corr[i, j] - np.nanmax(absent[i]) for i, j, _ in matched),
        "age_match_count": len(matched),
        "sex_match_count": sex_equal,
        "huvos_grade_match_count_across_registry_metadata": huvos_equal,
        "GSE33382_metastasis_annotation_among_matched": dict(Counter(bts[j].get("metastasis within 5yrs") for _, j, _ in matched)),
        "GSE33382_unmatched_biopsies_without_metastasis_annotation": len(biopsies - seen)
    }


def verify_paper(sources):
    verified = {}
    for name, spec in sources["publication_files"].items():
        payload = read_source(*spec)
        verified[name] = sha(payload)
        if name == "wiley_supplement":
            with zipfile.ZipFile(io.BytesIO(payload)) as z:
                img = z.read(sources["figure_derivatives"]["figure_s1_archive_member"])
            assert len(img) == sources["figure_derivatives"]["figure_s1_archive_member_size"]
            assert sha(img) == sources["figure_derivatives"]["figure_s1_archive_member_sha256"]
        if name == "wiley_pmc_versioned_xml":
            root = ET.fromstring(payload)
            f = root.find(".//fig[@id='ctm21586-fig-0001']/graphic")
            assert f.attrib["{http://www.w3.org/1999/xlink}href"] == "CTM2-14-e1586-g009.jpg"
    return verified


def raw_part_crosscheck(row):
    records = []
    for u in row["urls"]:
        b, n = download(u, prefix_bytes=N_PREFIX)
        b = zlib.decompressobj(31).decompress(b, N_PREFIX)
        assert len(b) == N_PREFIX, u
        records.append((n, sha(b)))
    assert records[0] == records[1]
    assert records[0] == (row["gzip_size_each"], row["sha256_uncompressed_first_65536"])
    return row["public_chip_barcode_and_part"]


def raw_complete_crosscheck(row):
    raw, compressed = [], []
    for u in row["urls"]:
        b, n = download(u)
        assert n == row["gzip_size_each"], u
        compressed.append(sha(b))
        raw.append(gzip.decompress(b))
    assert raw[0] == raw[1] and len(raw[0]) == row["uncompressed_length"]
    assert sha(raw[0]) == row["sha256_uncompressed_full"]
    assert compressed == row["sha256_gzip_by_url_order"]
    return row["public_chip_barcode_and_part"]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sources", type=Path, default=HERE / "sources.json")
    ap.add_argument("--crosswalk", type=Path, default=HERE / "specimen-crosswalk.csv")
    ap.add_argument("--raw-manifest", type=Path, default=HERE / "raw-checks.json")
    ap.add_argument("--raw-prefix", action="store_true")
    ap.add_argument("--raw-full", action="store_true")
    ap.add_argument("--publications", action="store_true")
    args = ap.parse_args()
    sources = json.loads(args.sources.read_text(encoding="utf-8"))
    with args.crosswalk.open(encoding="utf-8", newline="") as f:
        summary = compare_matrices(sources, list(csv.DictReader(f)))
    n_test = sources["paper"]["test_biopsies"]
    n_biopsy = summary["GSE33382_biopsies"]
    n_overlap = summary["overlapping_barcode_and_section"]
    n_min = n_overlap - (n_biopsy - n_test)
    summary["bounded_study_overlap"] = {
        "shared_count_min": n_min,
        "shared_count_max": min(n_test, n_overlap),
        "test_n": n_test,
        "shared_fraction_min": n_min / n_test,
        "different_test_biopsies_max": n_test - n_min,
        "reported_meta_rows_upper_bound_after_chip_deduplication": sources["paper"]["combined_records"] - n_min,
        "winner_cindex_matches_three_cohort_arithmetic": round(sum(sources["paper"]["winner_c_index"]) / 3, 3)
        == sources["paper"]["winner_mean_c_index"]
    }
    assert n_min == 51
    if args.publications:
        summary["publication_hashes_verified"] = verify_paper(sources)
    if args.raw_prefix or args.raw_full:
        raw = json.loads(args.raw_manifest.read_text(encoding="utf-8"))["parts"]
        if args.raw_prefix:
            with ThreadPoolExecutor(6) as e:
                summary["raw_prefix_digests_verified"] = len(list(e.map(raw_part_crosscheck, raw)))
        if args.raw_full:
            with ThreadPoolExecutor(3) as e:
                summary["complete_pairs_verified"] = len(list(e.map(raw_complete_crosscheck,
                    (z for z in raw if "sha256_uncompressed_full" in z))))
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
