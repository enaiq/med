#!/usr/bin/env python3
"""Reproduce aggregate-table checks and optionally pin publicly available originals."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from fractions import Fraction
from hashlib import sha256
import io
import json
from math import comb, hypot, isclose
from pathlib import Path
import shutil
from statistics import NormalDist
import subprocess
import unicodedata
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET


def close(observed, expected):
    if isinstance(expected, list):
        assert len(observed) == len(expected), (observed, expected)
        for a, b in zip(observed, expected):
            close(a, b)
    else:
        assert isclose(observed, expected, rel_tol=0, abs_tol=1e-9), (observed, expected)


def w(x, n):
    z = NormalDist().inv_cdf(0.975)
    p = x / n
    d = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    radius = z * ((p * (1 - p) / n + z * z / (4 * n * n)) ** .5) / d
    return max(0., centre - radius), min(1., centre + radius)


def newcombe(x, n, y, m):
    p, q = x / n, y / m
    a, b = w(x, n)
    c, d = w(y, m)
    return p - q, p - q - hypot(p - a, d - q), p - q + hypot(b - p, q - c)


def fisher(x, n, y, m):
    successes = x + y
    def probability(k):
        return Fraction(comb(successes, k) * comb(n + m - successes, n - k),
                        comb(n + m, n))
    p0 = probability(x)
    return sum(probability(k) for k in range(max(0, successes - m), min(n, successes) + 1)
               if probability(k) <= p0)


def numerical(data):
    s = data["sources"]
    p, k, reg = s["prostate"], s["renal"], s["registry"]
    fin, c = data["sponsor"], data["calculations"]
    threshold = k["margin_pp"] / 100
    assert p["registry"] == k["registry"] == "ChiCTR2100045537"
    assert [x + y for x, y in zip(p["n_randomized"], k["n_randomized"])] == \
        reg["n_randomized_target"] == fin["n_FAS"] == fin["n_PPS"]
    assert [x - y for x, y in zip(k["n_randomized"], k["preoperative_change_to_radical_nephrectomy"])] == k["n_analyzed"]
    assert [x + y for x, y in zip(p["margins_positive"], k["margins_positive"])] == fin["positive_circumferential_margin"]
    p_w = [w(x, n) for x, n in zip(p["success"], p["n_analyzed"])]
    k_w = [w(x, n) for x, n in zip(k["success"], k["n_analyzed"])]
    p_ci = newcombe(p["success"][0], p["n_analyzed"][0], p["success"][1], p["n_analyzed"][1])
    k_ci = newcombe(k["success"][0], k["n_analyzed"][0], k["success"][1], k["n_analyzed"][1])
    assert p["wilson_percent_print"] == k["wilson_percent_print"]
    assert p["difference_pp_print"] == k["difference_pp_print"]
    assert [[round(v * 100, 2) for v in a] for a in p_w] == p["wilson_percent_print"]
    assert [round(v * 100, 2) for v in p_ci] == p["difference_pp_print"]
    assert [[round(v * 100, 2) for v in a] for a in k_w] != k["wilson_percent_print"]
    close(k_w, c["renal_wilson"])
    close(k_ci, c["renal_complete_case_difference"])
    assert k["abstract_achieved_noninferiority"] and k_ci[1] < threshold and k["difference_pp_print"][1] < k["margin_pp"]
    n, m = k["n_randomized"]
    x, y = k["success"]
    close(newcombe(x, n, y, m), c["renal_classify_switchers_as_not_completing_assigned_RAPN"])
    close(newcombe(n, n, m, m), c["renal_all_31_success_difference"])
    lower = [
        newcombe(x + a, n, y + b, m)[1]
        for a in range(k["preoperative_change_to_radical_nephrectomy"][0] + 1)
        for b in range(k["preoperative_change_to_radical_nephrectomy"][1] + 1)
    ]
    sc = c["renal_switcher_binary_completion_sensitivity"]
    assert (len(lower), sum(l > threshold for l in lower)) == (sc["assumptions_count"], sc["scenarios_passing_margin"])
    close([min(lower), max(lower)], [sc["lower_ci_endpoint_min"], sc["lower_ci_endpoint_max"]])
    null_mass = (1 + threshold) ** k["n_analyzed"][0]
    close(null_mass, c["renal_independent_binomial_null_boundary_all_success_probability"])
    assert null_mass > k["alpha_one_tail_equivalent"]
    a, b = fin["overall_operative_success"]
    n, m = fin["n_FAS"]
    pooled_ci = newcombe(a, n, b, m)
    close(pooled_ci, c["sponsor_aggregate_newcombe"])
    assert [round(100 * x / n, 2) for x, n in zip(fin["nonrecurrence_3mo_count"], fin["nonrecurrence_3mo_inferred_denominator"])] == fin["nonrecurrence_3mo_proportion_print"]
    tab, prose = p["psa_table"], p["psa_text"]
    assert tab["month1_low"] == [12, 12] and prose["month1_low"] == [12, 17]
    assert tab["month3_low"] == [17, 19] and prose["month3_low"] == [12, 19]
    assert tab["month1_high"] == [2, 3] and prose["month1_high"] == [2, 2]
    assert tab["month3_high"] == [2, 2] and prose["month3_high"] == [3, 2]
    close(float(fisher(*[tab["month1_low"][0], 21, tab["month1_low"][1], 21])),
          c["prostate_month1_low_psa_Fisher_from_printed_table"])
    print("Prostate Wilson", p_w, "difference", p_ci)
    print("Renal Wilson", k_w, "difference", k_ci, "exact-null mass", null_mass)
    print("Renal binary sensitivity:", len(lower), "scenarios;", sum(l > threshold for l in lower), "above threshold")
    print("Sponsor aggregate comparison only:", pooled_ci)


def download(url):
    request = Request(url, headers={"User-Agent": "Mozilla/5.0 (academic-source-verification)"})
    with urlopen(request, timeout=30) as fp:
        return fp.read()


def check_hash(blob, expected, label):
    got = sha256(blob).hexdigest()
    assert got == expected, (label, expected, got)
    print("Pinned:", label, got)


def comp(s):
    return "".join(unicodedata.normalize("NFKC", s).split())


def flattened(node):
    return " ".join("".join(node.itertext()).split())


def rows_by_table(root, table_id):
    table = root.find(f".//table-wrap[@id='{table_id}']")
    assert table is not None, table_id
    return [[flattened(cell) for cell in list(row)] for row in table.findall(".//tr")]


def check_xml(label, raw, expected):
    root = ET.fromstring(raw)
    article_text = flattened(root)
    assert expected["doi"].lower() in article_text.lower()
    if label == "prostate":
        a = rows_by_table(root, "t0015")
        assert any(row[1:3] == ["100 (84.54-100)", "100 (84.54-100)"] for row in a)
        assert any("−15.46 to 15.46" in row[1] for row in a if len(row) > 1)
        a = rows_by_table(root, "t0020")
        assert [(r[1], r[2]) for r in a if r[0] == "≤0.02 ng/ml"] == [
            ("12 (57.14)", "12 (57.14)"), ("17 (80.96)", "19 (90.48)")
        ]
        for mark in ["17 (80.95%)", "control group missed serum PSA measurement at 1 mo",
                     "12 patients (60%)", "five patients (23.81%)", "four (19.05%)", "ChiCTR2100045537"]:
            assert mark.lower() in article_text.lower(), mark
    elif label == "renal":
        a = rows_by_table(root, "T2")
        assert any(row[1:3] == ["26 (100, 84.54–100)", "28 (100, 84.54–100)"] for row in a)
        assert any("−15.46–15.46" in row[1] for row in a if len(row) > 1)
        for mark in ["The test of noninferiority was achieved.", "WIT was <30 min",
                     "All eight patients had clinical stages of T1b", "0.025 on each side", "ChiCTR2100045537"]:
            assert mark in article_text, mark
    elif label == "aju":
        for mark in ["none of the patients reported incontinence during the 3-month follow-up period",
                     "A total of 62 patients scheduled for RAPN were randomly allocated",
                     "10.1016/j.euros.2024.02.017", "10.1097/JS9.0000000000001166"]:
            assert mark in article_text, mark


def check_pdf_markers(label, blob, expected):
    if "pdf_markers" not in expected or shutil.which("pdftotext") is None:
        return
    for p, markers in expected["pdf_markers"].items():
        a = subprocess.run(["pdftotext", "-layout", "-f", p, "-l", p, "-", "-"],
                           input=blob, stdout=subprocess.PIPE, check=True).stdout.decode("utf-8")
        for m in markers:
            assert comp(m) in comp(a), (label, p, m)


def check_source(item):
    label, expected = item
    for kind in ("xml", "pdf", "supplement"):
        if kind not in expected:
            continue
        payload = download(expected[kind])
        check_hash(payload, expected[kind + "_sha256"], label + "." + kind)
        if kind == "xml":
            check_xml(label, payload, expected)
        elif kind == "pdf":
            assert payload.startswith(b"%PDF")
            check_pdf_markers(label, payload, expected)


def doi(v):
    a = v.strip().lower()
    for prefix in ("https://doi.org/", "http://doi.org/", "http://dx.doi.org/", "https://dx.doi.org/"):
        if a.startswith(prefix):
            return a[len(prefix):].strip()
    return a


def check_catalog(src, targets):
    b = download(src["url"])
    rows = list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
    d = [doi(x.get(src["field"]) or "") for x in rows]
    print(src["name"], "current rows", len(d), "digest", sha256(b).hexdigest(),
          "DOI matches", dict(zip(targets, [d.count(x) for x in targets])))
    if sha256(b).hexdigest() == src["sha256"]:
        assert len(d) == src["rows"] and d[0] == src["positive_control_first"]
        assert [d.count(x) for x in targets] == src["primary_doi_hits"]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sources", action="store_true", help="Fetch PDF/XML/annex originals, verify hashes and anchors")
    parser.add_argument("--catalogs", action="store_true", help="Fetch the three live public alert catalogs")
    args = parser.parse_args()
    data = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    numerical(data)
    with ThreadPoolExecutor(max_workers=8) as pool:
        if args.sources:
            list(pool.map(check_source, data["sources"].items()))
        if args.catalogs:
            s = data["novelty_screen"]
            list(pool.map(lambda x: check_catalog(x, s["primary_lookup_DOIs"]), s["catalogs"]))
    print("Checks complete.")


if __name__ == "__main__":
    main()
