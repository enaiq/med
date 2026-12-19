#!/usr/bin/env python3
"""Public-source checks for TJDBPS01's trial flow, RMST and visible table denominators."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
import io
import json
from math import comb, erfc, isclose, sqrt
from pathlib import Path
import shutil
import subprocess
import unicodedata
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET


def ww(n, bound, displayed):
    wanted = Decimal(str(displayed))
    return [d for d in range(n, bound + 1)
            if (Decimal(100) * n / d).quantize(Decimal(".1")) == wanted]


def pearson(x, n, y, m):
    stat = (n + m) * (x * m - y * n) ** 2 / (n * m * (x + y) * (n + m - x - y))
    return erfc(sqrt(stat / 2))


def exact(x, n, y, m):
    def prob(i):
        return Fraction(comb(x + y, i) * comb(n + m - x - y, n - i), comb(n + m, n))
    mass = prob(x)
    return float(sum(prob(j) for j in range(max(0, x + y - m), min(n, x + y) + 1) if prob(j) <= mass))


def numerical(d):
    x, c = d["extracted"], d["calculations"]
    main, prose, fig, a = x["main"], x["followup_text"], x["fig1"], x["abstract"]
    assert [n - m for n, m in zip(main["n_randomized"], main["excluded_before_PD"])] == main["n_mitt"] == fig["n_pd_mitt"]
    assert [n - m for n, m in zip(fig["n_pd_mitt"], fig["lost_followup"])] == fig["n_analyzed"] == x["table1"]["n"]
    assert sum(fig["n_analyzed"]) == prose["n_final"] == 529
    e, f = sum(fig["lost_followup"]), prose["n_lost_followup"]
    assert e == 65 and round(e / prose["n_primary_analysis"] * 100, 1) == prose["lost_pct"]
    assert f == 67 and prose["n_primary_analysis"] - f == 527
    assert fig["labels_as_printed_for_random_arms"] == ["LPD", "LPD"]
    assert a["male_n"] / a["n_claimed_operated_and_analyzed"] == 0.5
    assert ww(a["male_n"], a["n_claimed_operated_and_analyzed"], a["male_pct"]) == [469]
    male = sum(x["table1"]["male"])
    weighted_age = sum(i * j for i, j in zip(x["table1"]["mean_age"], x["table1"]["n"])) / prose["n_final"]
    assert male == c["total_male_fig"] == 322 and isclose(weighted_age, c["table1_weighted_mean_age_approx"])
    risk0 = x["fig2_n_at_risk_month0"]
    assert sum(risk0["malignant"]) == 381 and sum(risk0["other"]) == 129
    graph = [l + r for l, r in zip(risk0["malignant"], risk0["other"])]
    assert graph == c["malignant_and_other_figure_month_zero_totals"] == [258, 252]
    assert [n - m for n, m in zip(fig["n_analyzed"], graph)] == c["risk_set_diff"]
    assert x["table1"]["malignant"] == fig["n_malignant"] == x["fig3_figure_first_row"]["malignant"]
    assert [sum(a) for a in zip(*x["table3"]["death_causes"].values())] == prose["n_deaths"]
    nums = {}
    for item in ("relapse", "adjuvant_chemo"):
        a = x["table3"][item]
        sols = [ww(k, n, rate) for k, n, rate in zip(a["n"], x["table3"]["malignant"], a["pct"])]
        assert sols == [[n] for n in c[item + "_inferred_n"]]
        p = pearson(a["n"][0], sols[0][0], a["n"][1], sols[1][0])
        assert isclose(p, c[item + "_pearson"]) and round(p, 2) == a["p"]
        nums[item] = [a["n"], sols, p]
    x1, y1 = x["table2"]["popf_grade_B_C"]
    x2, y2 = x["table2"]["clavien_ge3"]
    n, m = fig["n_analyzed"]
    assert isclose(pearson(x1, n, y1, m), c["popf_pearson"])
    assert isclose(exact(x1, n, y1, m), c["popf_fisher"])
    assert isclose(exact(x2, n, y2, m), c["clavien_fisher"])
    assert round(exact(x2, n, y2, m), 2) == x["table2"]["clavien_ge3_p_print"]
    r = x["rmst"]
    a, b = r["months"]
    assert a > b
    assert round(b / a, 3) == r["reported_ratio_open_over_laparoscopic"]
    assert [round(r["limit_months"] - m, 1) for m in r["months"]] == r["restricted_mean_time_lost_months"]
    print("Flow: randomized", fig["n_randomized"], "mITT", fig["n_pd_mitt"],
          "lost", fig["lost_followup"], "final", fig["n_analyzed"], "figure month-zero", graph)
    print("Discrepant abstract sex fraction:", 0.5, "final table male:", male / prose["n_final"])
    print("RMST open/LPD:", b / a, "open minus LPD percent:", 100 * (b / a - 1),
          "LPD minus open percent:", 100 * (a / b - 1))
    print("Endpoint denominators and Pearson:", nums)
    print("POPF Pearson and Fisher:", c["popf_pearson"], c["popf_fisher"])


def norm(s):
    return "".join(unicodedata.normalize("NFKC", s).split())


def text(n):
    return " ".join("".join(n.itertext()).split())


def get(url):
    req = Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urlopen(req, timeout=30) as r:
        return r.read()


def pin(url, checksum):
    b = get(url)
    observed = sha256(b).hexdigest()
    assert observed == checksum, (url, observed, checksum)
    print("Pinned", url, checksum)
    return b


def check_table(tree, tid, needles):
    tab = tree.find(f".//table-wrap[@id='{tid}']")
    assert tab is not None, tid
    rows = [[text(c) for c in r] for r in tab.findall(".//tr")]
    for needle in needles:
        assert any(all(norm(t) in norm(cell) for t, cell in zip(needle, r)) and len(r) >= len(needle)
                   for r in rows), (tid, needle)


def check_xml(label, data, blob):
    root = ET.fromstring(blob)
    t = text(root)
    if label == "followup":
        for f in data["figures"]:
            tag = root.find(f".//fig[@id='F{f['label']}']/graphic")
            assert tag is not None and tag.attrib["{http://www.w3.org/1999/xlink}href"] == f["url"].split("/")[-1]
        check_table(root, "T1", [["Male", "155 (57.8)", "167 (64.0)"],
                                ["Malignant", "201 (75.0)", "197 (75.5)"]])
        check_table(root, "T2", [["Grade B or C of POPF", "26 (9.7)", "29 (11.1)", "0.11"],
                                ["Clavien-Dindo classification", "76 (28.4)", "58 (22.2)", "0.11"]])
        check_table(root, "T3", [["Relapse", "36 (35.6)", "38 (40.4)", "0.49"],
                                ["Adjuvant chemotherapy", "59 (48.8)", "72 (58.1)", "0.14"]])
        markers = ("Data from 656 patients [328 men (69.9%)", "67 patients (10.9%) lost to follow-up",
                   "The RMST ratio for OPD to LPD was 0.974", "median survival time that was 2.6% less",
                   "mean survival time was only 0.3% lower", "All analyses were performed on an intention-to-treat basis")
    elif label == "protocol_paper":
        markers = ("superiority trial in 14 centres", "The primary outcome is the postoperative length of stay",
                   "Based on a MD of 2.95 days", "CCI) and overall survival")
    else:
        markers = ()
    for m in markers:
        assert norm(m) in norm(t), (label, m)


def check_source(kv):
    k, s = kv
    for kind in ("xml", "pdf", "supplement"):
        if kind not in s:
            continue
        b = pin(s[kind], s[kind + "_sha256"])
        if kind == "xml":
            check_xml(k, s, b)
        elif kind == "pdf" and s.get("pdf_markers") and shutil.which("pdftotext"):
            for page, marks in s["pdf_markers"].items():
                a = subprocess.run(["pdftotext", "-layout", "-f", page, "-l", page, "-", "-"],
                                   input=b, stdout=subprocess.PIPE, check=True).stdout.decode()
                for v in marks:
                    assert norm(v) in norm(a), (k, page, v)
    for f in s.get("figures", []):
        assert pin(f["url"], f["sha256"]).startswith(b"\xff\xd8")
    if "current_json" in s:
        api = json.loads(get(s["current_json"]))["protocolSection"]
        assert api["identificationModule"]["nctId"] == "NCT03138213"
        out = api["outcomesModule"]
        assert [r["measure"] for r in out["primaryOutcomes"]] == s["versions"][2]["primary"]
        assert [r["measure"] for r in out["secondaryOutcomes"]] == s["versions"][2]["secondary"]
        print("Registry current fields agree with version 3 outcome headings.")


def doi(t):
    t = t.strip().lower()
    for pref in ("https://doi.org/", "http://doi.org/", "https://dx.doi.org/", "http://dx.doi.org/"):
        if t.startswith(pref):
            return t[len(pref):]
    return t


def check_catalog(spec, targets):
    b = get(spec["url"])
    sha = sha256(b).hexdigest()
    rows = [doi(i.get(spec["field"]) or "") for i in csv.DictReader(io.StringIO(b.decode("utf-8-sig")))]
    hits = [rows.count(z) for z in targets]
    if sha == spec["sha256"]:
        assert spec["hits"] == hits and spec["first"] == rows[0] and spec["rows"] == len(rows)
    print(spec["name"], len(rows), dict(zip(targets, hits)), "sha256:", sha)


def main():
    a = argparse.ArgumentParser()
    a.add_argument("--sources", action="store_true")
    a.add_argument("--catalogs", action="store_true")
    opt = a.parse_args()
    d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    numerical(d)
    if opt.sources:
        with ThreadPoolExecutor(max_workers=5) as pool:
            list(pool.map(check_source, d["sources"].items()))
    if opt.catalogs:
        with ThreadPoolExecutor(max_workers=3) as pool:
            list(pool.map(lambda a: check_catalog(a, d["novelty"]["ids"]), d["novelty"]["catalogs"]))
    print("Checks complete.")


if __name__ == "__main__":
    main()
