#!/usr/bin/env python3
"""Check publicly reported aggregates, and optionally verify/digitize the published figures."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from fractions import Fraction
from hashlib import sha256
import io
import json
from math import comb, erfc, exp, hypot, log, sqrt
from pathlib import Path
import shutil
import subprocess
import unicodedata
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET


def compute_exact(table):
    cols = [a + b for a, b in zip(*table)]
    n = sum(table[0])
    total = sum(cols)
    e = [[r * c / total for c in cols] for r in (n, total - n)]
    stat = sum((x - q) ** 2 / q for row, erow in zip(table, e) for x, q in zip(row, erow))
    def prob(rs):
        a, b, c = rs
        return Fraction(comb(cols[0], a) * comb(cols[1], b) * comb(cols[2], c), comb(total, n))
    obs = prob(table[0])
    exact = sum((p for a in range(cols[0] + 1) for b in range(cols[1] + 1)
                 if 0 <= n - a - b <= cols[2] and (p := prob((a, b, n - a - b))) <= obs), Fraction(0))
    return stat, exp(-stat / 2), float(exact)


def interaction(t):
    a, b = t
    estimate = log(a[0] / b[0])
    se = hypot(log(a[2] / a[1]) / 3.92, log(b[2] / b[1]) / 3.92)
    return exp(estimate), exp(estimate - 1.96 * se), exp(estimate + 1.96 * se), erfc(abs(estimate) / (sqrt(2) * se))


def numerical(d):
    R = d["table_fig2"]["rows"]
    for parent, left, right in [('A', 'C', 'E'), ('B', 'D', 'F')]:
        for arm in d["arms"]:
            assert len(R[parent][arm]) == 9
            assert R[parent][arm] == [a + b for a, b in zip(R[left][arm], R[right][arm])]
    for m in ("A", "B"):
        assert [R[m][a][0] for a in d["arms"]] == d["reported"]["article"]["n"]
    assert R["E"]["control"][6:] == d["table_fig2"]["late_E_control"]["at_risk_72_84_96"] == [0, 0, 0]
    assert all(abs(a - b) < 1 for m in ("A", "B") for a, b in zip(R[m]["read"], R[m]["text"]))
    for m in ("E", "F"):
        assert all(a - b > 7 for a, b in zip(R[m]["read"], R[m]["text"]))
    print("Risk tables: all 36 pairwise additions verified over 9 timepoints and 2 arms.")
    print("First crossing read minus prose in months:",
          {k: [round(a - b, 3) for a, b in zip(v["read"], v["text"])] for k, v in R.items()})
    for k, v in d["reported"]["interaction"].items():
        print("Rounded-CI interaction", k, tuple(round(x, 5) for x in interaction(v)))
    early = d["reported"]["early"]
    stupp = d["reported"]["stupp"]
    stat, p, pe = compute_exact(early["ecog"])
    assert abs(p - .08484540) < 1e-7 and abs(pe - .09679382) < 1e-7
    assert early["AE1_pct_prose_out_of_order"] == [round(100 / i, 1) for i in early["n_safety"][::-1]]
    assert early["comparison_CTRL_OS_2y_claim"] == stupp["control_3y"] == 4.4
    assert stupp["control_2y"] == 10.9
    print("ECOG chi2, Pearson p, Fisher–Freeman–Halton p:", stat, p, pe)
    print("Same-time and crossed-time contrasts:",
          stupp["experiment_2y"] - stupp["control_2y"], stupp["experiment_2y"] - stupp["control_3y"])


def get(url):
    req = Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urlopen(req, timeout=30) as r:
        return r.read()


def pin(url, expected):
    payload = get(url)
    observed = sha256(payload).hexdigest()
    assert observed == expected, (url, observed, expected)
    print("Pin", observed, url)
    return payload


def norm(s):
    return "".join(unicodedata.normalize("NFKC", s).split())


def check_xml(key, payload):
    root = ET.fromstring(payload)
    body = norm(" ".join("".join(root.itertext()).split()))
    tag = "{http://www.w3.org/1999/xlink}href"
    if key == "ifn":
        assert root.find(".//fig[@id='zoi221505f2']/graphic").attrib[tag] == "jamanetwopen-e2253285-g002.jpg"
        marks = ["within 6 weeks after surgery", "from the date of surgery until the time of death",
                 "from the date of diagnosis to the date of death", "76.4 (76.5-85.4)",
                 "12.8 (12.2-13.4)", "14.1 (9.8-18.5)", "10.1-18.2"]
    else:
        marks = ["4.4% at 2 years", "0.800", "One patient (1.9%) in the control group"]
    for m in marks:
        assert norm(m.lower()) in body.lower(), (key, m)


def verify_source(pair):
    k, s = pair
    for t in ("pdf", "xml", "jpg"):
        if t not in s:
            continue
        p = pin(s[t], s[t + "_sha256"])
        if t == "xml":
            check_xml(k, p)
        if t == "pdf" and "markers" in s and shutil.which("pdftotext"):
            for n, vals in s["markers"].items():
                x = subprocess.run(["pdftotext", "-layout", "-f", n, "-l", n, "-", "-"],
                                   input=p, check=True, stdout=subprocess.PIPE).stdout.decode()
                for v in vals:
                    assert norm(v).lower() in norm(x).lower(), (k, n, v)
    if k == "registry":
        j = json.loads(get(s["api"]))["protocolSection"]
        assert j["identificationModule"]["nctId"] == "NCT01765088"
        assert j["designModule"]["enrollmentInfo"]["count"] == 300
        assert j["outcomesModule"]["primaryOutcomes"] == [{"measure": "Over-all survival", "timeFrame": "5-year"}]
        assert j["outcomesModule"]["secondaryOutcomes"] == [{"measure": "Quality of life", "timeFrame": "5-year"}]
        assert "Four weeks after radiotherapy" in j["descriptionModule"]["detailedDescription"]
        assert all("6 cycle" in r["description"] for r in j["armsInterventionsModule"]["armGroups"])


def clusters(vals):
    out = []
    for q in vals:
        if out and q - out[-1][-1] <= 2:
            out[-1].append(q)
        else:
            out.append([q])
    return out


def plot_check(d):
    import numpy as np
    from PIL import Image
    f = d["sources"]["ifn_fig2"]
    p = np.asarray(Image.open(io.BytesIO(pin(f["jpg"], f["jpg_sha256"]))).convert("RGB")).astype(np.int16)
    r, g, b = np.moveaxis(p, 2, 0)
    dark = (r < 60) & (g < 68) & (b < 70)
    red = (r > 170) & (r > g + 70) & (r > b + 70) & (g < 120)
    gray = (np.abs(r - g) < 13) & (np.abs(r - b) < 13) & (r < 220)
    M = d["table_fig2"]
    for name, v in M["rows"].items():
        x0, x1, y0, y1 = v["roi"]
        ticks_y = clusters(np.flatnonzero(gray[y0:y1, x0 + 10:x1 - 12].sum(axis=1) > 1000) + y0)
        ys = [np.mean(a) for a in ticks_y]
        # The paper's visually printed 60 and 40 labels are the third and fourth
        # horizontal grid lines, independently of the lowest tick labeling.
        midpoint = (ys[2] + ys[3]) / 2
        y = int(midpoint)
        y_axis = dark[y0:y1, x0 + 18:x1 - 15].sum(axis=1).argmax() + y0
        scores = dark[y_axis + 3:y_axis + 24, x0 - 26:x1 + 25].sum(axis=0)
        ticks_x = [np.mean(a) for a in clusters(np.flatnonzero(scores >= 13) + x0 - 26) if len(a) >= 2]
        assert len(ys) == 7 and len(ticks_x) == 9
        # Fit all visible tick anchors. Maximum deviation at 0 is about 0.59 months.
        slope, intercept = np.polyfit(ticks_x, M["months"], 1)
        assert max(abs(slope * np.asarray(ticks_x) + intercept - M["months"])) < .65
        medians = []
        for mask in (red, dark):
            start, stop = int(ticks_x[0]) + 10, int(ticks_x[-1]) - 20
            hits = np.flatnonzero(mask[y - 4:y + 5, start:stop].sum(axis=0) >= 4) + start
            first = next(a for a in clusters(hits) if len(a) >= 3)
            medians.append(slope * np.mean(first) + intercept)
        assert all(abs(a - b) < .05 for a, b in zip(medians, v["read"])), (name, medians)
        print(name, "median graphic positions", [round(x, 2) for x in medians])
        if name in ("A", "B"):
            x24 = round((24 - intercept) / slope)
            scale = (ys[3] - ys[2]) / 20
            points_24 = []
            for mask in (red, dark):
                start, stop = y0 + 30, int(ys[5]) - 45
                hits = np.flatnonzero(mask[start:stop, x24 - 3:x24 + 4].sum(axis=1) >= 3) + start
                p = next(a for a in clusters(hits) if len(a) >= 2)
                points_24.append(50 + (midpoint - np.mean(p)) / scale)
            assert all(abs(a - b) < .1 for a, b in zip(points_24, M["fig2_month24_screen"][name]))
            print(name, "24-month graphic cumulative events", [round(x, 2) for x in points_24])
        if name == "E":
            x, z = M["late_E_control"]["found_x_band"]
            a, b = M["late_E_control"]["row_band"]
            h = dark[a:b, x:z + 1].sum(axis=0)
            assert len(h) == 7 and h.max() >= 35
            dates = [slope * x + intercept, slope * z + intercept]
            assert 89 < min(dates) < max(dates) < 92
            print("E late control graphic step span", [round(x, 2) for x in dates])


def doi(v):
    b = v.strip().lower()
    for p in ("https://doi.org/", "http://doi.org/", "https://dx.doi.org/", "http://dx.doi.org/"):
        if b.startswith(p):
            return b[len(p):]
    return b


def check_catalog(x, ids):
    b = get(x["url"])
    rs = [doi(y.get(x["field"]) or "") for y in csv.DictReader(io.StringIO(b.decode("utf-8-sig")))]
    hashes, hits = sha256(b).hexdigest(), [rs.count(k) for k in ids]
    if hashes == x["sha256"]:
        assert rs[0] == x["first"] and len(rs) == x["n"] and hits == [0, 0]
    print(x["name"], len(rs), hashes, dict(zip(ids, hits)))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--sources", action="store_true")
    p.add_argument("--figure", action="store_true")
    p.add_argument("--catalogs", action="store_true")
    k = p.parse_args()
    d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    numerical(d)
    if k.figure:
        plot_check(d)
    with ThreadPoolExecutor(max_workers=5) as pool:
        if k.sources:
            list(pool.map(verify_source, d["sources"].items()))
        if k.catalogs:
            list(pool.map(lambda x: check_catalog(x, d["novelty"]["ids"]), d["novelty"]["catalogs"]))
    print("Checks complete.")


if __name__ == "__main__":
    main()
