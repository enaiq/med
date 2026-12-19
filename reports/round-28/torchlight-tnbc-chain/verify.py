#!/usr/bin/env python3
"""Reproduce TORCHLIGHT public-aggregate checks; never print patient identifiers."""
import argparse
import concurrent.futures
import csv
from collections import defaultdict
from decimal import Decimal as D
import hashlib
import html
import io
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from urllib.parse import unquote
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET
from zipfile import ZipFile


def check(ok, label):
    if not ok:
        raise ValueError(label)


def get(url):
    request = Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urlopen(request, timeout=18) as response:
        return response.read()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def page(data, p):
    return subprocess.run(
        ["pdftotext", "-layout", "-f", str(p), "-l", str(p), "-", "-"],
        input=data, capture_output=True, check=True,
    ).stdout.decode("utf-8")


def no_spaces(text):
    return re.sub(r"\s+", "", text)


def html_text(data):
    src = data.decode("utf-8", errors="replace")
    src = re.sub(r"<script[^>]*>.*?</script>", " ", src, flags=re.S | re.I)
    raw = re.sub(r"<[^>]+>", " ", src)
    return " ".join(html.unescape(raw).split()).lower()


def economy(d):
    e = d["economy"]
    t = d["trial"]
    for key, row in e["fits"].items():
        arm = int(key.endswith("_c"))
        intervals = []
        for ai, bi, k in zip(row["a"], row["b"], e["k"]):
            delta = D(str(bi)) - D(str(ai))
            lo = math.exp(2 + float((delta - D("0.001")) / k))
            hi = math.exp(2 + float((delta + D("0.001")) / k))
            candidates = list(range(math.ceil(lo), math.floor(hi) + 1))
            check(candidates == [t["itt_n"][arm]], (key, k, ai, bi, candidates))
            check(not (lo <= t["positive_n"][arm] <= hi), (key, k, "PD-L1"))
            intervals.append((round(lo, 6), round(hi, 6)))
        check(len(intervals) == 6, key)
        print("BIC", key, t["itt_n"][arm], "each of", len(intervals),
              "AIC/BIC pairs; Log-normal interval", intervals[-1])
    q1, q0 = map(D, e["printed"]["qaly"])
    c1, c0 = map(D, e["printed"]["cost"])
    inc = D(e["printed"]["delta_qaly"])
    cost = D(e["printed"]["delta_cost"])
    icer = D(e["printed"]["icer"])
    wtp = D(e["printed"]["wtp"])
    r_q = D("0.0005")
    r_c = D("0.005")
    arm_interval = (q1-q0-2*r_q, q1-q0+2*r_q)
    inc_interval = (inc-r_q, inc+r_q)
    check(inc_interval[1] < arm_interval[0], "QALY intervals")
    cost_arm = (c1-c0-2*r_c, c1-c0+2*r_c)
    check(max(cost_arm[0], cost-r_c) < min(cost_arm[1], cost+r_c),
          "cost difference can arise from rounding")
    implied_qaly = cost/icer
    check(inc_interval[0] < implied_qaly < inc_interval[1], "ICER-implied QALYs")
    check(icer < wtp and cost/(q1-q0) < wtp, "displayed arithmetic only")
    check(sum(t["first_second_n"]) == sum(t["itt_n"]), "line of therapy counts")
    check(t["pos_bicr_pfs"]["p"] < t["pos_bicr_pfs"]["bound_pos"], "positive PFS boundary")
    assert t["itt_bicr_pfs"]["median"] != t["itt_one_line_pfs"]["median"]
    print("QALY", *(str(x) for x in arm_interval), "vs", *(str(x) for x in inc_interval),
          "implied", str(implied_qaly.quantize(D("0.00000001"))),
          "ICER using displayed arm delta", str((cost/(q1-q0)).quantize(D("0.01"))))


def xlsx(data, endpoint):
    ns = {"x": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    def texts(elem):
        return "".join(x.text or "" for x in elem.findall(".//x:t", ns))
    with ZipFile(io.BytesIO(data)) as z:
        shared = []
        if "xl/sharedStrings.xml" in z.namelist():
            strings = ET.fromstring(z.read("xl/sharedStrings.xml"))
            shared = [texts(si) for si in strings.findall("x:si", ns)]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    rows = []
    for row in sheet.findall(".//x:sheetData/x:row", ns):
        cols = {}
        for cell in row.findall("x:c", ns):
            col = re.match(r"^[A-Z]+", cell.attrib["r"]).group()
            value = cell.findtext("x:v", namespaces=ns)
            if cell.get("t") == "s" and value is not None:
                value = shared[int(value)]
            if cell.get("t") == "inlineStr":
                value = texts(cell)
            cols[col] = value
        if any(v is not None for v in cols.values()):
            rows.append([cols.get(key) for key in "ABCD"])
    check(rows[0] == ["Patient ID", f"{endpoint} (months)", f"toripalimab arm {endpoint} status",
                      f"placebo arm {endpoint} status"], "xlsx header " + endpoint)
    result = {}
    for ident, tm, tr, ct in rows[1:]:
        check((tr is None) != (ct is None) and ident not in result and ident is not None,
              endpoint + " row uniqueness and arm")
        arm = int(tr is None)
        raw = D(tr if ct is None else ct)
        check(raw in (0, 1) and D(tm) >= 0, "binary status and nonnegative time")
        result[ident] = (D(tm), arm, int(raw == 0))
    return result


def km(rows, horizons=(12, 24)):
    times = defaultdict(list)
    for t, event in rows:
        times[t].append(event)
    s = 1.
    at = len(rows)
    step = []
    for t, flags in sorted(times.items()):
        s *= 1 - sum(flags) / at
        at -= len(flags)
        step.append((t, s))
    median = next((t for t, p in step if p <= .5), None)
    rates = [next((p for t, p in reversed(step) if t <= h), 1.) for h in horizons]
    return float(median), rates


def check_xlsx(dat, pfs_bytes, os_bytes):
    dd = {"pfs": xlsx(pfs_bytes, "PFS"), "os": xlsx(os_bytes, "OS")}
    want = dat["trial"]["km_source_expected"]
    for k, rows in dd.items():
        for g in range(2):
            a = [(t, event) for t, arm, event in rows.values() if arm == g]
            median, rates = km(a)
            n, ev = len(a), sum(ev for _, ev in a)
            check((n, ev, median) == (want[k]["n"][g], want[k]["events"][g], want[k]["median"][g]),
                  (k, g, "N/events/median"))
            for h, rate in zip(("m12", "m24"), rates):
                check(abs(rate - want[k][h][g]) < 1e-12, (k, g, h))
            print("KM", k, g, "n", n, "event", ev, "median", median,
                  "12mo/24mo", *(round(p, 7) for p in rates))
    pfs, os = dd.values()
    check(set(pfs) == set(os), "identical pseudonym set")
    same_arm = sum(pfs[k][1] == os[k][1] for k in pfs)
    swapped_time = sum(pfs[k][0] > os[k][0] for k in pfs)
    check(same_arm == want["matched_same_arm"] and swapped_time == want["pfs_longer_than_os"],
          "same-arm and cross-endpoint time")
    print("JOIN same arm and IDs:", same_arm, "; PFS > OS:", swapped_time)


def verify_registries(a, b):
    ps = [json.loads(z)["protocolSection"] for z in (a, b)]
    s1, s2 = (p["statusModule"] for p in ps)
    check(s1["studyFirstPostDateStruct"]["date"] == "2018-12-17", "old registration first-post")
    check(s2["studyFirstPostDateStruct"]["date"] == "2019-09-11", "new registration first-post")
    check(all(s["startDateStruct"]["date"] == "2018-12-21" for s in (s1, s2)),
          "shared start")
    check("handovered" in s1["whyStopped"].lower() and s1["overallStatus"] == "SUSPENDED",
          "handover field")
    check(ps[1]["designModule"]["enrollmentInfo"] == {"count": 531, "type": "ACTUAL"},
          "registered enrollment")
    o1, o2 = (p["outcomesModule"]["primaryOutcomes"] for p in ps)
    check("independent review committee" in o1[0]["measure"].lower()
          and "determined by the investigator" in o1[0]["description"].lower(),
          "old register IRC / investigator")
    it = next(x for x in o2 if "intend to treat" in x["measure"].lower())
    pos = next(x for x in o2 if "pd-l1 positive" in x["measure"].lower())
    check("blinded independent central review" in it["measure"].lower()
          and "determined by the birc" in it["description"].lower(), "new ITT BICR")
    check("bicr" in pos["measure"].lower() and "determined by the investigator" in pos["description"].lower(),
          "new positive BICR / investigator")
    sec = ps[1]["outcomesModule"]["secondaryOutcomes"]
    check(any("pfs) assessed by investigator" in x["measure"].lower() for x in sec),
          "new separate investigator PFS")
    check(any("overall survival" in x["measure"].lower() for x in sec), "new secondary OS")


def verify_text(dat, blobs):
    title = html_text(blobs["ext1"])
    check(all(x in title for x in ["bicr-assessed pfs per recist", "itt population",
                                   "as assessed by the investigator", "as first-line treatment"]),
          "Nature Extended Data 1 title/caption")
    for key in ("fig2", "fig3"):
        check("first-line or second-line treatment" in html_text(blobs[key]), key + " line caption")
    check("assessed by bicr" in html_text(blobs["fig2"]), "positive PFS Fig2 assessor")
    for key in ("fig3", "ext2"):
        check("no adjustment of multiplicity" in html_text(blobs[key]), key + " OS caption")
    sponsor1, sponsor2 = (page(blobs["sponsor"], i).lower() for i in (1, 2))
    check(all(s in sponsor1 for s in ("30 november 2022", "0.0273", "0.0102", "0.0445")),
          "sponsor PFS and DCO")
    check(all(s in sponsor2 for s in ("descriptive analysis", "nominal p = 0.0148", "nominal p = 0.0145")),
          "sponsor OS nominal labels")
    for key in ("guid2024", "guid2024_mirror"):
        text = no_spaces(page(blobs[key], 14))
        for s in ("TORCHLIGHT", "PD-L1阳", "显著改善患者PFS", "0.0102", "0.0148"):
            check(s in text, (key, s))
    ph2, ph3, ph4 = (page(blobs["pharm"], i) for i in (2,3,4))
    for s in ("NCT04085276 和 NCT03777579", "531", "353", "178", "CPS）≥1"):
        check(no_spaces(s) in no_spaces(ph2), ("China Pharmacy PDF §1.1", s))
    for key, row in dat["economy"]["fits"].items():
        for label in ("a", "b"):
            tokens = " ".join(f"{x:.3f}" for x in row[label])
            line = next((ln for ln in ph3.splitlines() if tokens.replace(" ","") in no_spaces(ln)), None)
            check(line is not None, ("China Pharmacy Table 1 PDF", key, label, tokens))
    for v in (*dat["economy"]["printed"]["qaly"], *dat["economy"]["printed"]["cost"],
              *(dat["economy"]["printed"][k] for k in ("delta_qaly", "delta_cost", "icer"))):
        check(v in no_spaces(ph4), ("China Pharmacy Table 4 PDF", v))
    print("PASS primary document labels, dual registry, economics printed cells")


def fetch_sources(d):
    keys = ["fig2","fig3","ext1","ext2","ext1_art","pfs_xlsx","os_xlsx",
            "nct1","nct2","sponsor","guid2024","guid2024_mirror","pharm"]
    def one(key):
        spec = d["sources"][key]
        raw = get(spec["url"])
        h = digest(raw)
        if "sha256" in spec:
            check(h == spec["sha256"], (key, "immutable source bytes", h))
        if "snapshot_sha256" in spec and spec["snapshot_sha256"] != h:
            print("REGISTRY changed revision or bytes (current semantic checks follow):", key, h)
        else:
            print("GET", key, h)
        return key, raw
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        blobs = dict(pool.map(one, keys))
    verify_registries(blobs["nct1"], blobs["nct2"])
    verify_text(d, blobs)
    check_xlsx(d, blobs["pfs_xlsx"], blobs["os_xlsx"])


def catalogs(d):
    def one(pair):
        key, spec = pair
        raw = get(spec["url"])
        rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
        check(rows and spec["field"] in rows[0], (key, "catalog format"))
        field = spec["field"]
        known = set(x.lower() for x in d["scope_dois"])
        hits = sorted({doi for row in rows for doi in known
                       if doi in unquote(row.get(field) or "").lower()})
        print("CATALOG", key, len(rows), digest(raw), "scope DOI matches", hits)
        if digest(raw) == spec["sha256"]:
            check(len(rows) == spec["n"] and not hits, key + " original scan")
        else:
            print("CATALOG differs from recorded snapshot; this scan uses the current source", key)
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(one, d["catalogs"].items()))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--evidence", default=str(Path(globals().get("__file__", "verify.py")).with_name("evidence.json")))
    p.add_argument("--sources", action="store_true")
    p.add_argument("--catalogs", action="store_true")
    a = p.parse_args()
    if a.evidence == "-":
        d = json.load(sys.stdin)
    else:
        with open(a.evidence, encoding="utf-8") as f:
            d = json.load(f)
    economy(d)
    if a.sources:
        fetch_sources(d)
    if a.catalogs:
        catalogs(d)


if __name__ == "__main__":
    main()
