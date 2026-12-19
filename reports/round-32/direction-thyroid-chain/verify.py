#!/usr/bin/env python3
"""Reproduce DIRECTION and adjacent guideline safety-table comparisons from public aggregates."""
import argparse
import csv
import hashlib
import io
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from urllib.parse import unquote
from urllib.request import Request, urlopen

def percent(pair, digits=1):
    n, d = pair
    assert 0 <= n <= d and d
    return (Decimal(100) * n / d).quantize(Decimal(10) ** -digits, rounding=ROUND_HALF_UP)

def match(pair, published):
    desired = Decimal(str(published))
    assert percent(pair, -desired.as_tuple().exponent) == desired, (pair, published)
    return desired

def exact(pair):
    n, d = pair
    assert 0 <= n <= d and d
    return Decimal(100) * n / d

def fmt(pairs):
    return ", ".join(f"{a}/{b}={percent((a,b),2)}%" for a,b in pairs)

def read_url(url):
    return urlopen(Request(url, headers={"User-Agent": "Mozilla/5.0"}), timeout=20).read()

def check_catalogs(data):
    status = True
    for name, spec in data["catalogs"].items():
        try:
            raw = read_url(spec["url"])
            observed_hash = hashlib.sha256(raw).hexdigest()
            rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
            fields = {unquote(r.get(spec["field"]) or "").lower() for r in rows}
            hits = [doi for doi in data["scope_dois"] if any(doi.lower() in field for field in fields)]
            print(name, len(rows), observed_hash, "DOI matches:", hits)
            print("  snapshot:", "unchanged" if observed_hash == spec["sha256"] else "updated")
            status = status and not hits
        except Exception as exc:
            print(name, "fetch blocked:", str(exc))
            status = False
    return status

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default=Path(__file__).with_name("evidence.json"), type=Path)
    ap.add_argument("--catalogs", action="store_true")
    args = ap.parse_args()
    data = json.loads(args.input.read_text(encoding="utf-8"))
    g = data["g24_g25_rows"]
    a = data["anlotinib"]
    rows = [("grade3_related","grade3"),("dose_reduction","dose_reduction"),("ae_discontinuation","ae_discontinuation")]
    for stem, table_key in rows:
        published = g["anlotinib"][table_key]
        match(a["MTC"][stem], published)
        assert percent(a["DTC"][stem]) != Decimal(str(published))
    print("Anlotinib guidelines and MTC:", fmt([a["MTC"][stem] for stem, _ in rows]))
    print("Anlotinib DTC, same meanings:", fmt([a["DTC"][stem] for stem, _ in rows]))
    sc = data["grade3"]
    for drug in ("donafenib","lenvatinib","apatinib"):
        all_cause = sc[drug]["all_arms"][0]
        related = sc[drug]["related_arm"]
        match(related if drug == "donafenib" else all_cause, g[drug]["grade3"])
        print(drug, "grade >=3 all/related:", fmt([all_cause, related]))
    don = sc["donafenib"]
    match(don["any_arms"][0], 99.2)
    match(don["dose_change_all"][0], 45.3)
    match(don["stop_all"][0], 9.4)
    print("Donafenib attribution difference:", round(exact(don["all_arms"][0])-exact(don["related_arm"]), 4), "pp")
    for phase, r in data["registration"].items():
        assert r["us_actual"] == r["china_target"] and r["trial_randomized"] == sum(r["arms"])
        assert r["us_actual"]-r["trial_randomized"] == 13
        print(phase, "registry actual/target/randomized:", r["us_actual"], r["china_target"], r["trial_randomized"])
    p = data["phase3"]
    r = p["randomized"]
    i = p["iitt"]
    m = p["without_postbaseline_still_blinded"]
    assert [r_j - i_j for r_j,i_j in zip(r,i)] == m
    assert p["dcr_ct_minimum_days"] == 28 and p["dcr_s2_minimum_weeks"]*7 == 42
    assert sum(p["prior_tki"]) == 35 and sum(r) == 191
    for stem, displayed in (("or_counts", (23.3,1.7)),("dcr_6wk_counts", (93.3,79.3)),("dcr_6mo_posthoc_counts", (52.5,29.3))):
        k = p[stem]
        observed = list(zip(k,i))
        for a, d in zip(observed, displayed):
            match(a,d)
        zero_miss = list(zip(k,r))
        low = exact((k[0],r[0])) - exact((k[1]+m[1],r[1]))
        high = exact((k[0]+m[0],r[0])) - exact((k[1],r[1]))
        print(stem, "iITT:", fmt(observed), "| missing as nonresponse:", fmt(zero_miss),
              "| crude percentage-point difference bounds:", round(low,4), round(high,4))
    print("Open-label patients already treated/crossed from placebo:", *p["crossover"])
    print("Displayed 18-month survival difference (descriptive only):", Decimal(str(p["observed_os_18mo"][0]))-Decimal(str(p["observed_os_18mo"][1])), "pp")
    if args.catalogs:
        return 0 if check_catalogs(data) else 1
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
