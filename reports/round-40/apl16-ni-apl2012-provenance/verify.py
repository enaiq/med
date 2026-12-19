#!/usr/bin/env python3
"""Reproduce the APL16 and APL2012 aggregate evidence audit (Python 3 stdlib)."""

import argparse
import csv
import hashlib
import io
import json
from itertools import product
from math import isclose, sqrt
from pathlib import Path
import re
from statistics import NormalDist
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

NORM = NormalDist()


def get(url):
    request = Request(url, headers={"User-Agent": "Mozilla/5.0 research-integrity provenance audit"})
    with urlopen(request, timeout=20) as response:
        return response.read()


def doi(value):
    return re.sub(r"^https?://(?:dx\.)?doi\.org/", "", (value or "").strip().lower())


def live(data):
    blobs = {}
    for src in data["assets"]:
        raw = get(src["url"])
        digest = hashlib.sha256(raw).hexdigest()
        if digest != src["sha256"]:
            raise ValueError(f"Snapshot changed for {src['id']}: expected {src['sha256']}, got {digest}")
        blobs[src["id"]] = raw
    reg16 = json.loads(blobs["a16_reg"])["protocolSection"]
    reg12 = json.loads(blobs["a12_reg"])["protocolSection"]
    for reg, trial, last in [(reg16, data["apl16"], data["apl16"]["registry"]["snapshot_last_posted"]),
                              (reg12, data["apl2012"], data["apl2012"]["registry_snapshot_last_posted"])]:
        assert reg["identificationModule"]["nctId"] == trial["trial_id"]
        assert reg["statusModule"]["lastUpdatePostDateStruct"]["date"] == last
    assert reg16["outcomesModule"]["primaryOutcomes"][0]["timeFrame"] == "At 2 years"
    assert reg16["outcomesModule"]["primaryOutcomes"][0]["measure"] == "Disease-free survival (DFS)"
    assert any(x["measure"] == "Event-free survival" and "36 months" in x["timeFrame"]
               for x in reg16["outcomesModule"]["secondaryOutcomes"])
    assert "3 years" in reg12["outcomesModule"]["primaryOutcomes"][0]["timeFrame"].lower()

    def jats_text(raw):
        flattened = " ".join(ET.fromstring(raw).itertext())
        return " ".join(flattened.replace("−", "-").split())

    final = jats_text(blobs["a16_jats"])
    for needle in ["non-inferiority margin of -5%", "non-inferiority margin of -10%",
                   "2-year DFS was 97%", "-4.8 to 6.9", "-4.9 to 7.0"]:
        assert needle in final, needle
    protocol = jats_text(blobs["a16_protocol_jats"])
    assert re.search(r"margin of -\s*5%", protocol)
    assert "5% type I error (one-sided)" in protocol
    guide = jats_text(blobs["cn_jats"])
    for needle in ["267", "93.2", "87.4", "9.9"]:
        assert needle in guide, needle

    for key, source in data["novelty_catalogs"].items():
        raw = get(source["url"])
        assert hashlib.sha256(raw).hexdigest() == source["sha256"], key
        rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
        ids = {doi(r[source["field"]]) for r in rows}
        assert len(rows) == source["n"]
        assert sorted(ids.intersection(data["novelty_dois"])) == source["hits"], key
    print(f"Live: {len(blobs)} sources; 2 registries, 3 JATS text checks, 3 novelty catalogs verified.")


def verify_apl16(trial):
    f = trial["final"]
    assert trial["protocol_2020"]["margin"] == f["margin_methods"] == -5
    assert f["margin_results"] == -10
    for setname in ["itt", "pp"]:
        set_ = f[setname]
        rates = set_["rate_pct"]
        assert rates["RIF"] - rates["ATO"] == set_["contrast_RIF_minus_ATO_pp"] == -1
        lo, hi = set_["ci95_pp"]
        midpoint = (lo + hi) / 2
        assert isclose(midpoint, 1.05)
        assert f["margin_results"] < -hi < f["margin_methods"] < lo
        print(f"APL16 {setname.upper()} contrast=-1 pp; centre={midpoint:+.2f}, "
              f"reflected=[{-hi:+.1f},{-lo:+.1f}] pp.")
    assert f["screened"] - f["excluded"] == sum(f["randomized_arm_size"].values()) == f["randomized"]
    assert f["relapse_by_arm"] == {"ATO": 1, "RIF": 1} and f["deaths_among_randomized"] == 0
    fig = trial["fig3"]
    intervals = {}
    for arm, (start, end) in fig["event_brackets_months"].items():
        at_risk = dict(zip(fig["months"], fig["at_risk"][arm]))
        intervals[arm] = range(at_risk[end] + f["relapse_by_arm"][arm], at_risk[start] + 1)

    def single_event(risk):
        survival = 1 - 1 / risk
        var = survival ** 2 / (risk * (risk - 1))
        return survival, var

    def pct(x):
        return 100 * x

    lows_twoside, lows_oneside, fingerprint = [], [], []
    z2, z1 = NORM.inv_cdf(.975), NORM.inv_cdf(.95)
    for ra, rr in product(intervals["ATO"], intervals["RIF"]):
        sa, va = single_event(ra)
        sr, vr = single_event(rr)
        se = sqrt(va + vr)
        lows_twoside.append(pct(sr - sa - z2 * se))
        lows_oneside.append(pct(sr - sa - z1 * se))

        contrast = sa - sr
        wa, wr = f["randomized_arm_size"]["ATO"], f["randomized_arm_size"]["RIF"]
        bw = z2 * sqrt(sa * (1 - sa) / wa + sr * (1 - sr) / wr)
        lo, hi = pct(contrast - bw), pct(contrast + bw)
        if [round(lo, 1), round(hi, 1)] == f["itt"]["ci95_pp"]:
            fingerprint.append((ra, rr, pct(contrast), lo, hi))
    assert len(lows_twoside) == len(lows_oneside) == 130
    two = (min(lows_twoside), max(lows_twoside))
    one = (min(lows_oneside), max(lows_oneside))
    assert tuple(round(x, 5) for x in two) == (-8.07133, -5.98093)
    assert tuple(round(x, 5) for x in one) == (-6.94021, -5.07890)
    assert all(f["margin_results"] < x < f["margin_methods"] for x in lows_twoside + lows_oneside)
    assert [(i, j) for i, j, _, _, _ in fingerprint] == [(51, 33)]
    ra, rr, point, lo, hi = fingerprint[0]
    print(f"APL16 Fig3 130 pairs: two-sided Greenwood lower range [{two[0]:.8f},{two[1]:.8f}]; "
          f"one-sided [{one[0]:.8f},{one[1]:.8f}] pp.")
    print(f"APL16 alternative baseline Wald match: (ATO,RIF)=({ra},{rr}); ATO−RIF={point:+.8f}, "
          f"interval=[{lo:+.8f},{hi:+.8f}] pp (diagnostic, not the original algorithm).")


def verify_apl2012(t):
    high, guide, p = t["high_risk"], t["guide_2025"], t["primary"]
    assert t["randomized"] == sum(t["randomized_arms"].values()) == 755
    risk_set = sum(high["randomized_by_arm"].values())
    assert high["randomized_by_arm"] == high["fig2D_at_risk_month0"]
    assert risk_set == high["fig2F_randomized_high_CIR"] == 235
    assert high["enrolled"] == high["fig2E_study_entry_high_OS"] == guide["stated_high_risk_n"] == 267
    assert guide["diagnosis_high_WBC_rule"] == high["induction_leukocytosis_WBC_rule"] != high["diagnosis_high_WBC_rule"]
    assert guide["dfs7_pct"] == high["dfs7_pct"] and guide["cir7_pct"] == high["cir7_pct"]
    assert guide["dfs7_p"] == high["dfs7_p"] and guide["cir7_p"] == round(high["cir7_p"], 2)
    drop = high["enrolled"] - risk_set
    assert drop == 32
    print(f"APL2012 high-risk enrolled/randomized: {high['enrolled']}/{risk_set}; "
          f"gap={drop} ({100*drop/high['enrolled']:.4f}% of enrolled).")

    x, n = p["success_n_by_arm"]["ATO"]
    y, m = p["success_n_by_arm"]["non_ATO"]
    assert n + m == p["binary_status_observed_n"] == 658
    assert 658 + p["censored_before_three_years_n"] + p["lost_before_three_years_n"] == 755
    a, b = x / n, y / m
    w = NORM.inv_cdf(.975) * sqrt(a*(1-a)/n + b*(1-b)/m)
    pt, lo, hi = (100*q for q in [a-b, a-b-w, a-b+w])
    assert round(pt, 2) == p["reported_difference_pp"]
    assert [round(lo, 2), round(hi, 2)] == p["reported_ci95_pp"]
    print(f"APL2012 primary positive control: binary contrast={pt:+.8f}; [{lo:+.8f},{hi:+.8f}] pp.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", action="store_true")
    args = parser.parse_args()
    data = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    verify_apl16(data["apl16"])
    verify_apl2012(data["apl2012"])
    if args.live:
        live(data)


if __name__ == "__main__":
    main()
