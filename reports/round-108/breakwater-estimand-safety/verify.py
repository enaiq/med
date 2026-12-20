#!/usr/bin/env python3
"""Reproduce BREAKWATER public aggregate checks; Python standard library only."""
import argparse
import csv
import hashlib
import json
import math
import re
from pathlib import Path
from statistics import NormalDist

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "evidence.json").read_text(encoding="utf-8"))
Z = NormalDist().inv_cdf(0.975)


def pct(a):
    x, n = a
    assert 0 <= x <= n and n > 0
    return 100 * x / n


def wilson(x, n):
    p = x / n
    f = 1 + Z * Z / n
    c = (p + Z * Z / (2 * n)) / f
    h = Z * math.sqrt(p * (1 - p) / n + Z * Z / (4 * n * n)) / f
    return c - h, c + h


def newcombe(a, b):
    x, n = a
    y, m = b
    p, q = x / n, y / m
    pa, pb = wilson(x, n)
    qa, qb = wilson(y, m)
    d = p - q
    return tuple(100 * x for x in (d, d - math.hypot(p - pa, qb - q),
                                   d + math.hypot(pb - p, q - qa)))


def assigned_arms_compare(name, pairs, expected=None):
    v = [pct(p) for p in pairs]
    if expected is not None:
        assert [round(x, 1) for x in v] == expected, (name, v, expected)
    d, lo, hi = newcombe(*pairs)
    print(f"{name}: {v[0]:.5f}% vs {v[1]:.5f}%; RD {d:+.5f}pp "
          f"(95% Newcombe CI {lo:+.5f}, {hi:+.5f})")
    return d


def replay():
    s = DATA["safety"]
    d_all = assigned_arms_compare("Any serious TEAE", s["all_serious"], s["all_serious_display_pct"])
    d_rel = assigned_arms_compare("Serious TEAE related to any intervention", s["related_serious"],
                                  s["related_serious_display_pct"])
    print(f"Attribution relabel inflation B/C: {pct(s['all_serious'][0]) - pct(s['related_serious'][0]):+.5f}pp"
          f" / {pct(s['all_serious'][1]) - pct(s['related_serious'][1]):+.5f}pp; "
          f"difference of crude differences {d_all - d_rel:+.5f}pp")
    assert d_all > 0 > d_rel
    assert [x[1] for x in s["all_serious"]] == [x[1] for x in s["related_serious"]]
    assert [x[1] for x in s["all_serious"]] == [232, 229]
    assert s["randomized"] == [236, 243]
    assigned_arms_compare("Early FDA all-causality", s["old_all_serious"], [37.7, 34.6])
    assigned_arms_compare("Early FDA investigator-attributed", s["old_related_serious"], [18.2, 19.3])
    en = DATA["enrollment"]
    n = [sum(en[x]) for x in ("sli", "phase3", "cohort3")]
    assert n == [57, 637, 147] and sum(n) == en["whole_latest"] == 841
    assert en["journal_and_sponsor_2025"] == 831
    print(f"Whole registry: {n[0]} + {n[1]} + {n[2]} = {sum(n)}; old sponsor/CJCR 831")
    t = DATA["endpoints"]
    assert t["os_phase3"]["denominator"] == t["pfs_phase3"]["denominator"] == s["randomized"]
    assert sum(t["os_phase3"]["event"]) == 242
    assert [round(pct(x), 1) for x in zip(t["os_phase3"]["event"], s["randomized"])] == [39.8, 60.9]
    assert t["design_timing"]["early_os_one_sided_p"] > t["design_timing"]["early_os_one_sided_boundary"]
    print("Phase 3 OS: 242 events, median 30.3/15.1 months, HR .49; early OS P exceeds that analysis boundary")
    for x in ("os_phase3", "pfs_phase3", "ttr_phase3", "os_cohort3", "ttr_cohort3", "pfs_sli", "os_sli"):
        r = t[x]
        print(f"{x}: registry {r['registry_origin']}; protocol {r['protocol_origin']}")
    rr = DATA["efficacy"]
    for name, o in rr.items():
        if "counts_CR_PR" in o:
            assert [sum(x) for x in o["counts_CR_PR"]] == [x[0] for x in o["pairs"]]
        assert [round(pct(x), 1) for x in o["pairs"]] == o["display_pct"]
        assigned_arms_compare(name, o["pairs"], o["display_pct"])
    for suffix, a, b in (
        ("original", "cohort3_primary_ORR", "main_primary_ORR"),
        ("updated", "cohort3_updated_ORR", "main_updated_descriptive_ORR"),
    ):
        assigned_arms_compare("Cross-cohort active-arm descriptive " + suffix,
                              [rr[a]["pairs"][0], rr[b]["pairs"][0]])
    assert rr["main_primary_ORR"]["DOR_months"] == [13.9, 11.1]
    assert rr["main_updated_descriptive_ORR"]["DOR_months"] == [13.9, 10.8]
    print("DOR line: 13.9/11.1 months in early ORR subset versus 13.9/10.8 in updated whole B/C")


def reg_measurements(row):
    return [float(x["value"]) for x in row["classes"][0]["categories"][0]["measurements"]]


def reg_denoms(row):
    return [int(x["value"]) for x in row["denoms"][0]["counts"]]


def check_registry(path):
    b = path.read_bytes()
    d = json.loads(b)
    version = d["protocolSection"]["statusModule"]["lastUpdatePostDateStruct"]["date"]
    expected_version = DATA["sources"]["registry"]["last_update_posted"]
    assert version == expected_version, f"Use frozen {expected_version} registry version, received {version}"
    ps = d["protocolSection"]
    assert ps["identificationModule"]["nctId"] == DATA["trial"]
    assert ps["designModule"]["enrollmentInfo"] == {"count": 841, "type": "ACTUAL"}
    rs = d["resultsSection"]
    flow = rs["participantFlowModule"]["periods"]
    n = []
    for section in flow:
        started, = [k for k in section["milestones"] if k["type"] == "STARTED"]
        n.append([int(v["numSubjects"]) for v in started["achievements"] if int(v["numSubjects"])])
    assert n == [[30, 27], [158, 236, 243], [73, 74]]
    event = rs["adverseEventsModule"]["eventGroups"]
    sae = {g["id"]: [g["seriousNumAffected"], g["seriousNumAtRisk"]] for g in event}
    assert [sae["EG003"], sae["EG004"]] == DATA["safety"]["all_serious"]
    t = DATA["endpoints"]
    out = {o["title"]: o for o in rs["outcomeMeasuresModule"]["outcomeMeasures"]}
    planned = {o["measure"]: o for k in ("primaryOutcomes", "secondaryOutcomes")
               for o in ps["outcomesModule"][k]}
    for nam in ("os_phase3", "pfs_phase3", "ttr_phase3", "os_cohort3", "ttr_cohort3", "pfs_sli", "os_sli"):
        exp = t[nam]
        for cat in (out, planned):
            o = cat[exp["registry_entry"]]
            assert exp["registry_origin"] in o["description"].lower(), nam
            assert exp["registry_origin"] in o["timeFrame"].lower(), nam
    for nam in ("os_phase3", "pfs_phase3"):
        exp = t[nam]
        row = out[exp["registry_entry"]]
        assert reg_denoms(row) == exp["denominator"]
        assert reg_measurements(row) == exp["median_months"]
        a, = row["analyses"]
        assert float(a["paramValue"]) == exp["hr"]
        assert [float(a["ciLowerLimit"]), float(a["ciUpperLimit"])] == exp["ci"]
        assert a["statisticalComment"] == exp["registry_p_comment"]
    os_row = out[t["os_phase3"]["registry_entry"]]
    assert t["os_phase3"]["registry_population_description_marker"] in os_row["populationDescription"]
    sl = out[t["pfs_sli"]["registry_entry"]]
    assert t["pfs_sli"]["registry_population_description_marker"] in sl["populationDescription"]
    c3os = out[t["os_cohort3"]["registry_entry"]]
    assert not c3os.get("classes") and not c3os.get("denoms")
    for nam in ("ttr_phase3", "ttr_cohort3"):
        e = t[nam]
        assert reg_denoms(out[e["registry_entry"]]) == e["responders"]
        assert reg_measurements(out[e["registry_entry"]]) == e["median_weeks"]
    print(f"Registry {version} personally unidentifiable outcomes, timelines and all-causality rows verified; "
          f"exact-byte hash matches frozen: {hashlib.sha256(b).hexdigest() == DATA['sources']['registry']['sha256']}")


def check_existing_sources(folder):
    checked = 0
    for row in DATA["sources"].values():
        if not row.get("cache_name"):
            continue
        f = folder / row["cache_name"]
        if not f.is_file():
            continue
        assert hashlib.sha256(f.read_bytes()).hexdigest() == row["sha256"], f.name
        checked += 1
        print("Source bytes verified:", f.name)
    assert checked > 0, "No named source files found in given directory"


def check_index(folder):
    prior = DATA["prior_check"]
    query = re.compile(prior["regex"], re.I)
    for name, expected in prior["evidence_files"].items():
        with (folder / name).open(encoding="utf-8-sig", newline="") as file:
            rows = list(csv.reader(file))[1:]
        matches = sum(bool(any(query.search(cell) for cell in row)) for row in rows)
        assert len(rows) == expected and matches == 0, (name, len(rows), matches)
        print(f"Frozen public prior index {name}: {len(rows)} rows, {matches} exact scoped matches")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--registry", type=Path)
    p.add_argument("--source-dir", type=Path)
    p.add_argument("--index-dir", type=Path)
    a = p.parse_args()
    replay()
    if a.registry:
        check_registry(a.registry)
    if a.source_dir:
        check_existing_sources(a.source_dir)
    if a.index_dir:
        check_index(a.index_dir)


if __name__ == "__main__":
    main()
