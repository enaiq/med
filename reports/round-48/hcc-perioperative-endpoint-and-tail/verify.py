#!/usr/bin/env python3
"""Reproduce R48 with source-level aggregates and only Python stdlib."""
import argparse
import csv
import hashlib
import json
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
from urllib.parse import unquote


def parse_panel(record, times):
    risk = record["n_risk"]
    censored = record["n_cumulative_censored"]
    assert len(risk) == len(censored) == len(times)
    assert risk[-1] == 0 and censored[0] == 0
    observed = []
    bounds = {times[0]: (Fraction(1), Fraction(1))}
    lo = hi = Fraction(1)
    for i, (n, next_n) in enumerate(zip(risk, risk[1:])):
        c = censored[i + 1] - censored[i]
        d = n - next_n - c
        assert min(c, d, next_n) >= 0, (times[i:i + 2], n, next_n, c, d)
        observed.append(d)
        if d:
            # For a specified interval, no patient-level ordering is needed:
            # censoring first gives the smallest KM factor; events first the largest.
            lo *= Fraction(n - c - d, n - c)
            hi *= Fraction(n - d, n)
        bounds[times[i + 1]] = lo, hi
    assert sum(observed) == risk[0] - risk[-1] - censored[-1]
    if record["events_printed"] is not None:
        assert sum(observed) == record["events_printed"]
    for t, p in zip((12, 24, 36), record["km_percent_at_12_24_36"]):
        p = Fraction(str(p)) / 100
        half_cell = Fraction(5, 10000)
        lo, hi = bounds[t]
        assert lo <= p + half_cell and hi >= p - half_cell, (t, lo, hi, p)
    return observed, bounds


def sources(audit, archive):
    for v in audit["sources"].values():
        if "sha256" in v:
            path = archive / v["file"]
            assert hashlib.sha256(path.read_bytes()).hexdigest() == v["sha256"], path
    novelty = audit["novelty"]
    for rec in novelty["datasets"]:
        path = archive / rec["file"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == rec["sha256"], path
        with path.open(encoding="utf-8-sig", newline="") as f:
            reader = csv.reader(f)
            next(reader)
            rows = list(reader)
        hits = [
            i for i, row in enumerate(rows, start=2)
            if any(needle in unquote("|".join(row)).lower() for needle in novelty["ids"])
        ]
        assert len(rows) == rec["row_count"] and len(hits) == rec["exact_id_hits"]
        print(f'Source archive: {path.name}: {len(rows)} rows; exact ID hits = {len(hits)}')
    ca = json.loads((archive / "cares_reg.json").read_text())
    out = ca["protocolSection"]["outcomesModule"]
    dfs = next(x for x in out["secondaryOutcomes"] if x["measure"].startswith("Disease-free"))
    birc = next(x for x in out["secondaryOutcomes"] if "BIRC" in x["measure"])
    assert "from randomization" in dfs["description"]
    assert "primary endpoint" in birc["description"]
    assert "investigator" in out["primaryOutcomes"][0]["measure"]
    im = json.loads((archive / "im_reg.json").read_text())
    primary = im["protocolSection"]["outcomesModule"]["primaryOutcomes"][0]
    assert "Recurrence-Free Survival (RFS)" in primary["measure"]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sources", type=Path, help="optional downloaded source archive")
    args = parser.parse_args()
    audit = json.loads(Path(__file__).with_name("evidence.json").read_text())
    trial = audit["CARES009"]
    f = trial["EFS_Figure_2"]
    times = f["time_months"]
    stage = trial["baseline_CNLC_count"]
    rp = trial["trial_report"]
    panels = ("A_investigator", "B_retro_BIRC")
    dec = lambda number: Decimal(str(number))
    print("Figure 2 interval events; ticks =", times)
    tails = {}
    for panel in panels:
        hands = f[panel]
        for arm in ("perioperative", "control"):
            series = hands[arm]
            events, bounds = parse_panel(series, times)
            print(f"{panel}, {arm}: {events}; total {sum(events)}")
            window = events[times.index(36):times.index(48)]
            tails[panel, arm] = window
            print(f"  events from 36 months over tick intervals 36–39,39–42,42–45,45–48: {window}")
            for t in (12, 24, 36):
                lo, hi = bounds[t]
                print(f"  time {t} months: bounds from grouped exits {float(lo)*100:.3f}% to {float(hi)*100:.3f}%")
        end = [hands[arm]["km_percent_at_12_24_36"][-1] for arm in ("perioperative", "control")]
        print("  published 36-month absolute difference (percentage points):", dec(end[0]) - dec(end[1]))
    assert tails[panels[0], "perioperative"] == [0, 0, 1, 0]
    assert tails[panels[1], "perioperative"] == [1, 0, 0, 0]
    a = f[panels[0]]["perioperative"]
    j = times.index(42)
    assert 42 < f[panels[0]]["estimator"]["median_mo"][0] < 45
    # Exact single-event risk set is bounded by its bracketing displayed risks.
    event_risk_lo, event_risk_hi = a["n_risk"][j + 1] + 1, a["n_risk"][j]
    p36 = Fraction(str(a["km_percent_at_12_24_36"][-1])) / 100
    half_cell = Fraction(5, 10000)
    post_lo = (p36 - half_cell) * (1 - Fraction(1, event_risk_lo))
    post_hi = (p36 + half_cell) * (1 - Fraction(1, event_risk_hi))
    assert post_hi < Fraction(1, 2) < p36 - half_cell
    print(f"  the 42–45-month investigator perioperative event has possible risk set "
          f"{event_risk_lo}–{event_risk_hi}; post-step bound "
          f"{100*float(post_lo):.2f}% to {100*float(post_hi):.2f}% "
          "(only the published 36-month rate and interval counts used)")
    r0_prop = [Fraction(a, b) for a, b in zip(rp["n_r0"], rp["n_itt"])]
    assert rp["n_r0"] == rp["n_resected"]
    print("  received resection / randomized (%):", [round(100*float(x), 4) for x in r0_prop])
    print(f"  resection difference, percentage points: {100*float(r0_prop[0]-r0_prop[1]):.4f}")
    pop = [stage["perioperative"], stage["control"]]
    assert list(map(sum, pop)) == rp["n_itt"]
    old_support = sum(a[1] + a[2] for a in pop)
    new_support = sum(a[0] + a[3] for a in pop)
    assert old_support + new_support == sum(rp["n_itt"])
    print(f"  v1-stage range n={old_support}; added Ib/IIIa n={new_support}/{sum(rp['n_itt'])}"
          f" ({100*new_support/sum(rp['n_itt']):.4f}%)")
    assert trial["registry"][1]["DFS_origin"] == "surgery"
    assert [v["DFS_origin"] for v in trial["registry"][2:]] == ["randomization", "randomization"]
    assert rp["DFS_origin"] == "surgical resection"
    if args.sources:
        sources(audit, args.sources)


if __name__ == "__main__":
    main()
