"""Reproduce public arm counts in SOPHIA and SOPHIA CHINA."""
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import json
import sys


def frac(k, n):
    assert 0 <= k <= n
    return Decimal(100) * k / n


def pct1(x):
    return float(x.quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))


def main(e):
    a, b, s = e["global"], e["china"], e["sources"]
    n = b["randomized"]
    assert a["id"] != b["id"] and [a["phase"], b["phase"]] == [3, 2]
    assert sum(a["randomized"]) == 536 and sum(n) == 123 and sum(b["safety"]) == 122
    assert s["bmc"]["named_bridge_phase"] == a["phase"]
    assert s["bmc"]["named_bridge_phase"] != b["phase"]
    assert s["bmc"]["reported_median_bicr_pfs"] == b["bicr"]["median"]
    t = b["table1_prior"]
    for drug in ("pyrotinib", "lapatinib"):
        x = t[drug]
        p = [frac(k, d) for k, d in zip(x["count"], n, strict=True)]
        assert [pct1(r) for r in p] == x["display_percent"]
        print(f"{drug}, prior exposure: {p[0]:.6f}% / {p[1]:.6f}%")
    assert s["bmc"]["reported_experimental_prior_pct"] == [t[k]["display_percent"][0] for k in ("pyrotinib", "lapatinib")]
    total_prior = sum(t["pyrotinib"]["count"])
    assert total_prior == 89
    printed = pct1(frac(total_prior, sum(n)))
    assert printed == t["pyrotinib"]["overall_percent"] == s["roundtable"]["earlier_pct"]
    assert s["roundtable"]["later_randomization"] == n
    assert total_prior - n[0] == 27
    x = b["bicr"]
    assert sum(x["events"]) == 70
    assert [pct1(frac(k, d)) for k, d in zip(x["events"], n, strict=True)] == x["display_event_percent"]
    assert x["hr"] < x["bridge_point_threshold"] < 1 and x["ci"][0] < 1 < x["ci"][1]
    print(f"China pooled prior pyrotinib: {total_prior}/{sum(n)} = {frac(total_prior, sum(n)):.6f}% (single-arm assignment has n={n[0]})")
    print(f"China BICR PFS events: {x['events']} = {sum(x['events'])}; point-threshold and CI kept separate.")


if __name__ == "__main__":
    if "INPUT" in globals():
        main(INPUT)
    else:
        path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("evidence.json")
        main(json.loads(path.read_text(encoding="utf-8")))
