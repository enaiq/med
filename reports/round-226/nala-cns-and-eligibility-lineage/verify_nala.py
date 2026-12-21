"""Recalculate the adult NALA aggregate bookkeeping from evidence.json."""
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import json
import sys


def percentage(n, d):
    assert 0 <= n <= d
    return Decimal(100) * n / d


def rounded(x, places=0):
    return x.quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP)


def main(data):
    t = data["adult_trial"]
    s = data["sources"]
    a = data["analyses"]
    itt, safety = t["itt"], t["safety"]
    n = sum(itt)
    assert n == 621 and sum(safety) == 614
    conf = s["aacr_conference"]
    yes, no = conf["arm_with_known_cns"], conf["arm_without_reported_cns"]
    assert [x+y for x, y in zip(yes, no, strict=True)] == itt
    assert sum(yes) == conf["text_with_cns"][0] == 101
    assert sum(no) == conf["text_without_cns"][0] == 520
    assert conf["text_total"] == n
    y, z = percentage(sum(yes), n), percentage(sum(no), n)
    assert rounded(y) == conf["text_with_cns"][1] == 16
    assert rounded(z) == 84 and rounded(z) != conf["text_without_cns"][1]
    eligible_denoms = [d for d in range(520, 2000) if rounded(percentage(520, d)) == 74]
    assert eligible_denoms == list(range(698, 708))
    p = a["table1_prior"]
    assert [x+y for x, y in zip(p["two"], p["three_plus"], strict=True)] == itt
    assert s["fda_label"]["prior_min_inclusive"] == 2
    cns = a["overall_cns"]
    assert sum(cns["events"]) == 130
    assert s["review"]["cns"]["printed_pct"] == cns["cumulative_pct"]
    assert s["review"]["cns"]["p"] == cns["stratified_gray_p"]
    cr = [percentage(k, d) for k, d in zip(cns["events"], itt, strict=True)]
    assert [float(rounded(x, 1)) for x in cr] == cns["printed_crude_pct"]
    ae = a["count_safety_control"]
    rates = [percentage(k, d) for k, d in zip(ae["counts"], safety, strict=True)]
    assert [float(rounded(x, 1)) for x in rates] == ae["pct"]
    print(f"NALA randomized={n}, safety={sum(safety)}, recorded CNS interventions={sum(cns['events'])}")
    print(f"CNS strata: {sum(yes)}/{n}={y:.6f}%, {sum(no)}/{n}={z:.6f}%; 520 showing 74% requires {eligible_denoms[0]}–{eligible_denoms[-1]}")
    print(f"Exactly two prior lines: {sum(p['two'])}/{n}={percentage(sum(p['two']), n):.6f}%")
    print(f"CNS observed event percentages: {cr[0]:.6f}% / {cr[1]:.6f}%")
    print(f"Grade 3 percentages in safety groups: {rates[0]:.6f}% / {rates[1]:.6f}%")


if __name__ == "__main__":
    if "INPUT" in globals():
        main(INPUT)
    else:
        file = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("evidence.json")
        main(json.loads(file.read_text(encoding="utf-8")))
