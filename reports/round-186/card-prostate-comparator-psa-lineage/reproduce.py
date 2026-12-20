"""Reproduce comparisons using the public aggregate figures in evidence.json."""
import json
from fractions import Fraction
from math import sqrt
from pathlib import Path
from statistics import NormalDist


def count_candidates(n, shown, digits=1):
    target = Fraction(str(shown))
    half = Fraction(1, 2 * 10**digits)
    return [x for x in range(n + 1) if target - half <= Fraction(100 * x, n) < target + half]


def band(shown, digits=1):
    target = Fraction(str(shown))
    half = Fraction(1, 2 * 10**digits)
    return target - half, target + half


def wald_pct(x, n):
    p = x / n
    d = NormalDist().inv_cdf(0.975) * sqrt(p * (1 - p) / n)
    return 100 * (p - d), 100 * (p + d)


def audit():
    data = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))["inputs"]
    card = data["card"]
    assert sum(card["randomized"]) == 255 and sum(card["treated"]) == 250
    assert sum(card["rpfs_events"]) == 196
    card_rpfs = card["rpfs_median_months"][0] - card["rpfs_median_months"][1]
    card_hazard_reduction = 100 * (1 - card["os_hr"])
    tropic_diff = data["tropic"]["os_median_months"][0] - data["tropic"]["os_median_months"][1]
    assert round(card_rpfs, 1) == 4.3 and round(card_hazard_reduction) == 36
    assert round(tropic_diff, 1) == 2.4
    print(f"CARD randomized/safety: {card['randomized']} / {card['treated']};"
          f" rPFS events {sum(card['rpfs_events'])}, median gap {card_rpfs:.1f} mo;"
          f" 1 - OS HR = {card_hazard_reduction:.1f}%.")
    print(f"TROPIC independent median OS contrast: {tropic_diff:.1f} mo.")
    for name in ("psa_article", "psa_eu", "orr_eu"):
        row = data[name]
        choices = [count_candidates(n, x) for n, x in zip(row["n"], row["pct_printed_one_place"])]
        assert all(len(c) == 1 for c in choices)
        xs = [c[0] for c in choices]
        assert xs == ([23, 6] if name == "orr_eu" else data["psa_article"]["responders"])
        print(name, "; ".join(f"{x}/{n} = {100*x/n:.6f}%" for x, n in zip(xs, row["n"])))
        if name == "psa_article":
            continue
        cis = [wald_pct(x, n) for x, n in zip(xs, row["n"])]
        for bounds, printed in zip(cis, row["ci_pct"]):
            assert [round(b, 1) for b in bounds] == printed
        print("  naive Wald 95% endpoint check:", [[round(b, 6) for b in ci] for ci in cis])
    us = data["orr_us_jev"]
    eu = data["orr_eu"]
    assert us["pct_printed_one_place"] == eu["pct_printed_one_place"]
    usa_left, usa_right = [band(x) for x in us["ci_pct"][0]]
    midpoint = [(a + b) / 2 for a, b in zip(usa_left, usa_right)]
    center = band(us["pct_printed_one_place"][0])
    assert midpoint[0] > center[1]
    print("US first ORR row caps imply an arithmetic midpoint window of",
          [float(x) for x in midpoint], "vs displayed point window", [float(x) for x in center],
          "(conditional on original-scale symmetry).")
    print("Published ORR P values, not re-estimated as a stratified test:",
          eu["stratified_cmh_p"], us["p"])
    dom = data["psa_other"]["domestic_citation"]
    ar = data["psa_article"]["pct_printed_one_place"]
    assert dom[1] == data["psa_other"]["cou_aa301_printed"][0]
    print(f"Juxtaposed display gaps (percentage points): {dom[0]-dom[1]:.1f} versus"
          f" {ar[0]-ar[1]:.1f} for the published randomized-arm estimates.")


if __name__ == "__main__":
    audit()
