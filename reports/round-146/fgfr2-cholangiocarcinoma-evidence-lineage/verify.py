"""Offline arithmetic for the published R146 aggregates."""
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

def percent(count, n):
    return Fraction(100 * count, n)

def integer_candidates(n, shown):
    center = Fraction(str(shown))
    step = Fraction(1, 20)
    return [k for k in range(n + 1) if center - step <= percent(k, n) < center + step]

def binomial_cdf(k, n, p):
    return sum(math.comb(n, j) * p ** j * (1 - p) ** (n - j) for j in range(k + 1))

def binomial_cdf_quantile(k, n, target):
    lo, hi = 0.0, 1.0
    for _ in range(72):
        md = (lo + hi) / 2
        if binomial_cdf(k, n, md) > target:
            lo = md
        else:
            hi = md
    return (lo + hi) / 2

def clopper_pearson(k, n):
    low = 0 if k == 0 else binomial_cdf_quantile(k - 1, n, 0.975)
    high = 1 if k == n else binomial_cdf_quantile(k, n, 0.025)
    return 100 * low, 100 * high

def fmt(p):
    return f"{float(p):.6f}"

def main(d):
    f, o, s, h, b = (d[k] for k in ("fight202", "foenix", "phase1_safety", "sponsor_dor", "cibi"))
    first, update, final, cite = (f[x] for x in ("first", "update", "final", "cn_citation"))
    for lock in first, final:
        assert lock["all"] == sum(lock[k] for k in ("A", "B", "C", "unassigned"))
    for lock in first, update, final:
        assert lock["A_or"] == lock["A_cr"] + lock["A_pr"]
    assert cite["consensus_os_m"] == cite["wjg_survival_m"] == first["median_fu_all_m"]
    delta_os = Fraction(str(first["A_os_m"])) - Fraction(str(cite["consensus_os_m"]))
    assert delta_os == Fraction("3.3")
    print("FIGHT-202 first median OS minus recited follow-up, months:", fmt(delta_os))
    n, a, r = first["A"], first["A_iCCA_count"], first["A_or"]
    bounds = [max(0, a + r - n), min(a, r)]
    assert a == 105 and bounds == first["A_iCCA_or_bound_counts"]
    assert round(percent(a, n)) == cite["hbsn_iCCA_effectiveness_pct"]
    print("FIGHT-202 iCCA composition (%):", fmt(percent(a, n)), "iCCA ORR bound (%):", [fmt(percent(j, a)) for j in bounds])
    sols = [integer_candidates(o["interim_n"], p) for p in o["one_decimal_print"]]
    assert sols == [[k] for k in o["implicit_interim_counts"]]
    assert all(not integer_candidates(o["full_n"], p) for p in o["one_decimal_print"])
    assert sum(o["implicit_interim_counts"]) == o["interim_n"]
    assert sum(o["full_counts"]) == o["full_n"]
    assert [round(percent(x, o["full_n"])) for x in o["full_counts"]] == o["formal_table_whole_percent"]
    print("FOENIX prior-treatment interim counts:", sols, "N=103 one-decimal candidates: [[], [], []]")
    print("FOENIX primary baseline (%):", [fmt(percent(k, o["full_n"])) for k in o["full_counts"]])
    r_ge6 = percent(o["dor_ge6_count"], o["responders"])
    all_ge6 = percent(o["dor_ge6_count"], o["full_n"])
    assert round(r_ge6) == o["label_print_ge6_responders_pct"]
    print("FOENIX ≥6m, responder vs all treated (%):", fmt(r_ge6), fmt(all_ge6), "difference:", fmt(r_ge6 - all_ge6))
    print("Futibatinib phase-I any/grade3/grade4 TEAE vs attributed (%):", [fmt(percent(k, s["n"])) for k in s["teae"]], [fmt(percent(k, s["n"])) for k in s["related"]])
    assert s["cn_grade4_labeled_related"] == s["teae"][2] == 9 * s["related"][2]
    assert s["cn_all_grade_labeled_related"] == s["teae"][0]
    assert s["cn_separately_attributed_grade4"] == s["related"][2]
    raw = [percent(k, h["n_responders"]) for k in h["printed_counts"]]
    km = [Fraction(str(x)) for x in h["tga_km_percent"]]
    assert km == [Fraction(str(x)) for x in h["printed_percent"]]
    assert [k - r for r, k in zip(raw, km)] == [1, 0]
    print("Sponsor count ratio (%):", [fmt(z) for z in raw], "vs published survival estimates (%):", [fmt(z) for z in km])
    assert b["part1"] + b["part2_treated"] == b["registry_total"] == 34
    assert b["part2_efficacy_n"] == b["part2_treated"] - 1 == 30
    assert b["formal_global_id"] == d["trials"]["fight202"] != b["global_id_in_sponsor_2023"]
    for label, k, n in (
        ("FIGHT-202 first ORR", first["A_or"], first["A"]),
        ("FIGHT-202 update ORR", update["A_or"], update["A"]),
        ("FOENIX-CCA2 ORR", o["responders"], o["full_n"]),
        ("CIBI first ORR", b["part2_earlier_responses"], b["part2_efficacy_n"]),
        ("CIBI follow-up ORR", b["part2_later_responses"], b["part2_efficacy_n"]),
    ):
        print(label, fmt(percent(k, n)), [fmt(z) for z in clopper_pearson(k, n)])
    print("PASS")

if __name__ == "__main__":
    d = json.load(sys.stdin) if "--stdin" in sys.argv else json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    main(d)
