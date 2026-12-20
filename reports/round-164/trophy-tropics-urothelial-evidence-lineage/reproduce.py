#!/usr/bin/env python3
"""Offline check of public clinical aggregate displays and cohort labels."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from math import comb
from pathlib import Path
import json
import sys


def percent(k, n):
    return Fraction(100 * k, n)


def rounded(value, model):
    return str((Decimal(value.numerator) / Decimal(value.denominator)).quantize(
        Decimal(model), rounding=ROUND_HALF_UP))


def tail(n, k, p):
    return sum(comb(n, j) * p**j * (1-p)**(n-j) for j in range(k, n+1))


def invert_tail(n, k, target):
    left, right = 0.0, 1.0
    for _ in range(90):
        mid = (left + right) / 2
        if tail(n, k, mid) < target:
            left = mid
        else:
            right = mid
    return (left + right) / 2


def clopper(k, n):
    return [100 * (invert_tail(n, k, .025) if k else 0),
            100 * (invert_tail(n, k + 1, .975) if k < n else 1)]


def endpoints(r):
    return r["PFS"][1:] + r["OS"][1:]


def main(e):
    p2 = e["phase2"]
    p3 = e["phase3"]
    d = e["domestic"]
    early, first, update, c2, c3 = (p2[k] for k in ("C1_2020", "C1_2021", "C1_2024", "C2", "C3"))
    pharm = d["pharmacy"]
    reported = endpoints(pharm["medians"])
    matches = [sum(a == b for a, b in zip(reported, endpoints(r))) for r in (early, first, update, c3)]
    assert matches == [2,2,4,0]
    assert pharm["medians"]["PFS"][0] == "5.5" and update["PFS"][0] == "5.4"
    assert pharm["medians"]["OS"][0] == update["OS"][0] == first["OS"][0] == "10.9"
    assert c3["PFS"][0] == "5.3" and c3["OS"][0] == "12.7"
    print("Pharmacy interval-endpoint matches of 4 (C1 early, C1 2021, C1 2024, C3):", matches)

    cc = d["consensus_1_3"]
    assert cc["OS_months"] == early["OS"][0] != first["OS"][0] == update["OS"][0]
    assert cc["DOR_months"] == first["DOR_months"] != early["DOR_months"]
    assert cc["PFS_months"] == first["PFS"][0] == early["PFS"][0]
    assert cc["any_TRAE"] == [first["TRAE_any_n"],first["n"]]
    assert rounded(percent(*cc["any_TRAE"]),"94.7") == "94.7"
    assert [d["consensus_C2"][x] for x in ("ORR_pct","PFS_months","OS_months")] == [c2["ORR_pct"],c2["PFS"][0],c2["OS"][0]]
    print("Consensus mixture: DOR 7.2 (2021), OS 10.5 (2020), any TRAE 107/113")
    conditional_gap = first["reported_discontinued"] + first["reported_continuing_at_cutoff"] - first["n"]
    assert conditional_gap == 6
    print("C1 same-cutoff-disjoint-state conditional excess:", conditional_gap)

    k, n_text = c3["central_reduction_text"]
    k2, n_cap = c3["central_reduction_caption"]
    assert n_text == c3["caption_intro_n"] == c3["n_treated"] - 2 and k == k2 == 28
    rr = [rounded(percent(k,n),"72") for n in (n_text,n_cap)]
    assert rr == ["72","74"]
    candidates = [n for n in range(k,c3["n_treated"]+1) if rounded(percent(k,n),"72") == "72"]
    assert candidates == [39]
    print("C3 source (main text, caption):",
          f"{float(percent(k,n_text)):.6f}%", f"{float(percent(k,n_cap)):.6f}%",
          "as printed/whole-% recomputation", c3["shared_printed_pct"], rr)
    assert rounded(percent(*first["central_target_reduction"]),"77") == "77"
    assert rounded(percent(c3["ORR_events"],c3["n_treated"]),"41") == d["newmed_C3"]["ORR_pct"] == c3["ORR_pct"]
    for name,q,n in [("C1 paper",first,first["n"]),("C3 paper",c3,c3["n_treated"])]:
        ci = clopper(q["ORR_events"],n)
        assert [f"{a:.1f}" for a in ci] == q["ORR_CI"]
        print(name,"ORR exact 95% CI", *[f"{a:.6f}" for a in ci])
    reg = e["regulation"]
    assert reg["FDA_n"] == first["prior_CPI"]
    fc = [m for m in range(reg["FDA_n"]+1) if rounded(percent(m,reg["FDA_n"]),"27.7") == reg["FDA_ORR_pct"]]
    assert fc == reg["FDA_ORR_event_candidates_at_published_precision"]
    assert [f"{a:.1f}" for a in clopper(fc[0],reg["FDA_n"])] == reg["FDA_ORR_CI"]
    print("FDA: 27.7% of 112 conditional integer count", fc)

    assert p3["lay_reported_as_received"] == p3["randomized"] and sum(p3["randomized"]) == 711
    gap = [a-b for a,b in zip(p3["randomized"],p3["safety"])]
    assert gap == [6,19]
    print("Phase III allocation vs treated difference",gap,"total",sum(gap))
    orrs = [percent(i,n) for i,n in zip(p3["ORR_events_BICR"],p3["randomized"])]
    assert [rounded(v,"23") for v in orrs] == p3["ORR_disp_pct"]
    print("Phase III ITT ORR (pp)",*[f"{float(a):.6f}" for a in orrs],f"RD {float(orrs[0]-orrs[1]):.6f}")
    ae = p3["safety_by_axis"]
    for r, vals in ae.items():
        print(r,*[f"{float(percent(k,n)):.6f}%" for k,n in zip(vals,p3["safety"])])
    assert [a-b for a,b in zip(ae["grade5_TEAE"],ae["related_leading_to_death"])] == [10,2]
    assert reg["FDA_accelerated_date"] < reg["supplement_filed"] < reg["sponsor_announced"] < reg["FDA_letter_effective"] == reg["FDA_notice_withdrawn"]
    print("OK: public aggregates and date ordering")


if __name__ == "__main__":
    raw = sys.stdin.read() if sys.argv[1:] == ["--stdin"] else Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")
    main(json.loads(raw))
