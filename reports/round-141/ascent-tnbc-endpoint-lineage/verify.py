"""Offline reproduction of published aggregate fields; Python 3 standard library."""
from decimal import Decimal
import json
from math import comb, erfc, log, sqrt
from pathlib import Path
import sys


def exact95(k, n):
    def tail(p, lo, hi):
        return sum(comb(n, i) * p**i * (1.0 - p)**(n - i)
                   for i in range(lo, hi + 1))

    def solve(f, increasing):
        lo, hi = 0.0, 1.0
        for _ in range(60):
            mid = (lo + hi) / 2
            if (f(mid) < .025) == increasing:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2

    lower = solve(lambda p: tail(p, k, n), True) if k else 0.0
    upper = solve(lambda p: tail(p, 0, k), False) if k < n else 1.0
    return lower, upper


def pm(k, n):
    return 100.0 * k / n


def main(d):
    a = d["ascent_final"]
    pfs, os = (a["endpoints"][x] for x in ("PFS", "OS"))
    pfs_complement = 100 * (1 - Decimal(str(pfs["hr"])))
    os_complement = 100 * (1 - Decimal(str(os["hr"])))
    assert (pfs_complement, os_complement) == (59, 49)
    assert a["domestic"]["number"] == os["hr"]
    assert a["domestic"]["ci95"] == os["ci95"]
    assert a["domestic"]["claimed_decrease_pct"] == os_complement
    assert a["domestic"]["endpoint_description"] == "疾病" + pfs["event"] + "风险"
    print(f"ASCENT final ITT: PFS HR complements {pfs_complement:.0f}%; OS {os_complement:.0f}%.")

    rows = a["trop2_post_hoc"]["rows"]
    assayed_by_arm = [sum(r["n"][i] for r in rows) for i in (0, 1)]
    assayed, itt = sum(assayed_by_arm), sum(a["itt_n"])
    excl = [r["q"] for r in rows if r["ci95"][1] < 1]
    q1 = rows[0]
    low, high = q1["ci95"]
    lowest_rounded_upper = (Decimal(str(high)) - Decimal(".0005"))
    two_sided_p = erfc(abs(log(q1["hr"])) / (log(high / low) / 3.92) / sqrt(2))
    assert (assayed_by_arm, assayed, itt) == ([168, 150], 318, 529)
    assert (excl, lowest_rounded_upper) == (["Q2", "Q3", "Q4"], Decimal("1.0025"))
    assert .05 < two_sided_p < .055
    print(f"Trop-2 post hoc: {assayed}/{itt} = {pm(assayed, itt):.3f}%; "
          f"95% CI fully below unity: {','.join(excl)}; "
          f"Q1 rounded minimum upper {lowest_rounded_upper}; Wald proxy P={two_sided_p:.6f}.")

    ang = d["ang1005"]
    a_n, i, c = (ang[x] for x in ("patients_evaluable", "investigator", "independent_radiology"))
    response = i["cr"] + i["pr"]
    benefit = response + i["sd"]
    assert (i["pd"] + benefit, response, benefit, c["responses"], c["benefit"]) == (13, 1, 6, 1, 8)
    response_ci = tuple(pm(x, 1) for x in exact95(response, a_n))
    benefit_ci = tuple(pm(x, 1) for x in exact95(benefit, a_n))
    assert round(pm(response, a_n)) == i["printed_orr_pct"]
    assert round(pm(benefit, a_n)) == i["printed_cbr_pct"] == ang["domestic_labeled_response_pct"]
    assert round(pm(c["benefit"], a_n)) == c["printed_cbr_pct"]
    assert round(pm(c["responses"], a_n)) == c["printed_orr_pct"]
    print(f"ANG1005 TNBC investigator: iORR {response}/{a_n} = {pm(response, a_n):.4f}% "
          f"(exact CI {response_ci[0]:.3f}–{response_ci[1]:.3f}%); "
          f"iCBR {benefit}/{a_n} = {pm(benefit, a_n):.4f}% "
          f"(exact CI {benefit_ci[0]:.3f}–{benefit_ci[1]:.3f}%); "
          f"independent iORR {c['responses']}/{a_n}, iCBR {c['benefit']}/{a_n}.")

    deb = d["debbrah"]
    h, a_pos = deb["low"], deb["cited_positive"]["active"]
    c2 = h["untreated_c2"]
    c4 = h["post_local_progression_c4"]
    pooled = h["pooled_active"]
    assert [x + y for x, y in zip(c2, c4)] == pooled == [5, 12]
    assert sum((h["er_or_pr_positive"], h["er_and_pr_negative"])) == pooled[1]
    print("DEBBRAH: HER2-low cohorts 2, 4 and combined: "
          + ", ".join(f"{x}/{y} = {pm(x,y):.4f}%" for x, y in (c2, c4, pooled))
          + f"; cited HER2-positive active cohort {a_pos[0]}/{a_pos[1]} = {pm(*a_pos):.4f}%.")

    studies = d["agency_design"]["studies"]
    assert [k for k,v in studies.items() if v["randomized_concurrent_chemotherapy_comparator"]] == ["ASCENT"]
    s = studies["EVER-132-001"]
    n, e = s["n"], s["irc"]
    responses = e["cr"] + e["pr"]
    elo, ehi = [pm(x, 1) for x in exact95(responses, n)]
    assert round(elo, 2) == e["ci95_pct"][0] and round(ehi, 2) == e["ci95_pct"][1]
    assert elo > s["ci_lower_benchmark_pct"]
    print(f"EVER-132-001: IRC response {responses}/{n} = {pm(responses,n):.4f}%; "
          f"exact CI {elo:.4f}–{ehi:.4f}%.")
    print("PASS: publicly reported aggregate endpoints and denominators.")


if __name__ == "__main__":
    arg = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("evidence.json")
    with arg.open(encoding="utf-8") as f:
        main(json.load(f))
