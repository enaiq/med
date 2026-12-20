#!/usr/bin/env python3
"""Offline checks of published arm-level aggregates (Python standard library only)."""
import json
import math
import sys
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from pathlib import Path


def qfraction(value, digits=1):
    return (Decimal(value.numerator) / Decimal(value.denominator)).quantize(
        Decimal(10) ** -digits, rounding=ROUND_HALF_UP
    )


def fmt_pct(k, n, digits=1):
    return qfraction(Fraction(k * 100, n), digits)


def candidates(printed, n, digits=1):
    target = Decimal(str(printed))
    return [k for k in range(n + 1) if fmt_pct(k, n, digits) == target]


def cutoff(f, target, increasing=True):
    low, high = 0.0, 1.0
    for _ in range(90):
        mid = (low + high) / 2
        if (f(mid) < target) == increasing:
            low = mid
        else:
            high = mid
    return (low + high) / 2


def cp95(k, n):
    def mass(p, i):
        return math.comb(n, i) * (p ** i) * ((1 - p) ** (n - i))
    lo = cutoff(lambda p: sum(mass(p,i) for i in range(k,n+1)), .025) if k else 0
    hi = cutoff(lambda p: sum(mass(p,i) for i in range(k+1)), .025, False) if k<n else 1
    return tuple(round(100 * x, 2) for x in (lo, hi))


def check_pct(printed, nums, dens):
    return [fmt_pct(k, n) == Decimal(str(p)) for p,k,n in zip(printed,nums,dens)]


def main(data):
    g, c, br = data["global"], data["chinese"], data["brazilian_guideline"]
    total = sum(g["n_randomized"])
    china = sum(c["n_randomized"])
    assert total == data["registry_n"] == 238 and china == 40
    assert sum(g["control_component_randomized"].values()) == g["n_randomized"][1]
    prior = [a-b for a,b in zip(g["prior_bcl2_inhibitor"],g["bcl2i_other_than_venetoclax"])]
    assert prior == [60,60]
    assert all(check_pct(g["explicit_prior_venetoclax_percent"],prior,g["n_randomized"]))
    treated, cprior = sum(prior), sum(c["prior_venetoclax"])
    assert cprior == 2
    overlap = c["n_from_global"]
    assert overlap + c["n_from_extension"] == china
    union, rest = total + china - overlap, total - overlap
    assert union == 254 and rest == 214
    lo_dropped = max(0,cprior-c["n_from_extension"])
    hi_dropped = min(overlap,cprior)
    lo_k, hi_k = treated-hi_dropped, treated-lo_dropped
    assert (lo_k,hi_k) == (118,120)
    print("Prior venetoclax by randomized arm:",prior,"/",g["n_randomized"])
    print("Global prior venetoclax / any BCL2 inhibitor:",
          str(fmt_pct(treated,total,2)),str(fmt_pct(sum(g["prior_bcl2_inhibitor"]),total,2)))
    print("China prior venetoclax:",str(fmt_pct(cprior,china)))
    print("Membership union / overlap %:",union,str(fmt_pct(overlap,china)))
    print("Conditional global complement, range %:",
          fmt_pct(lo_k,rest,2),fmt_pct(hi_k,rest,2))

    gp = g["pfs"]
    origin = [(k,v["date"]) for k,v in gp.items()
              if v["HR"] == c["discussion_global_pfs_HR"]
              and v["CI95"] == c["discussion_global_pfs_CI95"]]
    assert origin == [("primary_total","2023-08-29")]
    print("Global printed HR/CI fingerprint:",origin,
          "updated prior stratum",gp["updated_prior_venetoclax"])

    dens = c["n_safety"]
    assert [a-b for a,b in zip(c["n_randomized"],dens)] == [0,6]
    rows = c["safety_rows"]
    assert all(all(check_pct(row["pct"],row["n"],dens)) for row in rows)
    duplicates = [r["n"] for r in rows if r["label"] == "Any related TEAE"
                  and r["footnote"] == "b"]
    assert duplicates == [[17,15],[7,13]]
    abs_n = [candidates(p,n) for p,n in zip(c["safety_abstract_grade_at_least_3_pct"],dens)]
    assert abs_n == [[7],[14]]
    d = Fraction(abs_n[1][0]-rows[2]["n"][1],dens[1])
    assert d == Fraction(1,15)
    print("Safety duplicate rows:",duplicates,"; abstract >=3 conditional counts",abs_n,
          "; BendaR difference pp",qfraction(100*d,2))

    changed = []
    for row in c["baseline_rounding_rows"]:
        shown = fmt_pct(row["case_count"],row["denominator"])
        if shown != Decimal(str(row["pct_print"])):
            changed.append((row["label"],row["pct_print"],str(shown)))
    assert [v for _,_,v in changed] == ["68.4","28.6","66.7"]
    print("Baseline decimal deviations:",changed)
    for name, item in c["orr_prl_or_better"].items():
        rebuilt = [candidates(p,n) for p,n in zip(item["pct"],c["n_randomized"])]
        assert all(len(k)==1 for k in rebuilt)
        results = [cp95(k[0],n) for k,n in zip(rebuilt,c["n_randomized"])]
        assert results == [tuple(v) for v in item["CP95_pct"]],(results,item)
        print(name,"ORR conditional counts / CP95:",rebuilt,results)

    x = g["crossover"]["n_crossed"]
    narrower, full = g["crossover"]["n_investigator_progression_control"], g["n_randomized"][1]
    assert fmt_pct(x,narrower,0) == Decimal(br["reported_crossover_pct"])
    assert br["reported_n_randomized"] - total == 100
    assert br["reported_median_pfs_months"] == gp["updated_total"]["median_months"]
    assert br["reported_pirtobrutinib_os18_pct"] == g["os_updated"]["km18_percent"][0]
    print("Guideline reported N / trial N:",br["reported_n_randomized"],total)
    print("Crossover grouped and all assigned:",
          fmt_pct(x,narrower,2),fmt_pct(x,full,2),
          "; difference pp",qfraction(Fraction(100*x,narrower)-Fraction(100*x,full),2))
    for basis in ("TEAE","treatment_related_AE"):
        assert all(check_pct(g["discontinuation"][basis+"_pct"],
                             g["discontinuation"][basis+"_n"],g["n_safety"]))
    print("Global treatment discontinuation: 4/4 published rates reconstructed.")


if __name__ == "__main__":
    inp = sys.stdin.read() if sys.argv[1:] == ["--stdin"] else Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")
    main(json.loads(inp))
