#!/usr/bin/env python3
"""NORPACT-1 clinical aggregate checks, standard library only."""
import json
from math import comb, erfc, sqrt
from pathlib import Path


def candidates(n, target10):
    return [x for x in range(n + 1)
            if (2 * target10 - 1) * n <= 2000 * x < (2 * target10 + 1) * n]


def pearson(x, n, y, m):
    p = (x+y)/(n+m)
    z = (x/n-y/m)/sqrt(p*(1-p)*(1/n+1/m))
    return erfc(abs(z)/sqrt(2))


def fisher(x, n, y, m):
    s = x+y
    mass = [comb(n,k)*comb(m,s-k) for k in range(max(0,s-m),min(n,s)+1)]
    threshold = comb(n,x)*comb(m,y)
    return sum(q for q in mass if q <= threshold)/sum(mass)


def main():
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    d = e["arm_counts"]
    assert sum(d["itt"]) == 140
    assert [n-x for n,x in zip(d["itt"], d["pp_excluded"])] == d["pp"]
    stages = e["adjuvant_start"]
    assert [candidates(n,p) for n,p in zip(d["itt"], stages["early_itt_tenths_pct"])] == [[51],[47]]
    assert [candidates(n,p) for n,p in zip(stages["resected_pdac_den"], stages["early_resected_tenths_pct"])] == [[51],[44]]
    assert d["itt"] == [77,63]
    assert [n for n in stages["resected_pdac_den"]] == [59,49]
    assert stages["late_resected_num"] == [51,44]
    assert e["chinese_2023"]["printed_p_adjuvant"] == stages["early_resected_p"] != stages["early_itt_p"]
    assert e["hio_2024"]["printed_p"] == e["asco2023"]["p_triplet"] != e["lancet2024"]["p_triplet"]
    print("Randomized / PP:", d["itt"], d["pp"])
    print("Early adjuvant ITT 51/77 vs 47/63:",
          f"{100*51/77:.6f}%, {100*47/63:.6f}%; uncorrected Pearson p={pearson(51,77,47,63):.9f}")
    print("Early resected PDAC 51/59 vs 44/49:",
          f"{100*51/59:.6f}%, {100*44/49:.6f}%; uncorrected Pearson p={pearson(51,59,44,49):.9f}")
    x,y = d["resections"]
    n,m = d["itt"]
    fp,pp = fisher(x,n,y,m),pearson(x,n,y,m)
    assert f"{fp:.3f}" == e["asco2023"]["p_triplet"][2]
    assert f"{pp:.2f}" == e["lancet2024"]["p_triplet"][2]
    print(f"Resection same 2x2: two-sided Fisher={fp:.9f}; uncorrected Pearson={pp:.9f}")
    print("PASS")


if __name__ == "__main__":
    main()
