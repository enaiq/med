#!/usr/bin/env python3
"""Offline checks from published aggregate values only."""
import json
from decimal import Decimal as D, ROUND_HALF_UP
from math import erfc, log, sqrt
from pathlib import Path
from statistics import NormalDist

Z95 = NormalDist().inv_cdf(0.975)


def log_wald_p(row):
    point, lo, hi = map(float, row[:3])
    se = log(hi / lo) / (2 * Z95)
    return erfc(abs(log(point)) / (sqrt(2) * se))


def one_decimal(num, den):
    return (100 * D(num) / D(den)).quantize(D("0.1"), rounding=ROUND_HALF_UP)


def check(e):
    m = e["maic"]
    a, b, t = m["table2_ratio"]
    f = m["published_prose_ratio"]
    a0, b0 = D(a[0]), D(b[0])
    eps = D("0.005")
    lo, hi = (a0-eps)/(b0+eps), (a0+eps)/(b0-eps)
    r = a0/b0
    assert D(t[0])-eps <= r < D(t[0])+eps
    assert hi < D(f[0])-eps
    assert D(t[1]) < 1 < D(t[2]) and D(f[1]) > 1
    assert f[3] == t[3]
    print(f"RMST ratio point {r:.9f}; rounded input range {lo:.9f} to {hi:.9f}")
    print(f"RMST conditional log-Wald P table/text: {log_wald_p(t):.8f}, {log_wald_p(f):.8f}")
    d1,d2,d3 = [D(row[0]) for row in m["table2_difference"]]
    assert d1-d2 == d3
    h1,h2,h3 = [D(row[0]) for row in m["table2_HR"]]
    assert h3-eps <= h1/h2 < h3+eps
    print(f"Positive controls: RMST difference {d1-d2}; HR quotient {h1/h2:.9f}")

    fields = list(m["covariate_printed_percentages"].items())
    paired = [(key, [D(v) for v in vals]) for key, vals in fields]
    assert all(v[1] == v[4] and v[3] == v[5] for _,v in paired)
    distinct = [key for key,v in paired if v[1] != v[3]]
    assert len(distinct) == 6 and len(paired) == 7
    n1,n2 = m["RAINBOW_Asia_n"]
    s = dict(paired)["male"]
    male_pooled = (n1*s[4]+n2*s[5])/(n1+n2)
    print(f"Armwise matches {len(paired)}/{len(paired)}; distinct target marginals {len(distinct)}; pooled male {male_pooled:.6f}%")

    rct = e["randomized"]
    assert [sum(rct[k]["n"]) for k in ("RAINBOW","RAINBOW_Asia","FRUTIGA")] == [665,440,703]
    assert rct["RAINBOW"]["main"] == ["OS"]
    ra = rct["RAINBOW_Asia"]
    q = ra["bridging_published_rule"]
    assert D(ra["OS"]["HR_CI_P"][0]) < D(q["OS_stratified_HR_strict_upper"])
    assert D(ra["PFS"]["HR_CI_P"][3]) < D(q["PFS_nominal_p_strict_upper"])
    assert D(ra["OS"]["HR_CI_P"][3]) > D("0.05")
    print("RAINBOW-Asia: both bridging conditions attained; separately published OS P=.7426 and 95% CI crosses 1")

    dg = e["destiny_gastric"]
    ds1 = dg["DG01"]
    d = sum(ds1["treated_by_arm"])
    j,k = [D(ds1["country_percent"][name]) for name in ("Japan","South_Korea")]
    ints = [x for x in range(d+1) if one_decimal(x,d)==j and one_decimal(d-x,d)==k]
    assert ints == [149]
    ys = dg["cn_text_OS_pair"]
    assert ys["medians"] == ds1["final"]["median_OS"]
    assert ys["HR"] == ds1["initial"]["HR_CI"][0]
    assert ds1["initial"]["median_OS"] != ys["medians"]
    assert ds1["final"]["HR_CI"][0] != ys["HR"]
    print(f"Gastric01: {ints[0]} / {d-ints[0]} from rounded country shares; mixed cross-time pair verified")
    dg2 = dg["DG02"]
    print(f'Gastric02: {100*D(dg2["Asian_race_n"])/dg2["treated"]:.6f}% Asian classification; cORR {one_decimal(dg2["initial"]["confirmed_response"],dg2["treated"])}% then {one_decimal(dg2["updated"]["confirmed_response"],dg2["treated"])}%')


if __name__ == "__main__":
    check(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
