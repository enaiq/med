#!/usr/bin/env python3
"""Verify publicly printed grouped results. Python standard library; no network."""
import json
import math
import pathlib
import sys

Z = 1.959963984540054

def mean(y, w):
    return sum(a*b for a, b in zip(y, w)) / sum(w)

def row_stat(row, cc=True):
    _, a, n, b, m, *_ = row
    assert 0 <= a <= n and 0 <= b <= m
    d = a/n - b/m
    cells = (a, n-a, b, m-b)
    if cc and 0 in cells:
        a, n, b, m = a + 0.5, n + 1, b + 0.5, m + 1
    v = a*(n-a)/n**3 + b*(m-b)/m**3
    return d, v

def ci(d, se):
    return d - Z*se, d + Z*se

def reml_score(y, v, t):
    w = [1/(x+t) for x in v]
    mu = mean(y, w)
    # Derivative of the restricted log likelihood, up to factor 1/2.
    return (sum((a*(b-mu))**2 for a, b in zip(w, y))
            - sum(w) + sum(a*a for a in w)/sum(w))

def reml(y, v):
    lo, hi = 0.0, 0.15
    assert reml_score(y, v, lo) > 0 > reml_score(y, v, hi)
    for _ in range(80):
        middle = (lo+hi)/2
        if reml_score(y, v, middle) > 0:
            lo = middle
        else:
            hi = middle
    return (lo+hi)/2

def rounded(x, digits):
    return tuple(round(a, digits) for a in x)

def audit(version, info):
    rows = info["rows"]
    d, v = [list(x) for x in zip(*(row_stat(row) for row in rows))]
    row_match = [(round(x,2), *rounded(ci(x, math.sqrt(y)),2)) == tuple(r[5:8])
                 for r,x,y in zip(rows,d,v)]
    assert all(row_match)
    plain = [row_stat(row, False) for row in rows]
    plain_match = sum((round(x,2), *rounded(ci(x, math.sqrt(y)),2)) == tuple(r[5:8])
                      for r,(x,y) in zip(rows,plain))
    w0 = [1/x for x in v]
    mu0 = mean(d, w0)
    q = sum(a*(b-mu0)**2 for a,b in zip(w0,d))
    df = len(rows)-1
    if info["reference_model"] == "DL":
        tau2 = max(0, (q-df)/(sum(w0)-sum(x*x for x in w0)/sum(w0)))
    else:
        tau2 = reml(d, v)
        assert round(q,2) == info["q"]
        assert round(max(0, (q-df)/q)*100) == info["i2_pct"]
        assert round(tau2,4) == info["tau2"]
    w = [1/(x+tau2) for x in v]
    mu = mean(d,w)
    se = 1/math.sqrt(sum(w))
    pool = (mu, *ci(mu,se))
    assert rounded(pool,2) == tuple(info["printed_pooled"])
    share = [100*x/sum(w) for x in w]
    errors = [abs(a-r[8]) for r,a in zip(rows,share)]
    assert rounded(share,1) == tuple(r[8] for r in rows)
    slots = [sum(r[2] for r in rows), sum(r[4] for r in rows)]
    assert slots == info["printed_slots"]
    by_label = {r[0]:r for r in rows}
    nested = [by_label[x] for x in ("SF3B1","SF3B1alpha","SF3B1beta")]
    for n in (2,4):
        assert all(r[n] <= nested[0][n] for r in nested[1:])
    # With independent patient outcomes given membership, for the nested alpha
    # versus parent row, plug in the alpha rates. Weight and tau2 stay fixed.
    p, c = nested[1][1]/nested[1][2], nested[1][3]/nested[1][4]
    cov_pair = p*(1-p)/nested[0][2] + c*(1-c)/nested[0][4]
    wdict = dict(zip((r[0] for r in rows), (s/100 for s in share)))
    delta = 2*wdict["SF3B1"]*wdict["SF3B1alpha"]*cov_pair
    se_sensitivity = math.sqrt(se*se + delta)
    print(f"{version}: {len(rows)}/{len(rows)} rows and weights; zero-uncorrected rows {plain_match}/{len(rows)}; max weight difference {max(errors):.8f} pp")
    print(f"  Q={q:.10f}, tau^2={tau2:.12f}; RD={mu:.12f}, SE={se:.12f}, CI [{pool[1]:.12f}, {pool[2]:.12f}]")
    print("  slots", slots, "nested row counts", [r[2]+r[4] for r in nested],
          "nominal weight %", round(sum(r[8] for r in nested),1))
    print(f"  sensitivity adding alpha-parent pair only (conditional): SE={se_sensitivity:.8f}, CI {rounded(ci(mu,se_sensitivity),8)}")
    if version == "interim":
        n = info["included_composite"]
        bounds = [a-b for a,b in zip(slots,n)]
        assert bounds == [197,207]
        assert sum(bounds) == 404 and sum(slots)-info["baseline_data_total"] == 410
        a,m,b,k = info["sf3b1_prose"]
        p0 = a/m-b/k
        p1 = row_stat(by_label["SF3B1"])[0]
        assert rounded([p0,p1],2) == (0.39,0.40)
        print(f"  surplus >= {bounds}, total 404; restricted to 295: >=410; SF3B1 prose/figure RD: {p0:.8f}, {p1:.8f}")
    else:
        bounds = [a-b for a,b in zip(slots,info["mutation_tested"])]
        assert bounds == [266,258] and sum(bounds) == 524
        counts = info["printed_mutation_burden"]
        assert counts["exactly_one"]["total"] == sum(counts["exactly_one"]["arms"])
        assert counts["tested"] == counts["any"] + counts["zero"]
        expected_by_partition = counts["any"] - counts["exactly_one"]["total"]
        arm_sum = sum(counts["at_least_two"]["arms"])
        assert (expected_by_partition,arm_sum) == (196,126)
        assert expected_by_partition != counts["at_least_two"]["total"] != arm_sum
        s = info["printed_sex"]
        comp = s["control_n"]-s["female"][1]
        assert comp == s["male"][2]-s["male"][0] == 86
        assert round(100*comp/s["control_n"],1) == s["control_male_pct"]
        assert s["male"][1] == 96 and s["male"][1]+s["female"][1] == 181
        print(f"  surplus >= {bounds}, total >=524; >=2 row: printed 226, arm sum {arm_sum}, partition implies {expected_by_partition}")
        print(f"  control male: printed 96; complement and same-table total imply {comp}; printed male percentage {s['control_male_pct']}%")

if __name__ == "__main__":
    with (open(sys.argv[1], encoding="utf-8") if len(sys.argv)>1 else
          pathlib.Path(__file__).with_name("evidence.json").open(encoding="utf-8")) as f:
        data = json.load(f)
    for version, info in data["versions"].items():
        audit(version,info)
