#!/usr/bin/env python3
"""Recompute published aggregate checks only; uses no external data or network."""
from decimal import Decimal as D, ROUND_HALF_UP
import json
from pathlib import Path


def rate(n, m, digits="0.1"):
    return (D(n) / D(m) * 100).quantize(D(digits), rounding=ROUND_HALF_UP)


def main():
    d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf8"))
    des, s = d["design"], d["safety"]
    recovered = list(map(sum, zip(*des["regions_by_arm"].values())))
    exp, ctl = des["randomised_n"]
    assert recovered == [exp, ctl] and exp + ctl == 274
    equal = (exp + ctl) // 2
    assert [equal] * 2 == [137, 137] and exp != ctl
    assert des["ratio"] == [2, 1] and des["compiled_ratio"] == [1, 1]
    assert des["stratified_by"][0] == des["compiled_stratified_by"][0]
    assert des["stratified_by"][1] != des["compiled_stratified_by"][1]
    print(f"ITT {exp}/{ctl} = {D(exp) / D(ctl):.3f}:1; equal allocation benchmark {equal}/{equal}; geography sums {recovered}")

    n, m = s["exposed_and_control_n"]
    x, y = s["crs_any"]
    a, b = s["any_treatment_n"]
    assert (m, b) == (88, 88) and n < a < exp and b < ctl
    assert list(map(sum, s["crs_grade_n"])) == [x, y]
    assert (rate(x,n), rate(y,m)) == (D("44.2"), D("0.0"))
    lo, hi = rate(x,a,"0.01"), rate(x+a-n,a,"0.01")
    assert lo == D("42.22") and hi == D("46.67")
    print(f"CRS {x}/{n} = {rate(x,n)}% vs {y}/{m} = {rate(y,m)}%; if enlarging exposure set, bounded trial-arm rate {lo}–{hi}%")
    assert rate(*s["separate_single_arm"]) == D("63.0")

    checks = d["additional_citations"]
    for key, expected, denom in [("bartlett", ("42.0","23.9"), "cohort_n"),
                                  ("budde", ("59.2","45.9"), "efficacy_evaluable_n")]:
        c = checks[key]
        pct = [rate(c[k], c[denom]) for k in ("orr_n", "cr_n")]
        assert pct == list(map(D, expected))
        if key == "budde":
            assert c["cn_reported_as_reaching_endpoint"] == c[denom] > c["orr_n"]
        print(f"{key} with n={c[denom]}: ORR {pct[0]}%, CR {pct[1]}%")

    p, u, f = d["snapshots"]
    assert p["cutoff"] < u["cutoff"] < f["cutoff"]
    assert p["os_events"] == 101 and D(p["os_logrank_p"]) < D(p["os_boundary"])
    assert D(p["os_logrank_p"]).quantize(D(".001"), rounding=ROUND_HALF_UP) == D(".011")
    assert D(u["os_logrank_p"]).quantize(D(".001"), rounding=ROUND_HALF_UP) == D(".006")
    assert [rate(k, n) for k,n in zip(p["cr_n"], [exp,ctl])] == [D("50.3"),D("22.0")]
    assert [rate(k, n) for k,n in zip(u["cr_n"], [exp,ctl])] == [D("58.5"),D("25.3")]
    assert u["median_pfs"] == f["median_pfs"]
    print("primary and later descriptive p display: .011 and .006; CR 50.3% / 22.0% then 58.5% / 25.3%")


if __name__ == "__main__":
    main()
