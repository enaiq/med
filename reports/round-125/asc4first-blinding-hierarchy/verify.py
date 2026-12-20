#!/usr/bin/env python3
"""Offline checks on explicitly labelled public aggregates. Python 3 standard library."""
import json
from decimal import Decimal as D
from math import erfc, sqrt
from pathlib import Path


def rounded_pct(k, n, places=1):
    return round(100 * k / n, places)


def unique_integer_for_rounded_percent(n, pct):
    hits = [k for k in range(n + 1) if rounded_pct(k, n) == pct]
    assert len(hits) == 1, (n, pct, hits)
    return hits[0]


def add_arms(a, b):
    return [x + y for x, y in zip(a, b)]


def main(e):
    n = e["analysis_n"]
    w48 = e["on_visit_48"]
    w96 = e["on_visit_96"]
    assert n == [201, 204, 101, 102, 100, 102]
    assert sum(e["comparator_2g"].values()) == n[5]
    for v in [n, w48["mmr"], w48["mr4"], w48["mr45"], w96["mmr"],
              w96["mr4"], w96["mr45"], w96["by_96_mmr"]]:
        assert v[:2] == add_arms(v[2:4], v[4:6])
        assert all(0 <= x <= a for x, a in zip(v, n))

    for w in (w48, w96):
        assert all(c <= b <= a for a, b, c in zip(w["mmr"], w["mr4"], w["mr45"]))
        print(w["cutoff"], "MMR", [rounded_pct(k, a) for k, a in zip(w["mmr"], n)])
    assert [rounded_pct(k, a) for k, a in zip(w48["mmr"], n)] == [
        67.7, 49.0, 69.3, 40.2, 66.0, 57.8]
    assert [rounded_pct(k, a) for k, a in zip(w96["by_96_mmr"], n)][:2] == [81.1, 61.3]
    assert all(x >= y for x, y in zip(w96["by_96_mmr"], w96["mmr"]))
    assert w48["primary_confirmatory_indices"] == [0, 1]
    assert all(w48[key][2][1] < 0 < w48[key][2][2] for key in (
        "mmr_cmh_rd_ci_pp", "mr4_cmh_rd_ci_pp", "mr45_cmh_rd_ci_pp"))
    assert w96["mmr_reported_rd_ci_pp_Blood"][2][1] > 0
    print("2G adjusted week 48, pp:", *(w48[k][2] for k in (
        "mmr_cmh_rd_ci_pp", "mr4_cmh_rd_ci_pp", "mr45_cmh_rd_ci_pp")))
    print("2G adjusted week 96, pp:", w96["mmr_reported_rd_ci_pp_Blood"][2],
          "nominal one-sided P", w96["second_gen_mmr_cmh_nominal_p_one_sided"])

    retained = [unique_integer_for_rounded_percent(d, p) for d, p in
                zip(w48["mmr"][4:], w96["prior_2g_mmr_retained_pct"])]
    added = [unique_integer_for_rounded_percent(d, p) for d, p in
             zip(n[4:], w96["new_mmr_at_w96_pct_of_2g_fas"])]
    assert retained == [61, 50] and added == [11, 8]
    assert add_arms(retained, added) == w96["mmr"][4:]
    assert w96["safety_ae_TTDAE_2g_allasc_n"] == [200, 102]
    assert w96["safety_ae_TTDAE_2g_allasc_n"] != n[4:]
    print("2G MMR retention and additions:", retained, "+", added)

    # Independent binomial (unadjusted, normal approximation), not the trial CMH analysis.
    p = [k / d for k, d in zip(w48["mmr"][2:], n[2:])]
    contrast = p[0] - p[1] - (p[2] - p[3])
    se = sqrt(sum(q * (1 - q) / d for q, d in zip(p, n[2:])))
    z = contrast / se
    print("Crude week-48 difference between risk differences, pp:",
          f"{100*contrast:.5f}", f"[{100*(contrast-1.96*se):.5f}, {100*(contrast+1.96*se):.5f}]",
          f"nominal two-sided P {erfc(abs(z)/sqrt(2)):.8f}")
    assert abs(erfc(abs(z) / sqrt(2)) - 0.02803011788) < 1e-7

    ci = e["cumulative_first_48"]
    ok = [a <= p0 <= b for p0, (a, b) in zip(ci["points"], ci["table95"])]
    assert ok == [True, True, True, True, False, True]
    a, b = ci["narrative_2g_asc95"]
    assert a <= ci["points"][4] <= b
    print("CDA table interval versus narrative, %:", ci["points"][4],
          ci["table95"][4], ci["narrative_2g_asc95"])

    ea = e["east_asia"]
    assert add_arms(ea["n_asia"], ea["n_elsewhere"]) == n[:2]
    assert add_arms(ea["week48_asia"], ea["week48_elsewhere"]) == w48["mmr"][:2]
    assert add_arms(ea["week96_asia"], ea["week96_elsewhere"]) == w96["mmr"][:2]
    assert [rounded_pct(k, d) for k, d in zip(ea["week48_asia"], ea["n_asia"])] == ea["corporate_week48_pct"]
    print("Eastern Asian subgroup counts, w48/w96:", ea["week48_asia"], ea["week96_asia"])

    check = e["optional_cutoff_check"]
    s = {k: D(str(v)) for k, v in check["artificial_no_person_inputs"].items()}
    inputs = [s["male"], s["age"] / 100, (s["hb_g_per_litre"] / 100) ** -2,
              s["blasts_percent"], s["spleen_cm"], s["high_risk_aca"]]
    score = sum(D(c) * x for c, x in zip(check["coef"], inputs))
    boundary = D(check["exact_crossing_score"])
    assert score == boundary and score.quantize(D("0.0001")) == boundary
    assert score <= boundary and not score < boundary
    print("Synthetic risk-score threshold:", score, "matches source inclusive rule.")
    print("OK")


if __name__ == "__main__":
    main(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
