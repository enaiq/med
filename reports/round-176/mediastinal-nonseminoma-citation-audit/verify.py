#!/usr/bin/env python3
"""Small, deterministic checks using only published aggregate numbers."""
from decimal import Decimal, ROUND_HALF_UP, ROUND_DOWN
from fractions import Fraction as F
import json
from math import exp, log, sqrt
from statistics import NormalDist


def rounded(x, n, mode=ROUND_HALF_UP):
    return float((Decimal(100)*Decimal(x)/Decimal(n)).quantize(Decimal(".1"), rounding=mode))


def display_window(percent):
    d = Decimal(percent)
    precision = max(0, -d.as_tuple().exponent)
    ppm = F(percent)/100
    delta = F(1,200*10**precision)
    return ppm-delta, ppm+delta


def pct(x):
    return round(100 * float(x), 9)


def at_display(s, target):
    lo,hi=display_window(target)
    return lo<=s<hi


def all_small_km_values(n):
    # State space uses anonymous event/censor counts, never participant data.
    states = {F(1)}
    results = {F(1)}
    for r in range(n,0,-1):
        states |= {s*F(r-1,r) for s in states}
        results |= states
    return results


def run():
    gap_os=F("89.5")-F("77.2")
    gap_pfs=F("89")-F("66.7")
    gap_more_os=display_window("89.5")[0]-display_window("77.2")[1]
    gap_more_pfs=display_window("89")[0]-display_window("66.7")[1]

    sr0=[pct(F(n-1,n)) for n in (23,22)]
    min_n=next(r for r in range(2,80) if at_display(F(r-1,r),"95.8"))
    assert min_n==24
    assert all(not at_display(F(r-1,r),"95.8") for r in range(2,24))
    pfs_candidates=[r for r in range(2,24) if at_display(F(r-1,r),"95.2")]
    assert pfs_candidates==[21] and F(23-2,23)<display_window("95.2")[0]
    risk=pfs_candidates[0]
    s=F(risk-1,risk)
    greenwood_sum=1/(risk*(risk-1))
    se=float(s)*sqrt(greenwood_sum)
    z=NormalDist().inv_cdf(.975)
    h=-log(s)
    lwald=float(s)-z*se
    lloglog=exp(-h*exp(z*sqrt(greenwood_sum)/h))

    responses=[14,51,4,2]
    rate_targets=["19.2","69.9","5.5","2.7"]
    common=[n for n in range(sum(responses),82)
            if all(at_display(F(x,n),t) for x,t in zip(responses,rate_targets))]
    assert common==[73]
    markers=[48,33,36]
    joint_count_47=sum(at_display(s,"47.6") for s in all_small_km_values(7))
    joint_count_88=sum(at_display(s,"88.9") for s in all_small_km_values(10))
    assert joint_count_47>0 and joint_count_88>0
    return {
      "two_year_nonseminoma_reported_point_upper_gaps_pp": {
        "OS_exact_printed": float(gap_os), "OS_minor_rounding_allowance_minimum":pct(gap_more_os),
        "PFS_exact_printed":float(gap_pfs), "PFS_whole_percent_minimum":pct(gap_more_pfs),
      },
      "seminoma_fixed_baseline_checks": {
        "OS_first_event_maximum_percent_for_n23_and_n22":sr0,
        "OS_first_compatible_start_minimum":min_n,
        "OS_23_over_24_example_percent":pct(F(23,24)),
        "PFS_unique_single_event_risk_count":pfs_candidates,
        "PFS_point_percent_given_risk_count":pct(s),
        "PFS_greenwood_standard_error_pp":pct(se),
        "PFS_95_percent_linear_lower":pct(lwald),
        "PFS_95_percent_log_log_lower":pct(lloglog),
      },
      "first_line_response_rate_denominator": {
        "published_counts":responses,"shared_denominators":common,
        "round_nearest_tenth_given_71":[rounded(x,71) for x in responses],
        "round_nearest_tenth_given_73":[rounded(x,73) for x in responses],
      },
      "reported_marker_denominator_sensitivity": {
        "rounded_nearest_at_58":[rounded(x,58) for x in markers],
        "rounded_nearest_at_81":[rounded(x,81) for x in markers],
        "truncated_at_81":[rounded(x,81,ROUND_DOWN) for x in markers],
      },
      "Tongren_Empirical_KM_compatibility": {
        "n7_47_6_compatible_values":joint_count_47,
        "n10_88_9_compatible_values":joint_count_88,
      },
    }


if __name__ == "__main__":
    print(json.dumps(run(), sort_keys=True, indent=2, ensure_ascii=False))
