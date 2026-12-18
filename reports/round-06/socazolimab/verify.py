#!/usr/bin/env python3
"""Recalculate public aggregate checks for the first-line ES-SCLC audit."""
import json
from math import erfc, exp, log, pi, sqrt
from pathlib import Path
from statistics import NormalDist

FILE = Path(__file__).with_name("evidence.json")
A = json.loads(FILE.read_text(encoding="utf-8"))


def odds_ratio(t, c):
    y1, n1 = t
    y0, n0 = c
    return (y1 * (n0-y0)) / ((n1-y1)*y0)


def one_decimal_counts(n, displayed):
    return [i for i in range(n+1) if round(100*i/n, 1) == displayed]


def sf(x):
    return 0.5 * erfc(x/sqrt(2))


def pdf(x):
    return exp(-x*x/2)/sqrt(2*pi)


def ldm_obf(first_spend_frac, first_final_corr_sq, alpha=.025):
    """Nominal two-look efficacy thresholds using canonical normal Z."""
    normal = NormalDist()
    first_alpha = 2*sf(normal.inv_cdf(1-alpha/2)/sqrt(first_spend_frac))
    z1 = normal.inv_cdf(1-first_alpha)
    rho = sqrt(first_final_corr_sq)
    sigma = sqrt(1-first_final_corr_sq)
    start, n = -12.0, 6000
    h = (z1-start)/n
    x = [start+h*i for i in range(n+1)]
    # Stop at look 1, or reach look 2 and cross its boundary:
    # P(Z1>z1) + integral[-inf,z1] phi(x) P(Z2>z2 | Z1=x) dx.
    weight = [(1 if i in (0,n) else 4 if i%2 else 2)*pdf(xi)
              for i, xi in enumerate(x)]
    def crossing(z2):
        return first_alpha + h/3*sum(w*sf((z2-rho*xi)/sigma)
                                      for w,xi in zip(weight,x))
    lo, hi = 1, 4
    for _ in range(40):
        mid = (lo+hi)/2
        if crossing(mid) > alpha:
            lo = mid
        else:
            hi = mid
    return [first_alpha, sf((lo+hi)/2)]


def raw_exit_bracket(months, at_risk):
    # The middle two ordered event-or-censoring times are in the interval.
    n = at_risk[0]
    assert n % 2 == 0
    for i, (a,b) in enumerate(zip(at_risk, at_risk[1:])):
        if a > n/2 and b < n/2:
            return [months[i], months[i+1]]
    raise ValueError("No strict bracket")


def main():
    p = A["populations"]
    f = p["full_analysis_as_assigned_at_least_one_dose"]
    move = p["wrong_active_dose_in_placebo_patient_shift_for_safety"]
    assert [r-z for r,z in zip(p["randomized"],p["never_dosed_by_assignment"])] == f
    assert [f[0]+move,f[1]-move] == p["safety_as_treated"]
    assert [sum(v) for v in zip(p["final_OS_deaths"],p["final_alive"],p["final_lost"])] == f
    e = A["efficacy"]
    assert 2*e["final_OS_logrank_one_sided"] == e["conference_and_final_common"]["OS_logrank_two_sided"]
    hr, lower_hr, upper_hr = e["final_OS_cox_hr_CI"]
    se = (log(upper_hr)-log(lower_hr))/(2*NormalDist().inv_cdf(.975))
    print(f"Cox-CI Wald proxy, not stratified log-rank: one-sided {sf(abs(log(hr)/se)):.8f}")
    b = [raw_exit_bracket(e["risk_months"],r) for r in e["OS_risk_figure_2a"]]
    assert all(lo<=x<=hi for (lo,hi),x in zip(b,e["followup_results_label_median_months"]))
    print("Raw event-or-censor time median brackets, months:",b)
    gap = [round(a-b, 2) for a,b in zip(e["followup_figure_2_reverse_KM_label_median_months"],e["followup_results_label_median_months"])]
    assert gap == [6.61, 9.05]
    print("Published follow-up label differences, months:",gap)
    m = A["monitoring"]
    plan = ldm_obf(m["planned_interim_information_fraction"],
                   m["planned_interim_information_fraction"], m["alpha_one_sided"])
    actual = ldm_obf(m["interim_deaths"]/m["planned_final_deaths"],
                     m["interim_deaths"]/m["final_deaths"], m["alpha_one_sided"])
    assert sum(p["final_OS_deaths"]) == m["final_deaths"]
    assert [round(x,4) for x in plan] == m["reported_planned_nominal_p"]
    assert [round(x,4) for x in actual] == m["reported_actual_nominal_p"]
    assert m["observed_one_sided_p"][0] > actual[0] and m["observed_one_sided_p"][1] < actual[1]
    print("OBF reconstructed planned:", ", ".join(f"{x:.8f}" for x in plan))
    print("OBF reconstructed actual :", ", ".join(f"{x:.8f}" for x in actual))
    s = A["safety"]
    a = s["network_selected_comparators"][0]
    nt = a["network_count"]
    w = []
    for (_,n),v in zip(nt,a["broader_TEAE_rounded_percent"]):
        q = one_decimal_counts(n, v)
        assert len(q)==1
        w.append([q[0],n])
    assert w == a["broader_TEAE_counts_from_rounding"]
    print(f"ASTRUM-005 TRAE OR={odds_ratio(*nt):.6f}; all-cause TEAE OR={odds_ratio(*w):.6f}, counts={w}")
    detail = s["case_grade3_trae_original"]
    conflated = s["case_grade3_ae_network_table"]
    x,orig,meta = detail[1][0], detail[1][1], conflated[1][1]
    assert detail[0] == conflated[0] and x == conflated[1][0]
    print(f"Socazolimab control rates: {100*x/orig:.6f}% original; {100*x/meta:.6f}% NMA; gap {100*(x/orig-x/meta):.6f} pp")
    print(f"Socazolimab source OR={odds_ratio(*detail):.6f}; NMA-table OR={odds_ratio(*conflated):.6f}")
    assert abs(odds_ratio(*detail)-1.309615)<1e-6 and abs(odds_ratio(*conflated)-1.331442)<1e-6


if __name__ == "__main__":
    main()
