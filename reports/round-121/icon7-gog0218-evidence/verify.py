#!/usr/bin/env python3
"""Offline consistency checks for publicly reported aggregate values."""
import json
import math
from fractions import Fraction
from pathlib import Path


def pct(k, n):
    return 100 * k / n


def lohi_of_integer_rounding(p):
    return Fraction(2*p - 1, 200), Fraction(2*p + 1, 200)


def print_round(k, n):
    f = Fraction(100*k, n) + Fraction(1, 2)
    return f.numerator // f.denominator


def wald_ratio(row_a, row_b):
    a, lo_a, hi_a = row_a
    b, lo_b, hi_b = row_b
    z95 = 1.959963984540054
    se = math.hypot(math.log(hi_a/lo_a)/(2*z95), math.log(hi_b/lo_b)/(2*z95))
    delta = math.log(a/b)
    return math.exp(delta), math.exp(delta-z95*se), math.exp(delta+z95*se), math.erfc(abs(delta)/(se*math.sqrt(2)))


def main(e):
    i, k, c = e["icon7"], e["kelim"], e["china_bridge"]
    arm_sum = [a+b for a,b in zip(i["primary_2010_02_28_pfs_events"], i["added_since_primary_pfs_events"])]
    n, n_high = i["n_itt"], i["n_high_final"]
    assert arm_sum == i["final_table_all_pfs_events"] == [526,554]
    assert sum(arm_sum) == i["total_final_pfs_events"] == 1080
    assert sum(n) == 1528 and sum(n_high) == 502
    issued, checked = i["final_table_printed_all_pfs_percent"], [print_round(a,b) for a,b in zip(arm_sum,n)]
    assert issued == [74,73] and checked == [69,73]
    assert [print_round(a,b) for a,b in zip(i["final_table_high_pfs_events"],n_high)] == i["final_table_printed_high_pfs_percent"] == [90,90]
    low, high = lohi_of_integer_rounding(issued[0])
    compatible = [d for d in range(arm_sum[0], 20*n[0]) if low <= Fraction(arm_sum[0],d) < high]
    assert compatible == list(range(707,716))
    crude = [pct(a,b) for a,b in zip(arm_sum,n)]
    assert crude[1] > crude[0] and issued[1] < issued[0]
    print(f"ICON7 PFS counts={arm_sum}; percents={crude[0]:.6f}/{crude[1]:.6f}; printed delta={issued[1]-issued[0]:+d}; count delta={crude[1]-crude[0]:+.6f} pp; 74% denominator={compatible[0]}–{compatible[-1]}")
    print(f"ICON7 high risk: 2011 {pct(i['n_high_2011'],sum(n)):.6f}%; 2015 {pct(sum(n_high),sum(n)):.6f}%; previously noted high-risk death {pct(i['final_table_high_os_deaths'][1],n_high[1]):.6f}%")
    os = i["final_high_os"]
    med, rmst = os["median_mo"], os["rmst_to_60_mo"]
    assert k["gog_cited_icon_high_os_median_mo_in_introduction"] == rmst[::-1] != med[::-1]
    assert math.isclose(rmst[1]-rmst[0],os["rmst_difference_ci"][0])
    weeks = i["weeks_per_cycle"] * i["max_additional_maintenance_cycles"]
    assert weeks == 36
    print(f"ICON7 high-risk median delta={med[1]-med[0]:.1f} mo; RMST delta={rmst[1]-rmst[0]:.1f} mo; maintenance cycle length sum={weeks} weeks")
    assert k["frontier_written_favorable_high_os_hr"] == k["gog_favorable_all"]["os_hr_ci"][0] != k["gog_favorable_high"]["os_hr_ci"][0]
    assert k["assessable"]["icon_high_unfavorable"] + k["assessable"]["icon_high_favorable"] == k["assessable"]["icon_high_os"]
    ag, bg = k["gog_unfavorable_high"], k["gog_favorable_high"]
    for name, a, b in (("GOG",ag,bg),("ICON",k["icon_high_unfavorable"],k["icon_high_favorable"])):
        ratio, lower, upper, p = wald_ratio(a["os_hr_ci"],b["os_hr_ci"])
        assert lower < 1 < upper
        print(f"{name} approximate high-risk OS HR ratio (lower vs favorable KELIM): {ratio:.6f} [{lower:.6f},{upper:.6f}], P={p:.6f}")
    print(f"GOG high-risk median OS differences: lower KELIM {ag['os_median_mo'][0]-ag['os_median_mo'][1]:.1f} mo; favorable {bg['os_median_mo'][0]-bg['os_median_mo'][1]:.1f} mo")
    a,b = c["randomized"]
    m = c["published_safety_flow"]
    off, to_placebo, to_bev = m["withdrew_from_bevacizumab"],m["bevacizumab_assigned_classified_in_placebo_safety"],m["placebo_assigned_classified_in_bevacizumab_safety"]
    assert [a-off-to_placebo+to_bev,b+to_placebo-to_bev] == c["as_treated_safety"] == [49,50]
    ev = [pct(x,y) for x,y in zip(c["pfs_events"],c["randomized"])]
    tox = [pct(x,y) for x,y in zip(c["grade_3_4_treatment_related"],c["as_treated_safety"])]
    assert list(map(lambda z:round(z,1),ev)) == [41.2,77.6]
    assert list(map(lambda z:round(z,1),tox)) == [93.9,68.0]
    print(f"YO40268 ITT PFS event={ev[0]:.1f}/{ev[1]:.1f}%; as-treated grade 3–4 TRAE={tox[0]:.1f}/{tox[1]:.1f}%")


if __name__ == "__main__":
    main(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
