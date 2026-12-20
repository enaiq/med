#!/usr/bin/env python3
"""CheckMate 214: verify the published aggregate source ledger, offline."""
import json
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from math import comb
from pathlib import Path


def read_ledger():
    return json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))


def perc(k, n, places=1):
    return (Decimal(k) * 100 / Decimal(n)).quantize(
        Decimal(10) ** -places, rounding=ROUND_HALF_UP
    )


def as_pct(values, totals, places=1):
    return [float(perc(k, n, places)) for k, n in zip(values, totals)]


def fisher_two_sided_fixed(a, b, ma, mb):
    t = a + b
    weights = {
        x: comb(ma, x) * comb(mb, t - x)
        for x in range(max(0, t - mb), min(t, ma) + 1)
    }
    return Fraction(sum(v for v in weights.values() if v <= weights[a]), comb(ma + mb, t))


def audit(e):
    c, cn, five, eight, nine, caca, reg, risk = (
        e[k] for k in ("cohorts", "china_consensus", "five", "eight", "nine", "caca", "registry", "os_risk")
    )
    assert sum(c["itt"]) == c["screened"] - sum(c["not_randomized"]) == 1096
    assert tuple(c["itt"]) == tuple(a + b for a, b in zip(c["ip"], c["favorable"]))
    assert sum(c["ip"]) == 847
    assert sum(c["treated_ip"]) == 839
    assert sum(c["treated"]) == c["nhc_printed_ip"] == 1082
    assert tuple(a - b for a, b in zip(c["itt"], c["treated"])) == (3, 11)

    first_orr = [a + b for a, b in zip(c["orig_ip_cr"], c["orig_ip_pr"])]
    assert first_orr == [177, 112]
    assert as_pct(first_orr, c["ip"], 0) == c["orig_ip_orr_pct"]
    assert as_pct(first_orr, c["ip"], 1) == [41.6, 26.5]
    print("screened / ITT / primary-risk ITT / any-risk treated / primary-risk treated:",
          c["screened"], sum(c["itt"]), sum(c["ip"]), sum(c["treated"]), sum(c["treated_ip"]))
    print("initial IRRC I/P ORR (count, one decimal, integer):",
          first_orr, as_pct(first_orr, c["ip"]), as_pct(first_orr, c["ip"], 0))

    assert cn["os_medians_mo"] == five["ip_os_median_mo"]
    assert cn["os_5y_pct"] == five["ip_60mo_os_pct"]
    assert cn["orr_pct"] == five["ip_orr_pct"]
    assert cn["os_hr"] == five["itt_os_hr"][0] and cn["os_hr"] != five["ip_os_hr"][0]
    assert cn["pfs_printed_pct"] == five["ip_60mo_pfs_pct"][0] == five["ip_60mo_os_pct"][1]
    print("five-year HR in China consensus / original ITT / original I/P:",
          cn["os_hr"], five["itt_os_hr"], five["ip_os_hr"])
    print("five-year I/P KM OS and PFS (%):", five["ip_60mo_os_pct"], five["ip_60mo_pfs_pct"])

    keys = ["favorable_" + x for x in ("cr", "pr", "sd", "pd", "undetermined")]
    assert [sum(eight[k][i] for k in keys) for i in range(2)] == c["favorable"]
    assert [a + b for a, b in zip(eight["ip_cr"], eight["favorable_cr"])] == eight["itt_cr"]
    num_cr = eight["favorable_cr"]
    num_orr = [a + b for a, b in zip(num_cr, eight["favorable_pr"])]
    assert num_orr == [37, 64]
    assert as_pct(num_orr, c["favorable"]) == eight["favorable_orr_pct"]
    assert as_pct(num_cr, c["favorable"]) == eight["favorable_cr_pct"] == caca["progress_printed_cr_pct"]
    assert as_pct(num_cr, c["favorable"], 0) == caca["written_asco_table_cr_pct"]
    assert num_cr == nine["favorable_cr"] == caca["future_printed_cr_pct"] == caca["annual_expert_report_cr_pct"]
    assert as_pct(num_cr, c["favorable"]) == nine["favorable_cr_pct"]
    cr_rd_pp = 100 * (Fraction(num_cr[0], c["favorable"][0]) - Fraction(num_cr[1], c["favorable"][1]))
    caca_rd_pp = caca["future_printed_cr_pct"][0] - caca["future_printed_cr_pct"][1]
    assert round(float(cr_rd_pp), 2) == 6.35 and caca_rd_pp == 8
    print("eight-year CR:", list(zip(num_cr, c["favorable"])), as_pct(num_cr, c["favorable"]),
          f"observed crude percentage-point difference {float(cr_rd_pp):.6f}, printed future-chapter difference {caca_rd_pp}")
    print("eight-year ORR comparative direction:", num_orr, as_pct(num_orr, c["favorable"]))
    print("exploratory unstratified CR Fisher two-sided:",
          f"{float(fisher_two_sided_fixed(*num_cr, *c['favorable'])):.8f}")

    assert reg["pfs_result_n"] == c["ip"]
    assert reg["ip_pfs_timeFrame_t0"] != reg["ip_pfs_description_t0"]
    assert reg["published_sap_pfs_t0"] == reg["amended_plan_pfs_t0"] == reg["ip_pfs_description_t0"]
    assert reg["ip_os_timeFrame_t0"] == reg["ip_os_description_t0"] == "randomization"
    assert reg["allrisk_pfs_timeFrame_t0"] == reg["allrisk_pfs_description_t0"] == "randomization"
    assert round(reg["ip_pfs_p"], 2) == c["orig_ip_pfs_p_printed"]
    assert reg["ip_pfs_alpha"] < reg["ip_pfs_p"] < 0.05
    print("primary I/P PFS start date fields:", reg["ip_pfs_timeFrame_t0"], reg["ip_pfs_description_t0"],
          "P and assigned alpha:", reg["ip_pfs_p"], reg["ip_pfs_alpha"])

    assert len(risk["months"]) == len(risk["five"][0]) == len(risk["eight"][0]) == 11
    assert all(table[i][0] == c["itt"][i] for i in range(2) for table in (risk["five"], risk["eight"]))
    assert all(all(x >= y for x, y in zip(a, a[1:])) for table in (risk["five"], risk["eight"]) for a in table)
    delta = [[y - x for x, y in zip(a, b)] for a, b in zip(risk["five"], risk["eight"])]
    assert delta[0] == [0, 5, 4, 3, 3, 3, 3, 3, 4, 4, 11]
    assert delta[1] == [0, 7, 7, 9, 7, 7, 8, 6, 7, 7, 11]
    delta_med = [round(y - x, 1) for x, y in zip(five["itt_os_median_mo"], eight["itt_os_median_mo"])]
    assert delta_med == [-3.0, -0.6] and eight["itt_os_median_mo"] == nine["itt_os_median_mo"]
    print("8y minus 5y ITT OS numbers at risk:", delta)
    print("8y minus 5y ITT OS median (months):", delta_med)
    print("All cross-checks passed.")


if __name__ == "__main__":
    audit(read_ledger())
