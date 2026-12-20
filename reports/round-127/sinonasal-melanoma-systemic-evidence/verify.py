#!/usr/bin/env python3
"""Reproduce arithmetic on published public trial aggregates, Python 3 stdlib."""
import json
from decimal import Decimal, ROUND_HALF_UP
from math import erfc, exp, log, sqrt
from pathlib import Path


def pct(x, n, decimals=1):
    factor = Decimal(1).scaleb(-decimals)
    return (Decimal(100) * Decimal(x) / Decimal(n)).quantize(factor, rounding=ROUND_HALF_UP)


def candidates(n, printed, decimals=1):
    return [x for x in range(n+1) if pct(x, n, decimals) == Decimal(str(printed))]


def row_pct(xs, n, decimals=1):
    return [float(pct(x, n, decimals)) for x in xs]


def main(e):
    c = e["checkmate066"]
    n = c["randomised_n"]
    assert sum(n) == 418
    assert c["review_table_total"] - sum(n) == 100
    assert c["original_randomised_arms"][0] != c["consensus_printed_arms"][0]
    assert [float(pct(x, d)) for x, d in zip(c["responses_3y"], n)] == [42.9, 14.4]
    assert [float(pct(x, d)) for x, d in zip(c["safety_grade34_trae_counts_3y"], c["as_treated_n"])] == [15.0,17.6]
    print("CheckMate 066 n:", n, "Table-2 total:", c["review_table_total"],
          "corrected 3y OS printed estimates:", c["os_3y_km_pct"], c["os_median_3y_mo"])

    r = e["relativity"]
    groups = r["histology_counts"]
    full = [sum(v[i] for v in groups.values()) for i in (0,1)]
    assert r["n_randomised"] == full == [355,359]
    assert sum(full) == r["review_table_n"] == 714
    assert r["review_table_subtypes_as_printed"] == {k:groups[k][0] for k in ("acral","mucosal")}
    assert [sum(groups[k]) for k in ("acral","mucosal")] == [82,51]
    assert groups["mucosal"] == r["mucosal_exploratory"]["n"]
    assert r["consensus_pfs_median"] == [round(x,1) for x in r["pfs_median_primary"]]
    assert r["mucosal_exploratory"]["pfs_medians"] != r["pfs_median_primary"]
    print("RELATIVITY-047 histology totals and mucosal percent:",
          [sum(groups[k]) for k in ("acral","mucosal")], str(pct(51,714,2)))
    print("PFS medians: all / mucosal",r["pfs_median_primary"],r["mucosal_exploratory"]["pfs_medians"])
    mum = r["mucosal_exploratory"]["pfs_hr_unstratified"]
    non = r["nonacral_exploratory"]["pfs_hr_unstratified"]
    # Separate, disjoint subgroups and approximate log-Wald standard errors.
    def log_se(v):
        return (log(v[2]) - log(v[1])) / 3.92
    delta = log(mum[0]/non[0])
    se = sqrt(log_se(mum)**2 + log_se(non)**2)
    ends = [exp(delta-1.96*se), exp(delta+1.96*se)]
    assert ends[0] < 1 < ends[1]
    print(f"Descriptive HR ratio {exp(delta):.6f}, 95% approximation {ends[0]:.6f}–{ends[1]:.6f}, "
          f"unadjusted interaction P~{erfc(abs(delta/se)/sqrt(2)):.6f}")
    os = r["OS_confirmatory"]
    assert os["p"] > os["max_p_announced"]
    assert all(r[k]["hr_ci"][2]<1 for k in ("OS_later_3_year","OS_later_5_year"))
    print("Prespecified OS P / threshold",os["p"],os["max_p_announced"],"; later intervals descriptive")

    a = e["atezo_bev"]
    assert a["n_unresectable"] + a["n_metastatic"] == a["n_itt"]
    assert float(pct(a["n_metastatic"], a["n_itt"])) == a["consensus_printed_n_percent"]
    assert sum(a["orr_n_cr_pr"])==18
    assert float(pct(sum(a["orr_n_cr_pr"]),a["n_response_evaluable"])) == a["orr_pct"]
    assert not candidates(a["n_metastatic"], a["orr_pct"])
    old_pct = row_pct([a["early_allcaus_ae_count"], a["early_grade34_ae_count"]], a["n_stage_early_itt"])
    assert old_pct == a["early_printed_pct"] == a["consensus_printed_trae_percent"]
    assert row_pct(a["final_attributed_trae_counts"], a["n_itt"]) == a["final_printed_pct"]
    assert all(not candidates(a["n_itt"], rate) for rate in old_pct)
    print("Atezolizumab+bevacizumab numerator/denominator:",a["n_metastatic"],"/",a["n_itt"],
          "ORR 18/40;", "early unqualified AE",old_pct,"final treatment-related AE",a["final_printed_pct"])

    x=e["cpb"]
    assert sum(x["n_randomised"]) == 114
    assert x["consensus_pfs_as_printed"] == x["early_pfs_medians"][::-1]
    assert x["consensus_os_as_printed"] == x["final_os_medians"]
    assert x["consensus_os_as_printed"] != x["early_os_medians"]
    assert x["consensus_pfs_as_printed"] != x["final_pfs_medians"][::-1]
    for series in ("early_pfs_medians","early_os_medians","final_pfs_medians","final_os_medians"):
        assert x[series][0] > x[series][1]
    print("CPB/CP: early PFS and OS",x["early_pfs_medians"],x["early_os_medians"],
          "paper PFS and OS",x["final_pfs_medians"],x["final_os_medians"])
    t=e["toripalimab_axitinib"]
    assert [float(pct(t[k],t["n_chemonai_mucosal"])) for k in ("orr_n","dcr_n")] == t["figures_as_printed"][:2]
    assert float(pct(t["trae_grade_ge3_n_all"],t["n_all"])) == t["figures_as_printed"][2]
    assert not candidates(t["n_chemonai_mucosal"],t["figures_as_printed"][2])
    assert t["dor_median_mo_first"] is None and t["dor_median_mo_2020"] == 13.7
    assert t["dor_median_mo_2022"] == 13.4 and t["dor_2022_ci"][0] < t["dor_median_mo_2022"] < t["dor_2022_ci"][1]
    print("Toripalimab/axitinib: efficacy 14/29 and 25/29; safety 13/33; DOR 13.7 vs 13.4")
    print("OK")


if __name__ == "__main__":
    main(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
