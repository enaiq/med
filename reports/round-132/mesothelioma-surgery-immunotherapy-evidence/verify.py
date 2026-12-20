#!/usr/bin/env python3
"""Offline checks of public aggregate statements; no event reconstruction."""
import json
from datetime import date
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path


def parsedate(s):
    return date.fromisoformat(s)


def show_percent(k, n):
    return (Decimal(100) * Decimal(k) / Decimal(n)).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)


def main(e):
    s = e["swog"]
    assert s["early_printed_grade_predicate"] == ">3"
    assert s["cjl_printed_grade_predicate"] == ">=3"
    assert show_percent(s["later_grade4or5_immune_related_n"], s["later_safety_n"]) == Decimal("3.6")
    assert show_percent(s["later_maintenance_n"], s["later_feasibility_n"]) == Decimal("60.0")
    assert show_percent(s["early_feasibility_target_n"], s["early_planned_n"]) == Decimal("75.0")
    print("S1619: immune 4–5 grade (%)", show_percent(s["later_grade4or5_immune_related_n"], s["later_safety_n"]),
          "| maintenance feasibility (%)", show_percent(s["later_maintenance_n"], s["later_feasibility_n"]))
    m = e["mars"]
    assert m["randomized_surgery_chemo"] + m["randomized_chemo"] == 335
    assert parsedate(m["cn_issue_date"]) > parsedate(m["rct_online"])
    assert round(m["median_os_months"][0] - m["median_os_months"][1], 1) == -5.5
    print("MARS 2 randomized", m["randomized_surgery_chemo"], "+", m["randomized_chemo"], "| RMST2y difference:", m["two_year_rmst_diff_months"])
    b = e["beat"]
    delta = (parsedate(b["original_cutoff"]) - parsedate(b["pku_cutoff"])).days
    assert delta == 235
    assert sum(b["os_events"]) == 295
    assert sum(b["pfs_events"]) == 374
    a, c = b["as_assigned_received_treatment"]
    x = b["bc_received_abc"]
    assert [a + x, c - x] == b["safety_as_treated"]
    assert b["pku_os_and_pfs_interaction_printed_p"] == b["os_hist_adjusted_interaction_p"]
    assert b["pku_os_and_pfs_interaction_printed_p"] != b["pfs_hist_interaction_p"]
    assert [i + j for i, j in zip(b["os_epi_group_n"], b["os_nonepi_group_n"])] == b["randomized"]
    assert show_percent(b["article_interim_events_observed"], b["final_planned_events"]) == Decimal("79.9")
    print("BEAT cutoff day difference:", delta, "| OS/PFS event totals:", sum(b["os_events"]), sum(b["pfs_events"]), "| treated safety:", b["safety_as_treated"])
    i = e["ind"]
    assert sum(i["phase2_reported"]) == 80 and sum(i["phase2_interim"]) == 61
    assert sum(i["phase2_reported"]) + sum(i["phase3_randomized"]) == i["registered_total"]
    assert [round(x, 1) for x in i["registry_os_two_decimal_medians"]] == i["os_medians"]
    assert i["registry_phase3_os_logrank_p"] == i["lancet_pfs_strat_logrank_p_two_sided"]
    assert i["registry_phase3_os_logrank_p"] != i["lancet_os_strat_logrank_p_two_sided"]
    assert Decimal(str(i["fda_os_p"])) * 2 == Decimal(str(i["lancet_os_strat_logrank_p_two_sided"]))
    assert Decimal(str(i["fda_pfs_p"])) * 2 != Decimal(str(i["lancet_pfs_strat_logrank_p_two_sided"]))
    assert sum(i["pfs_lancet_events"]) == 363 and sum(i["pfs_label_events"]) == 356
    assert sum(i["phase3_randomized"]) == i["epithelioid"]["n"] + i["non_epithelioid"]["n"]
    print("IND.227 registered phase II / III:", sum(i["phase2_reported"]), sum(i["phase3_randomized"]),
          "| registry OS p / article OS and PFS p:", i["registry_phase3_os_logrank_p"],
          i["lancet_os_strat_logrank_p_two_sided"], i["lancet_pfs_strat_logrank_p_two_sided"])


if __name__ == "__main__":
    main(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
