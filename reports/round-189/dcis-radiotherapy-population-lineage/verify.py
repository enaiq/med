#!/usr/bin/env python3
"""Recalculate the public aggregate crosschecks. No clinical records are used."""

from decimal import Decimal as D
import json
from pathlib import Path


def main():
    d = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
    e, u, b, o = [d[k] for k in ("ebctcg", "uk_anz", "b17", "eortc")]

    assert sum(e["allocated_rt_no_rt"]) == e["cn21_published_n"] == 3729
    eb_first = [sum(v) for v in e["reported_10yr_same_side_in_situ_invasive_by_arm"]]
    assert eb_first == e["reported_10yr_same_side_totals"] == [192, 422]
    rt, ctrl = map(D, e["all_same_side_10yr_percent_rt_no_rt"])
    arr = ctrl - rt
    assert arr == D("15.2")
    crude = [(D(i) * 100 / n).quantize(D(".0001")) for i,n in zip(eb_first,e["allocated_rt_no_rt"])]

    u_n = sum(u["rt_randomized_arms_rt_no_rt"])
    assert u_n == u["received_endocrine"] + u["did_not_receive_endocrine"] == u["cn18_rt_set"] == 1030
    assert u["total_randomized"] > u["total_overall_analysis"] > u_n
    u_cnt = [sum(z) for z in zip(u["without_endocrine_ipsilateral_counts"],u["with_endocrine_ipsilateral_counts"])]
    assert u_cnt == u["full_cohort_ipsilateral_counts"] == [40,105]
    pct = (D(u["received_endocrine"]) * 100 / u_n).quantize(D(".0001"))

    b_later = sum(b["later_report_no_rt_rt"])
    assert b_later == b["cn18_published_population"] == 813 and b["randomized_2001"] == 818

    o_n = sum(o["randomized_no_rt_rt"])
    conv = [str(D(100)-D(x)) for x in o["source_2006_10yr_any_local_recurrence_free"]]
    assert o_n == 1010 and conv == o["cn18_10yr_any_local_recurrence_no_rt_rt"]
    o_any = [D(100)-D(x) for x in o["source_2013_15yr_any_local_recurrence_free"]]
    o_inv = [D(100)-D(x) for x in o["source_2013_15yr_invasive_local_recurrence_free"]]

    print(json.dumps({
        "EBCTCG":{
            "aggregate_n":sum(e["allocated_rt_no_rt"]),
            "allocated_rt_and_control":e["allocated_rt_no_rt"],
            "ten_year_same_side_event_counts":eb_first,
            "crude_percent_from_these_counts":list(map(str,crude)),
            "published_ten_year_absolute_difference_pp":str(arr)
        },
        "UK_ANZ":{
            "rt_randomized_comparison_n":u_n,
            "also_received_endocrine_n":u["received_endocrine"],
            "also_received_endocrine_percent":str(pct),
            "events_from_subgroups_by_arm":u_cnt,
            "total_randomized_and_overall_evaluable":[u["total_randomized"],u["total_overall_analysis"]]
        },
        "B17":{
            "earlier_randomized_and_later_analysis_n":[b["randomized_2001"],b_later],
            "difference_between_reported_totals":b["randomized_2001"]-b_later,
            "printed_cn18_and_2011_median_followup_months":[b["cn18_reported_median_months"],b["later_median_months"]]
        },
        "EORTC10853":{
            "randomized":o_n,
            "ten_year_local_recurrence_complement_percent":conv,
            "fifteen_year_any_local_recurrence_complement_percent":list(map(str,o_any)),
            "fifteen_year_invasive_local_recurrence_complement_percent":list(map(str,o_inv))
        }
    }, indent=2))


if __name__ == "__main__":
    main()
