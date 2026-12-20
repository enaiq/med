#!/usr/bin/env python3
"""Audit published aggregate safety counts, attribution labels, and efficacy denominators."""
from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path
import sys

path = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).with_name("evidence.json")
d = json.loads(path.read_text(encoding="utf-8"))

def show(k, n, digits=1):
    assert 0 <= k <= n and n > 0
    x = Decimal(k) * 100 / Decimal(n)
    return str(x.quantize(Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP))

m = d["published_meta"]
t = d["original_china"]
s = t["safety_set"]
g = d["original_global"]
n = s["n"]
assert s["ret_fusion_nsclc"] + s["ret_mutant_mtc"] + s["ret_fusion_thyroid_other"] == n == 77
sums_equal_counts = 0
wrong_even_whole = 0
for row in s["rows"]:
    name = row["term"]
    assert sum(row["all"]) == row["all_total"]
    assert all(a >= b for a, b in zip(row["all"][-2:], row["related_g3_g4"]))
    k = sum(row["all"][-2:])
    related = sum(row["related_g3_g4"])
    printed = m["safety"]["grade_3_or_4_china"][name]
    sums_equal_counts += int(printed) == k
    wrong_even_whole += printed != show(k, n, 0)
    print(f"{name}: Heliyon {printed}% vs {k}/{n}={show(k,n,2)}%; TRAE {related}/{n}={show(related,n,2)}%")
assert (sums_equal_counts, wrong_even_whole) == (5,4)
print(f"Five-row controls: {sums_equal_counts}/5 numbers equal counts; {wrong_even_whole}/5 differ from whole-percent rounding.")
hy = next(row for row in s["rows"] if row["term"] == "hypertension")
assert s["narrative_trae_hypertension_pct"] == show(sum(hy["all"][-2:]),n) == "19.5"
assert show(sum(hy["related_g3_g4"]),n) == "15.6"
assert show(g["grade_3_4_hypertension_all"],g["thyroid_safety_n"],0) == m["safety"]["grade_3_or_4_global"]["hypertension"]
assert [show(g["grade5_all"],g["thyroid_safety_n"],2), show(s["grade_5_teae"],n,2)] == ["3.09","1.30"]
assert [g["grade5_related"], s["grade_5_trae"]] == [0,0]
assert m["safety"]["grade_5_pct"] == {"global":"3", "china":"0"}
print("Grade 5 all-attribution global/China: 3.09%/1.30%; related 0/0.")

c = m["china_naive_efficacy"]
orig = t["mtc_efficacy"]["pas"]["naive"]
assert c["confirmed_cr"] + c["pr"] + c["stable"] + c["progression"] + c["not_evaluable"] == c["n"]
assert c["confirmed_cr"] == orig["confirmed_cr"] == m["figure2a_cr_count"]["events"] == 1
assert c["n"] == orig["n"] == m["figure2a_cr_count"]["n"] == 17
assert c["cr_pct_printed"] == "2.1"
assert show(c["confirmed_cr"],c["n"]) == c["ne_pct_printed"] == "5.9"
assert show(c["pr"],c["n"]) == c["pr_pct_printed"]
assert show(c["stable"],c["n"]) == c["stable_pct_printed"]
print(f"LIBRETTO-321 naive CR: 1/17={show(1,17,4)}%; Heliyon Table 3 2.1%; its same-row 1/17 NE rounds to 5.9%.")

cs = d["nhsa_quote_values"]
for key, expected in [("pas",cs["mtc_321_assessment_summary_naive_pretr_orr_pct"]),
                      ("all_mtc",cs["mtc_321_trial_type6_naive_pretr_orr_pct"])]:
    cohort = t["mtc_efficacy"][key]
    assert cohort["naive"]["responders"] + cohort["pretreated"]["responders"] == cohort["responders"]
    assert cohort["naive"]["n"] + cohort["pretreated"]["n"] == cohort["n"]
    rates = [show(cohort[i]["responders"],cohort[i]["n"]) for i in ["naive","pretreated"]]
    assert rates == expected
    print(f"LIBRETTO-321 {key}: {cohort['responders']}/{cohort['n']}={show(cohort['responders'],cohort['n'])}%; naive/pretreated {rates}.")
assert sum(x["n"] for x in g["mtc_early"].values()) + g["ret_fusion_thyroid_other"] == g["thyroid_safety_n"]
ra = d["randomized_531"]
assert ra["selpercatinib"]["n"] + ra["comparator"]["n"] == 291
assert [show(ra[group]["orr_count"],ra[group]["n"]) for group in ["selpercatinib","comparator"]] == cs["mtc_531_trial_type8_orr_pct"]
assert ra["early_os"]["hr"] == cs["mtc_531_trial_type8_os_hr"]
assert ra["selpercatinib"]["pfs12_pct"] != ra["selpercatinib"]["tffs12_pct"]
print("LIBRETTO-531 ORR: 134/193=69.4% / 38/98=38.8%; early OS HR .37, final label .34.")
