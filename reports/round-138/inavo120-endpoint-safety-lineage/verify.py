#!/usr/bin/env python3
"""Offline consistency checks for published INAVO120 aggregate fields."""
import json
from fractions import Fraction
from pathlib import Path

D = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))


def pct(x, n):
    return Fraction(100 * x, n)


def cell(value):
    width = 1 / (2 * 10 ** len(value.partition(".")[2]))
    return Fraction(value) - Fraction(str(width)), Fraction(value) + Fraction(str(width))


def agrees(frac, value):
    low, high = cell(value)
    return low <= frac < high


def invert(denom, display):
    return [x for x in range(denom + 1) if agrees(pct(x, denom), display)]


def calc(pair, denominators, labels):
    assert all(agrees(pct(k, n), s) for k, n, s in zip(pair, denominators, labels))
    return [round(float(pct(k, n)), 6) for k, n in zip(pair, denominators)]


n = D["scope"]["randomized"]
tab = D["baseline_cda_table14"]
primary, secondary = tab["primary_resistance"], tab["secondary_resistance"]
assert [x + y for x, y in zip(primary, secondary)] == n
print(f"FAS {n}; primary={primary}, secondary={secondary}; primary percentage "
      f"{float(pct(sum(primary), sum(n))):.6f}.")

first = D["timepoints"]["primary"]
final = D["timepoints"]["final"]
cn = D["anti_tumor_pharmacy_feb"]
assert first["cutoff"] < final["cutoff"]
assert cn["pfs_medians"] == final["pfs_medians"] and cn["pfs_hr"] == final["pfs_hr"]
assert cn["pfs_p"] == first["p_primary_FDA_and_registry"] and final["pfs_status"].startswith("descriptive")
assert cn["os_medians"] == final["os_medians"] and float(cn["os_p"]) == float(final["os_p_asco"])
assert cn["orr_pct"] == final["orr_pct"]
assert float(final["os_p_asco"]) < final["os_alpha"]
print(f"Primary PFS {first['pfs_med']} HR/CI {first['pfs_hr']} and P{cn['pfs_p']};"
      f" later descriptive PFS {final['pfs_medians']} HR/CI {final['pfs_hr']}.")
print(f"Final OS {final['os_medians']} P={final['os_p_asco']} alpha={final['os_alpha']};"
      f" ORR percentages {calc(final['orr_count'], n, final['orr_pct'])}.")

hg = D["esmo420ro"]
a, b, c = hg["n"]
assert a + b == n[0] and c == n[1]
assert [sum(hg["orr_n"][:2]), hg["orr_n"][2]] == final["orr_count"]
calc(hg["orr_n"], hg["n"], hg["orr_pct"])
assert hg["os_hr_high"][2] < 1 < hg["os_hr_none"][2]
assert all(x[2] < 1 for x in [hg["pfs_hr_high"], hg["pfs_hr_none"]])
aug = D["anti_tumor_pharmacy_august"]
assert aug["pfs_after_placebo_bracket"] == hg["pfs_hr_high"]
assert aug["os_after_placebo_bracket"] == hg["os_hr_high"]
bmi = [invert(k, s) for k, s in zip((a, b), hg["b_m_i_ge25_pct"])]
assert bmi == [[55], [18]]
delta_bmi = pct(bmi[0][0], a) - pct(bmi[1][0], b)
treatment_months = hg["median_treatment_months"]
print(f"420RO subgroup {a}+{b} vs shared {c}; ORR counts {hg['orr_n']};"
      f" BMI >=25 {bmi}, difference {float(delta_bmi):.6f} pp;"
      f" median treatment difference {treatment_months[0]-treatment_months[1]:.1f} months.")
print("  OS HRs/CI by HG:",hg["os_hr_high"], hg["os_hr_none"])
calc(final["hyperglycemia_AE_any_n"], final["safety_n"], final["hyperglycemia_AE_any_pct"])
assert not agrees(pct(final["hyperglycemia_AE_any_n"][1], c), final["hyperglycemia_AE_any_pct"][1])

old_stop = [invert(k, s) for k, s in zip(first["safety_n"], first["any_drug_ae_stop_pct"])]
assert old_stop == [[11], [1]]
any_stop = calc(final["any_drug_ae_stop_n"], final["safety_n"], final["any_drug_ae_stop_pct"])
study_stop = calc(final["randomized_study_drug_ae_stop_n"], final["safety_n"], final["randomized_study_drug_ae_stop_pct"])
gap = final["any_drug_ae_stop_n"][0] - final["randomized_study_drug_ae_stop_n"][0]
assert gap == 3
g = D["china_guideline_open_republication"]
assert g["safety_pct"] == first["any_drug_ae_stop_pct"] == final["randomized_study_drug_ae_stop_pct"]
assert g["safety_pct"] != final["any_drug_ae_stop_pct"]
assert g["pfs_hr"] == final["pfs_hr"]
assert cell(f"{g['pfs_medians'][0]:.1f}")[1] < cell(f"{final['pfs_medians'][0]:.1f}")[0]
print(f"Treatment discontinuation: initial any drug counts {old_stop}; later any drug {any_stop};"
      f" later study drug {study_stop}; extra {gap} = {float(pct(gap, final['safety_n'][0])):.6f} pp.")
print("Late PFS value cited vs source:", g["pfs_medians"][0], final["pfs_medians"][0])
race, geo = D["registry_race_asian"]["counts"], D["asia_geographic_asco28"]["counts"]
assert sum(race) == 124 and sum(geo) == 120
print(f"Asian race {sum(race)}/{sum(n)} = {float(pct(sum(race),sum(n))):.6f}%;"
      f" recruited in Asia {sum(geo)}/{sum(n)} = {float(pct(sum(geo),sum(n))):.6f}%.")
