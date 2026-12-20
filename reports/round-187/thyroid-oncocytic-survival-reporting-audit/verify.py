#!/usr/bin/env python3
"""R187: deterministic replay of published thyroid-oncocytic cohort aggregates."""
from fractions import Fraction as F
from math import comb, erfc, floor, sqrt
import json
import sys

def rnd(x, places=9):
    return round(float(x), places)

def envelope(numer, denom, half_unit=F("0.05")):
    a, b = F(numer), F(denom)
    return [rnd(100 * (a - half_unit) / (b + half_unit)),
            rnd(100 * (a + half_unit) / (b - half_unit))]

def count_test(a, b, c, d):
    r, other, e, ne, n = a+b, c+d, a+c, b+d, a+b+c+d
    denom = r * other * e * ne
    det = abs(a*d-b*c)
    xp = F(n*det**2, denom)
    xy = n*max(F(0), det-F(n,2))**2/denom
    def mass(x):
        return F(comb(e, x)*comb(ne, r-x),comb(n, r))
    p_obs = mass(a)
    exact = sum(mass(x) for x in range(max(0,r-ne),min(r,e)+1) if mass(x)<=p_obs)
    return {"crude_or":rnd(F(a*d,b*c)), "pearson_chisq":rnd(xp),
            "pearson_p":rnd(erfc(sqrt(float(xp)/2))),
            "yates_chisq":rnd(xy), "yates_p":rnd(erfc(sqrt(float(xy)/2))),
            "fisher_probability_order_p":rnd(exact)}

def wald_center(lo, hi):
    return rnd(sqrt(lo*hi))

def ceil_half_up(x):
    return floor(x + F(1,2))

def tabulate_conditional(values):
    return [[ceil_half_up(F(1000 * values[t],values[s])) for s in range(t+1)]
            for t in range(len(values))]

# Official BMC text references and Cox/CSS aggregate values.
body = {"overall":"a","sex":"b","age":"c","seer_stage":"d",
        "lymph_nodes":"e","T_stage":"f","surgery_status":"g","RAI_status":"h"}
legend = {"overall":"a","age":"b","seer_stage":"c","lymph_nodes":"d",
          "T_stage":"e","surgery_status":"f"}
shared_shift = {k: ord(body[k])-ord(legend[k]) for k in legend}
assert set(shared_shift.values()) == {0,1}
main_cohort = 2101
stage_counts = [1740,245,89,27]
known_stage = sum(stage_counts[:3])
assert sum(stage_counts)==main_cohort and known_stage==2074
seer_distant_M0, seer_distant_M1 = 30,59
assert seer_distant_M0+seer_distant_M1==89
hr = [61.625,3.772,31.568]
adjusted = [46.219,27.108,78.804]
gap_at_print_precision = F(str(hr[0]))-F("0.0005")-(F(str(hr[2]))+F("0.0005"))
assert gap_at_print_precision>0 and adjusted[1]<=adjusted[0]<=adjusted[2]

# Whole-cohort Table 3 (2023), source values S(t) printed to tenths of a percentage point.
baseline = [1000,991,985,979,974,968,961,955,952,946,942,939,933,929,929,921,896]
forecast = tabulate_conditional(baseline)
# Row-level sums from the rendered original, excluding the diagonal, for an offline aggregate check.
printed_row_sums = [0,991,1979,2961,3941,4911,5869,6825,7799,8744,9702,10669,11594,12541,13541,14414,14995]
derived_row_sums = [sum(row[:-1]) for row in forecast]
assert derived_row_sums == printed_row_sums
assert forecast[10][5]==973 and forecast[15][10]==978
distant_from_results = envelope("36.1","56.9")
distant_if_discussion_total = envelope("36.5","56.9")
assert distant_from_results[1] < 63.85 < 63.95 < distant_if_discussion_total[0]

# Domestic 102-person original: published case and exposure totals.
bmi_test = count_test(16,6,37,43)
assert format(bmi_test["yates_p"],".3f")=="0.050"

obj = {
 "Peking_Union_2020": {
  "body_panel":body,"caption_panel":legend,"known_panel_shift_body_minus_caption":shared_shift,
  "cox_age_45_adjusted_body_HR_L_U":[3.595,1.415,9.131],
  "cox_age_45_adjusted_table_HR_L_U":[4.204,1.695,10.432],
  "cox_age_45_body_CI_geometric_center":wald_center(1.415,9.131),
  "cox_age_45_table_CI_geometric_center":wald_center(1.695,10.432),
  "cox_distant_unadjusted_HR_L_U":hr,"minimum_HR_minus_upper_end_accounting_for_print_precision":rnd(gap_at_print_precision),
  "cox_distant_adjusted_HR_L_U":adjusted,
  "cox_distant_adjusted_CI_geometric_center":wald_center(27.108,78.804),
  "SEER_stage_local_regional_distant_unspecified":stage_counts,"SEER_known_stage_groups_total":known_stage,
  "SEER_distant_M0_M1": [seer_distant_M0,seer_distant_M1],
  "SEER_distant_M0_percent":rnd(F(100*seer_distant_M0,89)),
 },
 "Shenyang_2023": {
  "whole_cohort_non_diagonal_cells":sum(range(len(forecast))),
  "whole_cohort_row_sums_in_tenths_of_a_percentage_point":derived_row_sums,
  "whole_cohort_5_more_after_5_from_Table_3":forecast[10][5]/10,
  "whole_cohort_5_more_after_5_from_rounded_baseline_percent":rnd(100*F(942,968)),
  "distant_actuarial_5_year_percent_results":56.9,
  "distant_actuarial_10_year_percent_results":36.1,
  "distant_actuarial_10_year_percent_discussion":36.5,
  "distant_conditional_5_more_after_5_percent_discussion":63.9,
  "distant_ratio_if_same_KM_results_rounding_percent":distant_from_results,
  "distant_ratio_if_alternative_10yr_discussion_rounding_percent":distant_if_discussion_total,
 },
 "Peking_U_Third_Hospital_2024": {
  "cancer_exposed_and_remaining":[16,6],"adenoma_exposed_and_remaining":[37,43],
  "unadjusted_replay":bmi_test,"adjusted_OR_CI_P":[3.170,1.126,9.955,.035],
  "sensitivity_OR_CI_P":[2.878,.922,10.228,.080],
 }
}
if sys.argv[1:] == ["--check-grid"]:
    # Accept a locally transcribed JSON array of the *aggregate* published Table 3 rows,
    # with i+1 percentages in row i, as read starting at the x=0 column.
    official = json.load(sys.stdin)
    assert [len(row) for row in official] == list(range(1, 18))
    seen = [[int(F(str(value))*10) for value in row] for row in official]
    errors = sum(seen[t][s] != forecast[t][s] for t in range(17) for s in range(t))
    diagonal_errors = sum(seen[t][t] != 1000 for t in range(17))
    print(json.dumps({"non_diagonal_cells": 136, "non_diagonal_errors": errors,
                      "diagonal_cells": 17, "diagonal_errors": diagonal_errors}, sort_keys=True))
else:
    print(json.dumps(obj, ensure_ascii=False, indent=2, sort_keys=True))
