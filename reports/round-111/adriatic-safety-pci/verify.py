#!/usr/bin/env python3
"""Reproduce arithmetic using published ADRIATIC aggregate counts only."""
from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path

D = Decimal
E = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))


def pct(count, n, digits="0.1"):
    return str((100 * D(count) / D(n)).quantize(D(digits), rounding=ROUND_HALF_UP))


def per_arm(counts, denominators, digits="0.1"):
    return [pct(c, n, digits) for c, n in zip(counts, denominators)]


def diff(a, b):
    return [int(x) - int(y) for x, y in zip(a, b)]


f = E["flow"]
s = E["safety"]
i = f["first_interim_efficacy"]
sas = f["two_arm_safety"]
treated = f["treated_by_randomized_assignment_before_sas_classification"]
assert sum(i) + f["randomized_combination"] == f["randomized_total"] == 730
assert diff(i, f["did_not_receive_assigned_study_drug"]) == treated
assert diff(treated, f["additional_exclusion_from_two_arm_sas_due_to_tremelimumab"]) == sas

for label in ["max_ctcae_3_or_4", "a_e_outcome_of_death",
              "a_e_outcome_of_death_attributed_to_study_treatment",
              "any_s_a_e_including_a_e_outcome_of_death"]:
    row = s[label]
    assert per_arm(row["counts"], sas) == row["publication_pct"]
assert s["cn_sclc_label_gte3_from_print_p68"] == s["max_ctcae_3_or_4"]["publication_pct"]

m34 = s["max_ctcae_3_or_4"]["counts"]
fatal = s["a_e_outcome_of_death"]["counts"]
assert s["ema_table_45_max_3_4_excludes_grade_5"]
m35 = [x+y for x, y in zip(m34, fatal)]
derived = s["derived_max_ctcae_3_to_5"]
assert m35 == derived["counts"] and per_arm(m35, sas) == derived["pct"]
assert per_arm(fatal, sas, "0.01") == derived["added_percent_points_2dp"]
assert s["any_s_a_e_including_a_e_outcome_of_death"]["counts"][1] == m34[1]
assert 2*fatal[1] == s["placebo_same_size_sae_and_max3_4_sets_min_symmetric_difference"]
print("maximum 3/4:", s["max_ctcae_3_or_4"]["publication_pct"],
      "inclusive 3-5:", derived["pct"], "increment pp:", derived["added_percent_points_2dp"])

checks = E["rounding_checks"]["durvalumab_rows"]
for row in checks:
    k = row["counts_final"]
    assert pct(k, treated[0]) == row["earlier_reported_pct"]
    assert pct(k, sas[0]) == row["nejm_pct"]

for row in checks[:2]:
    k = row["counts_final"]
    compatible = [n for n in range(k, i[0]+1) if pct(k, n) == row["earlier_reported_pct"]]
    assert compatible == [263]
print("version fingerprint: 6 matched rows; 24.3 and 31.9 each imply 263 for fixed terminal counts")

p = E["pci"]
yes, no = [p["within_pci_strata"][k] for k in ("yes", "no")]
assert [x+y for x, y in zip(yes["n"], no["n"])] == i
assert p["pci_prior_to_randomization"]
assert yes["median_os_months"][0] is None
yes_pfs, no_pfs = [[D(x) for x in val["median_pfs_months"]] for val in (yes, no)]
within_drug = [str(a-b) for a, b in zip(yes_pfs, no_pfs)]
within_pci = [str(val[0]-val[1]) for val in (yes_pfs, no_pfs)]
assert within_drug == p["median_pfs_within_drug_association_diff_pci_yes_minus_no"]
assert within_pci == p["median_pfs_within_pci_median_diff_drug_minus_placebo"]
print("PFS median differences, prior PCI within drug:", within_drug,
      "; drug within prior PCI:", within_pci)

c = E["control"]
assert c["china_all_arms_n"] - sum(c["china_two_arm_randomized"]) == 25
assert per_arm(c["china_two_arm_max_ctcae_3_or_4_counts"],
               c["china_two_arm_randomized"]) == c["china_two_arm_max_ctcae_3_or_4_pct"]
print("China 120 -> 95 in the two comparison arms; checks passed")
