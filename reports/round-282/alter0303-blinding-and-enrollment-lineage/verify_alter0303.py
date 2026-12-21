#!/usr/bin/env python3
"""Verify only the printed group counts and label relationships."""
import json
from pathlib import Path

try:
    evidence = INPUT
except NameError:
    evidence = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

r = evidence["records"]
j = r["author_jama_2018"]
a = r["author_asco_2017"]
c = r["cancer_medicine_2020"]
q24 = r["china_lung_cancer_2024"]
q19 = r["china_lung_cancer_2019"]
assert evidence["trial"]["registry_id"] == j["registry_id"] == a["registry_id"] == c["mother_named_in_introduction"]
assert j["doi"] == c["cited_parent_doi"] == q24["cited_parent_doi"]
assert (c["abstract_blinding"], c["introduction_blinding"]) == ("open-label", "open-label")
assert c["methods_blinding"] == a["design_blinding"] == j["design_blinding"] == "double-blind"
assert j["screened_for_eligibility"] == q24["printed_n"] == 606
assert j["screened_for_eligibility"] - j["enrolled"] == 166
assert j["enrolled"] - j["randomization_without_assignment"] == sum(j["randomly_assigned_arm_counts"]) == 439
n_a, n_b = j["randomly_assigned_arm_counts"]
after = [n_a - j["post_randomization_consent_withdrawals_in_first_arm"], n_b]
assert after == j["derived_after_withdrawal_arm_counts"] == q19["printed_arm_counts"] == a["arm_counts"]
assert sum(after) == j["derived_after_withdrawal_total"] == q19["printed_n"] == a["n"] == sum(c["abstract_histology_counts"]) == 437
print("ALTER 0303: 606 screened, 440 enrolled, 439 assigned; 437 after two post-randomization withdrawals.")
print("Publication labels: ASCO randomized n=437, Cancer Medicine histology analysis n=437; open-label/double-blind in one paper.")
