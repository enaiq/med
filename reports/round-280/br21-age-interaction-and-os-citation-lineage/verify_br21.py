"""Check BR.21 paper provenance and the already published 2x2 count margins."""
import json
from decimal import Decimal
from pathlib import Path

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

s, c = e["sources"], e["calculated"]
age, quote = s["age"], s["csco"]["age_comparison"]
assert age["age_cutoff"] == quote["age_cutoff"] == 70
assert (age["older_age_operator"], quote["as_printed_older_age_operator"]) == (">=", ">")
assert age["interaction_p"] == {"PFS": quote["as_printed_pfs_p"], "OS": quote["as_printed_os_p"]}
assert sum(age["older_n_AB"]) == age["older_n"] == c["older"] == 163
assert sum(age["younger_n_AB"]) == age["younger_n"] == c["younger"] == 568
arms = [sum(v) for v in zip(age["older_n_AB"], age["younger_n_AB"])]
assert arms == s["count_control"]["randomized_AB"] == c["randomized_AB"] == [488, 243]
assert sum(arms) == c["randomized_total"] == s["primary"]["n"] == s["nci"]["n"]
assert s["nci"]["actual_reference_doi"] == s["primary"]["doi"]
assert s["nci"]["prior_pattern_percent"] == s["primary"]["prior_pattern_percent"] == [49, 93]
med = s["primary"]["os_median_months_AB"]
assert med == s["nci"]["os_medians_as_printed"] == s["csco"]["same_paragraph_all_trial_control"]["os_median_months_AB"]
assert Decimal(str(med[0])) - Decimal(str(med[1])) == Decimal(str(c["os_median_difference_months"]))
assert s["nci"]["as_printed_os_group_role"] != s["primary"]["os_med_group_role"]
print("age strata: 163 and 568; randomized arms: 488 and 243")
print("baseline history: 49% / 93%; randomized-arm OS medians: 6.7 / 4.7 months")
print("age-by-treatment interaction: PFS .77, OS .31")
pair = s["nci"]["reference_pair"]
assert pair["refs"] == [s["nci"]["actual_reference_number"], s["qol"]["citation_marker_in_pdq"]]
assert len(set(pair["trial_identifiers"])) == pair["unique_br21_trials_in_listed_pair"] == 1
assert pair["trial_identifiers"][0] == s["qol"]["mother_trial"] == e["trial"]["id"]
print("PDQ citation pair: two publications, one mother trial")
