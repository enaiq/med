import json
from pathlib import Path

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))


def percent(k, n):
    return (200 * k + n) // (2 * n)


mother = e["mother"]
issue = e["precise_issue"]
by_arm = mother["randomized_by_arm"]
assert sum(by_arm) == mother["randomized"] < mother["screened"]
assert mother["eligible_coo"] == e["independent_cn_positive"]["robust_coo"]
assert issue["ascribed_coo"] != mother["eligible_coo"]
assert all(float(x["pct"]) < 100 for x in issue["same_publication_positive"]["abc_displayed_by_arm"])
a = mother["baseline_tables"]["table_1"]
b = mother["baseline_tables"]["table_2"]
s = e["independent_synthesis"]
assert by_arm == s["n_by_arm"] == [285, 285]
assert [min(x[0] for x in a["observed_range_by_arm"]), max(x[1] for x in a["observed_range_by_arm"])] == a["observed_range_both"]
assert s["observed_range_as_labeled"] == [mother["adult_eligibility_age_years"][0], a["observed_range_both"][1]]
assert s["observed_range_as_labeled"] != a["observed_range_both"]
for metric in ("orr", "cr"):
    assert [percent(k, n) for k, n in zip(b[f"{metric}_n_by_arm"], by_arm)] == b[f"{metric}_percent_by_arm"]
assert b["orr_percent_by_arm"] == s["orr_percent_by_arm"]
assert e["independent_cn_numeric_positive"]["cr_percent_by_arm"] == b["cr_percent_by_arm"] != s["cr_percent_by_arm"]
print("Screened/randomized:", mother["screened"], mother["randomized"], by_arm, mother["eligible_coo"])
print("ORR %:", b["orr_percent_by_arm"], "CR %:", b["cr_percent_by_arm"], "review CR %:", s["cr_percent_by_arm"])
print("Nominal eligible age:", mother["adult_eligibility_age_years"], "actual age:", a["observed_range_both"], "review age:", s["observed_range_as_labeled"])
