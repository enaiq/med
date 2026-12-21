"""Offline PENELOPE-B checks for published aggregate counts and labels."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

s = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))["sources"]
cn, eu, orig, on = (s[k] for k in ("china_2023", "eu_registry", "primary_jco_2021", "oncologist_2021"))


def pct(n, d):
    return 100 * Decimal(n) / d


def round1(a):
    return a.quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)


def calc(n, d):
    return [round1(pct(i, j)) for i, j in zip(n, d)]


def dp(p):
    return [Decimal(str(x)) for x in p]


assert [r["doi"] for r in cn["xref"]] == [orig["doi"], on["doi"]]
assert cn["arm_n_labeled_randomized"] == orig["started_by_assignment_n"] == [628, 616]
assert eu["randomized_n"] == on["randomized_n"] == [631, 619]
assert sum(eu["randomized_n"]) == cn["trial_n"] == 1250
assert sum(orig["started_by_assignment_n"]) == sum(eu["adverse_events_exposed_n"]) == 1244
assert [a - b for a, b in zip(eu["adverse_events_exposed_n"], orig["started_by_assignment_n"])] == [5, -5]
events = eu["idfs_events_n"]
expected = dp(cn["events_pct_body"])
assert events == cn["events_n"] == [152, 156]
assert sum(events) == orig["idfs_events_n_total"]
assert expected == dp(cn["table_result_pct"]) == calc(events, eu["randomized_n"])
assert calc(events, orig["started_by_assignment_n"]) == dp([24.2, 25.3])
assert calc(events, eu["adverse_events_exposed_n"]) == dp([24.0, 25.5])
candidates = [
    (a, cn["trial_n"] - a) for a in range(events[0], cn["trial_n"] - events[1] + 1)
    if calc(events, [a, cn["trial_n"] - a]) == expected
]
assert candidates == [(630, 620), (631, 619), (632, 618)]
print("Randomized/start/exposed:", eu["randomized_n"], orig["started_by_assignment_n"], eu["adverse_events_exposed_n"])
print("Event percentages with randomized and starting denominators:", expected, calc(events, orig["started_by_assignment_n"]))
print("Rounded candidates with a total of 1,250 exactly:", candidates)
print("Directly reported time-to-event estimates (not recomputed):", on["idfs_rates_pct_by_year"])
fin = s["final_annals_2025"]
assert calc(fin["idfs_events_n"], eu["randomized_n"]) == dp(fin["idfs_event_pct"])
print("Final event proportion, six-year KM estimate:", dp(fin["idfs_event_pct"]), fin["idfs_at_6y_pct"])
review = s["sttt_review_2025"]
assert review["citation_669_doi"] == orig["doi"] and review["nct_in_table"] == "NCT01864746"
assert eu["eligibility_requires_residual_disease"] and orig["eligibility_requires_residual_disease"]
assert review["reported_residual_disease_fraction_label"] == "one-third of the cohort"
print("PENELOPE-B aggregate checks passed")
