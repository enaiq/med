"""Recalculate public NAPOLI-3 aggregates, using only the adjacent evidence.json."""

from decimal import Decimal, ROUND_HALF_UP
from json import loads
from pathlib import Path


D = Decimal
E = loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))


def percent(x, n):
    return D(x) * 100 / D(n)


def round_to(x, digits):
    return x.quantize(D(1).scaleb(-digits), rounding=ROUND_HALF_UP)


def eligible_counts(n, whole_percent):
    return [x for x in range(n + 1) if round_to(percent(x, n), 0) == whole_percent]


c = E["cohorts"]
t = E["time_and_labels"]
s = E["safety_and_labels"]
rr = c["randomized"]["counts"]
responders = c["responders"]["counts"]
safe = c["treated_safety"]["counts"]
dor = t["lancet_table2_median_DOR_months"]["values"]
dor_ci = t["lancet_table2_median_DOR_months"]["ci95"]
duration = t["lancet_table3_median_treatment_duration_weeks"]["values"]
cn_review = t["cn_review_median_DOR_as_printed_months"]["values"]
cn_secondary = t["cn_secondary_median_DOR_as_printed_months"]["values"]
pfs = E["version_controls"]["LANCET"]["PFS_median_months"]
any_ge3 = s["lancet_table3_ge3_teae_any_attribution"]
related_ge3 = s["lancet_table3_ge3_treatment_related_teae"]
cn_consensus = s["cn_consensus_grade3_or4_treatment_related_ae_as_printed_pct"]

assert (sum(rr), sum(responders), sum(safe)) == (770, 300, 749)
assert dor == t["asco_4006_median_DOR_months"]["values"]
assert dor_ci == t["asco_4006_median_DOR_months"]["ci95"]
assert dor == t["cn_positive_median_DOR_months"]["values"]
assert duration == cn_review and duration != dor
assert cn_secondary[0] == dor[0]
assert cn_secondary[1] == pfs[1] == dor_ci[1][1] and cn_secondary[1] != dor[1]
assert all(x <= y <= z for x, y, z in zip(responders, safe, rr))

print(f"Randomized / responders / treated-safety: {sum(rr)}/{sum(responders)}/{sum(safe)}")
for i, label in enumerate(E["arms"]):
    assert 0 <= related_ge3[i] <= any_ge3[i] <= safe[i]
    rounded = round_to(percent(any_ge3[i], safe[i]), 0)
    assert rounded == cn_consensus[i]
    eligible = eligible_counts(safe[i], cn_consensus[i])
    assert (min(eligible), max(eligible)) == [(321, 323), (325, 327)][i]
    assert any_ge3[i] in eligible and related_ge3[i] < min(eligible)
    treatment_months_illustrative = D(duration[i]) * 7 * 12 / D("365.25")
    gap = percent(any_ge3[i] - related_ge3[i], safe[i])
    print(
        f"{label}: ORR={responders[i]}/{rr[i]}={percent(responders[i], rr[i]):.2f}%; "
        f"DoR={dor[i]} months [{', '.join(dor_ci[i])}]; "
        f"treatment exposure={duration[i]} weeks (~{treatment_months_illustrative:.2f} months)"
    )
    print(
        f"  grade>=3 TEAE any={any_ge3[i]}/{safe[i]}={percent(any_ge3[i], safe[i]):.2f}%; "
        f"related={related_ge3[i]}/{safe[i]}={percent(related_ge3[i], safe[i]):.2f}%; "
        f"gap={gap:.2f} pp; printed {cn_consensus[i]}% requires {min(eligible)}–{max(eligible)} people"
    )

assert round_to(percent(160, 383), 1) == D("41.8")
assert round_to(percent(140, 387), 1) == D("36.2")
assert E["primary_registry"] != E["independent_trial_control"]["registry"]
print("Control median DoR 5.0; 5.6 is both PFS median and upper DoR limit.")
