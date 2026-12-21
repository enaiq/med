"""Reproduce adult clinical group counts and printed P-value correspondence."""
import json
from decimal import Decimal
from pathlib import Path

if "INPUT" not in globals():
    INPUT = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
f = INPUT["fields"]
n = f["original_randomized_total"]
assert sum(f["original_randomized_arms"]) == n == 204
assert f["jebm_number"] == f["original_screened"] == 243
assert f["original_screened"] - n == 39
baseline = f["bayer_baseline_targeted_history"]
assert baseline["arm_n"] == f["original_randomized_arms"]
assert [x + y for x, y in zip(baseline["none"], baseline["any"])] == baseline["arm_n"]
none, any_prior = [sum(baseline[k]) for k in ("none", "any")]
assert none == f["pkuch_exploratory_no_prior_count"] == 82
assert any_prior == 122 and none + any_prior == n

def pct(k, unit):
    return (100 * Decimal(k) / n).quantize(Decimal(unit))

assert pct(none, "0.01") == Decimal("40.20")
assert pct(any_prior, "0.01") == Decimal("59.80")
assert pct(none, "1") == f["pkuch_approx_percent_prior_any"]
assert pct(any_prior, "1") == 60
concur, correct = f["original_concur_os"], f["original_comparator_os"]
seen = f["pkuch_os_p_matrix"]
assert seen["CONCUR"]["months"] == concur["months"]
assert seen["CORRECT"]["months"] == correct["months"]
assert seen["CORRECT"]["hr"] == correct["hr"]
assert seen["CONCUR"]["p"] == seen["CORRECT"]["p"]
assert Decimal(concur["one_sided_p"]).quantize(Decimal("0.0001")) == Decimal(seen["CONCUR"]["p"])
assert Decimal(correct["one_sided_p"]) == Decimal("0.0052") != Decimal(seen["CORRECT"]["p"])
china = f["author_china_post_hoc"]
assert sum(china["regional_counts"].values()) == sum(china["arms"]) == china["n"] == 172

print("CONCUR: screened=243, randomized=204 (136+68), difference=39.")
print(f"Prior targeted biological treatment: none={none} ({pct(none, '0.01')}%), any={any_prior} ({pct(any_prior, '0.01')}%).")
print("One-sided OS P: CONCUR=0.00016 (four-place 0.0002), CORRECT=0.0052; the Chinese news page prints 0.0002 twice.")
