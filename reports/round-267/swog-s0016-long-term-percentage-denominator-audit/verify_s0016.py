import json
from decimal import Decimal
from pathlib import Path

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))


def whole_percent(k, n):
    return (200 * k + n) // (2 * n)


def pct(k, n):
    return f"{Decimal(100) * k / n:.2f}%"


p = e["pfs_timing"]
seen_pct = p["printed_whole_percent"]
counts = p["counts"]
event_n = p["denominator_in_sentence"]
patient_n = p["denominator_for_comparison_only"]
assert sum(counts) == event_n
assert patient_n == e["primary_secondary_analysis"]["analysis_n"] == sum(e["primary_secondary_analysis"]["arms_n"])
rounded = [whole_percent(k, event_n) for k in counts]
comparison = [whole_percent(k, patient_n) for k in counts]
assert rounded == [83, 13, 4] and comparison == [49, 8, 2]
assert rounded[0] == seen_pct[0] and comparison[1:] == seen_pct[1:]
print("PFS within events / within participants:", [pct(k, event_n) for k in counts], [pct(k, patient_n) for k in counts])

f = e["living_followup"]
assert len(set(f["denominators"])) == 1
assert e["cn_relay"]["reported_living_followup_whole_percent"] == f["printed_whole_percent"]
sets = []
for k, n, target in zip(f["counts"], f["denominators"], f["printed_whole_percent"]):
    assert whole_percent(k, n) != target
    # An integer rounded percent p >= 1 requires 100*k/n >= p - 0.5.
    admissible = {m for m in range(k, (200 * k) // (2 * target - 1) + 1) if whole_percent(k, m) == target}
    sets.append(admissible)
    print("Follow-up:", f"{k}/{n}={pct(k,n)}", "quoted", target, "admissible n:", min(admissible), max(admissible))
assert sets[0] == set(range(324, 327))
assert sets[1] == set(range(426, 435))
assert not sets[0] & sets[1]
