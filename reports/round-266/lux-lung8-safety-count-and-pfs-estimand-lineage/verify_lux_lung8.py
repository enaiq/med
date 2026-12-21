import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))


def pct(k, n, places):
    return (Decimal(k) * 100 / n).quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP)


mother = e["mother"]
ref = mother["grade_3_or_higher_ae"]
cn = e["domestic_media"]
printed = cn["grade_3_or_higher_ae"]
assert sum(mother["randomized"]) == 795
assert sum(ref["denominator"]) == 787
assert printed["count"] == [ref["count"][0]] * 2
assert printed["denominator"] == [ref["denominator"][0]] * 2
assert ref["count"][1] != printed["count"][1]
assert ref["denominator"][1] != printed["denominator"][1]
for row in (ref, printed):
    assert [pct(k, n, 0) for k, n in zip(row["count"], row["denominator"])] == row["published_rounded_percent"]
print("Grade ≥3:", [str(pct(k, n, 2)) + "%" for k, n in zip(ref["count"], ref["denominator"])])

initial = mother["estimates"]["pfs_primary"]
update = mother["estimates"]["pfs_updated_at_primary_os"]
cn_update = cn["pfs_updated"]
assert initial["months"] != update["months"]
assert all(cn_update[key] == update[key] for key in ("months", "hr", "ci_95", "p"))
assert cn_update["statistic"] != update["statistic"]
assert e["final_author"]["months"] == e["domestic_positives"][1]["months"]
assert Decimal(str(e["final_author"]["p"])).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP) == Decimal(str(e["domestic_positives"][1]["printed_p"]))
print("PFS initial / updated:", initial["months"], update["months"])
print("OS primary / final:", mother["estimates"]["os_primary"]["months"], e["final_author"]["months"])
