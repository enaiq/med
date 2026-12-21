"""Offline reproducer for published MURANO aggregate fields (standard library)."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

data = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))["sources"]


def pct(count, denominator):
    return 100 * Decimal(count) / Decimal(denominator)


def rounded(value, digits=1):
    return Decimal(str(value)).quantize(Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP)


def strip_row(counts, denominator):
    return [rounded(pct(n, denominator)) for n in counts]


def candidates(n, shown, digits):
    """All compatible integer denominators, from the exact rounding interval."""
    y = Decimal(str(shown))
    half_unit = Decimal("0.5") * Decimal(1).scaleb(-digits)
    low, high = y - half_unit, y + half_unit
    # For positive percentages, low <= 100*n/d < high.
    assert n > 0 and low > 0
    lower = int(100 * Decimal(n) / high) + 1
    upper = int(100 * Decimal(n) / low)
    return {d for d in range(max(n, lower), upper + 1)
            if rounded(pct(n, d), digits) == y}


primary = data["initial_randomized_report"]
update = data["jco_2019_update"]
domestic = data["domestic_2020"]
regulator = data["ema_2018"]
assert update["doi"] == domestic["actual_reference_doi"]
both_mrd = [rounded(pct(a, b)) for a, b in zip(primary["any_time_pb_umrd_n"], primary["arm_n"])]
assert primary["any_time_pb_umrd_n"] == regulator["any_time_pb_umrd_n"]
assert both_mrd == [Decimal(str(x)) for x in primary["any_time_pb_umrd_pct"]]
first_mrd = [rounded(pct(a, b)) for a, b in zip(
    primary["earlier_prespecified_timepoint_pb_umrd_n"], primary["arm_n"])]
assert first_mrd == [Decimal(str(x)) for x in primary["earlier_prespecified_timepoint_pb_umrd_pct"]]
assert both_mrd[0] == Decimal(str(domestic["venr_pfs_2y_pct_printed"]))
assert update["pfs_3y_pct"][0] == domestic["venr_pfs_3y_pct_printed"]
gap = Decimal(str(primary["pfs_2y_pct"][0])) - Decimal(str(domestic["venr_pfs_2y_pct_printed"]))
assert gap == Decimal("1.4")
print(f"Chinese two-year PFS {domestic['venr_pfs_2y_pct_printed']}; initial PFS {primary['pfs_2y_pct']}; "
      f"any-time uMRD {both_mrd}; 3-year update PFS {update['pfs_3y_pct']}; difference {gap} pp")

n = update["venr_completed_count"]
d = update["arm_n"][0]
completion = pct(n, d)
assert rounded(completion, 0) == update["venr_completed_pct_abstract"]
assert rounded(completion, 0) != update["venr_completed_pct_results"]
alternate = candidates(n, update["venr_completed_pct_results"], 0)
assert alternate == {199, 200, 201}
control = pct(update["venr_completed_combination_phase_count"], d)
assert rounded(control, 0) == update["venr_completed_combination_phase_pct"]
print(f"{n}/{d} = {completion:.6f}%; printed 65% denominator candidates = {sorted(alternate)}; "
      f"neighboring completion row = {control:.6f}%")

final = data["blood_2025_final"]
for arm, (d, counts, shown) in enumerate(zip(final["arm_n"], final["gc_counts"], final["gc_pct_printed"])):
    assert sum(counts) == d
    expected = [Decimal(str(x)) for x in shown]
    compatible = set.intersection(*(candidates(n, p, 1) for n, p in zip(counts, shown)))
    actual = strip_row(counts, d)
    assert compatible == {195}
    assert strip_row(counts, 195) == expected
    assert sum(a != b for a, b in zip(actual, expected)) == (3 if arm == 0 else 0)
    sex = strip_row(final["sex_counts"][arm], d)
    assert sex == [Decimal(str(x)) for x in final["sex_pct_printed"][arm]]
    print(f"Table 1 arm {arm + 1}: denominator {d}; GC {actual}; printed {expected}; "
          f"compatible denominator {sorted(compatible)}; sex control {sex}")
print("MURANO aggregate checks passed")
