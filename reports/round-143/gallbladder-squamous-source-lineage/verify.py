"""R143: deterministic, offline checks of published summary statistics."""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import erfc, sqrt
import json
import sys


PARTS = {"scasc": (2, 2, 2, 3, 2, 2, 3, 2, 2, 3),
         "ac": (2, 2, 3, 2, 2, 3, 2, 2, 3)}
SIZE = {"scasc": 46, "ac": 80}
SOURCES = ("bmc", "liu", "wu")


def metric(x):
    return round(float(x), 12)


def bounds(tables, group):
    lo, hi = F(0), None
    i = 0
    n = SIZE[group]
    for k in PARTS[group]:
        part = tables[i:i+k]
        i += k
        if any(row[0] is None for row in part):
            raise ValueError("Pooling uses complete published partitions")
        if sum(row[0] for row in part) != n:
            raise ValueError("Each public aggregate partition must sum to the paper total")
        mid = sum(row[0] * row[1] for row in part)
        lower, upper = mid - F(n, 200), mid + F(n, 200)
        lo, hi = max(lo, lower), upper if hi is None else min(hi, upper)
    return {"total_month_interval": [metric(lo), metric(hi)],
            "per_person_interval": [metric(lo / n), metric(hi / n)]}


def number(x):
    if type(x) not in (str, int, float) or len(str(x)) > 12:
        raise ValueError("Publication table cells must be small numeric scalars")
    value = F(str(x))
    if not 0 <= value <= 10000:
        raise ValueError("Publication cell outside numeric bounds")
    return value


def normalized(data):
    if set(data) != set(SOURCES):
        raise ValueError("Three named public article sources required")
    for src in SOURCES:
        if set(data[src]) != set(SIZE):
            raise ValueError("Two case groups required")
        for group in SIZE:
            entry = data[src][group]
            if set(entry) != {"rows", "chi"}:
                raise ValueError("Use only aggregate rows and printed chi-square fields")
            if len(entry["rows"]) != sum(PARTS[group]) or len(entry["chi"]) != len(PARTS[group]):
                raise ValueError("Public table dimensions mismatch")
            rows = []
            for i, row in enumerate(entry["rows"]):
                if not isinstance(row, list) or len(row) != 4:
                    raise ValueError("Expected four aggregate fields")
                if row[0] is None:
                    if not (src == "bmc" and group == "scasc" and i in (20, 21, 22)):
                        raise ValueError("Only three source-table blank counts are specified")
                    count = None
                else:
                    count = number(row[0])
                    if count.denominator != 1 or not 0 <= count <= SIZE[group]:
                        raise ValueError("Count outside group range")
                stats = tuple(map(number, row[1:]))
                rows.append((count,) + stats)
            entry["rows"] = rows
            entry["chi"] = tuple(map(number, entry["chi"]))
    return data


def eq_counts(seq_a, seq_b):
    pairs = [(a, b) for a, b in zip(seq_a, seq_b) if a is not None and b is not None]
    return [sum(a == b for a, b in pairs), len(pairs)]


def compare(data):
    data = normalized(data)
    out = {}
    for x, y in combinations(SOURCES, 2):
        pair = {}
        for group in SIZE:
            a, b = data[x][group], data[y][group]
            pair[group] = {
                "rows": len(a["rows"]),
                "fields_match_compared": eq_counts(
                    [v for row in a["rows"] for v in row],
                    [v for row in b["rows"] for v in row]),
                "chi_match_compared": eq_counts(a["chi"], b["chi"]),
            }
        out[x + "_" + y] = pair
    return {"comparisons": out, "conditional_weighted_bounds": {
        group: bounds(data["liu"][group]["rows"], group) for group in SIZE}}


def label_check(before, after, drop, allowed):
    solutions = []
    for idx in permutations(range(len(after))):
        deficits = [before[i] - after[j] for i, j in enumerate(idx)]
        if sum(deficits) == drop and all(d in allowed[i] for i, d in enumerate(deficits)):
            solutions.append({"row_order_0based": idx, "exclusions_per_corrected_row": deficits})
    return {"before": before, "printed_after": after, "solutions": solutions}


def pinned_counts():
    def record(match, total, chis, rows):
        return {"fields_match_compared": [match, total], "chi_match_compared": [chis, chis],
                "rows": rows}
    sc_old, sc_new, ac = record(85, 89, 10, 23), record(92, 92, 10, 23), record(84, 84, 9, 21)
    return {"bmc_liu": {"scasc": sc_old, "ac": ac}, "bmc_wu": {"scasc": sc_old, "ac": ac},
            "liu_wu": {"scasc": sc_new, "ac": ac}}


def fixed():
    rank = lambda x: metric(erfc(sqrt(float(x) / 2)))
    broad_examples = {"scasc": ((19, "10.74"), (27, "9.85")),
                      "ac": ((26, "9.58"), (54, "11.30"))}
    observed_bounds = {"scasc": ("469.90", "470.17"), "ac": ("858.88", "859.30")}
    result = {
        "west_china": {
            "histology_asc_ac": label_check([34, 270], [268, 34], 2, [{0}, {2}]),
            "margin_r0_r1_or_r2": label_check([278, 26], [25, 277], 2, [range(3), range(3)]),
            "major_minor_hepatectomy": label_check([269, 35], [34, 268], 2, [range(3), range(3)]),
            "psm_no_replacement_1to1": {"asc": 34, "printed_ac": 87,
                                         "paired_ac": 34, "excess_ac": 87 - 34, "total": 34 + 87},
            "psm_dfs_p": {"abstract": ".1494", "results_and_discussion": ".6991"},
            "psm_os_p": ".9093",
        },
        "clinical_table_comparison_observed": pinned_counts(),
        "article_specific_categories_exact_four_fields_per_group": {"scasc": [0, 4], "ac": [0, 4]},
        "bmc_two_group_logrank": {
            "size": {"chi2": 31.337, "printed_p": ".620", "computed_p": rank("31.337")},
            "ac_gallstones_control": {"chi2": .246, "printed_p": ".620",
                                      "computed_p": rank(".246")},
            "same_printed_survival_triplet": {
                "bmc_well_differentiated_and_size_gt_3cm": [7.04, 4, 11],
                "liu_wu_well_differentiated": [13.81, 5, 24]},
        },
        "xiangya_article_source": {"same_parent_denominator": 325, "printed_percent": 4.31,
                                   "14_percent": metric(F(1400, 325)),
                                   "18_percent": metric(F(1800, 325)),
                                   "total_with_14": 46, "total_with_18": 46 - 14 + 18},
        "liu_ac_one_year": {"n": 80, "methods_above_below": [23, 57],
                            "results_above_below": [57, 23],
                            "conditional_mean_floor_methods": metric(F(80*3 + 23*9 + 9*12, 80)),
                            "conditional_mean_floor_results": metric(F(80*3 + 57*9 + 9*12, 80)),
                            "printed_mean": 10.34, "printed_mean_rounded_upper": 10.345},
        "conditional_weighted_bounds_observed": {},
    }
    for group, (a, b) in observed_bounds.items():
        n = SIZE[group]
        lo, hi = F(a), F(b)
        mid = sum(k * F(s) for k, s in broad_examples[group])
        assert mid - F(n, 200) <= lo <= hi <= mid + F(n, 200)
        result["conditional_weighted_bounds_observed"][group] = {
            "sex_partition_example_total": metric(mid),
            "total_month_interval": [metric(lo), metric(hi)],
            "per_person_interval": [metric(lo / n), metric(hi / n)],
            "prose_overall_average": 10.07 if group == "scasc" else 10.34}
    return result


if len(sys.argv) == 1:
    payload = fixed()
elif sys.argv[1:] == ["--compare-public-aggregates"]:
    payload = compare(json.loads(sys.stdin.read(32768)))
else:
    raise SystemExit("Use the default summary check or --compare-public-aggregates")
print(json.dumps(payload, ensure_ascii=False, sort_keys=True, indent=2))
