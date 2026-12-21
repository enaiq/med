"""R253: reproduce printed, grouped table checks using the standard library."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

D = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
A = D["location_table1_header"]
B = D["phenotype_table3_header"]
C = D["table2_location_by_phenotype"]
R = D["rows"]

def percentages(counts, denominators):
    return [str((Decimal(n) * 100 / d).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))
            for n, d in zip(counts, denominators)]

def equal(x, y):
    return [a == b for a, b in zip(x, y)]

def col_sums(rows):
    return list(map(sum, zip(*rows)))

row_results = {}
for key, ac, ap, bc, bp in R:
    aa, bb = percentages(ac, A), percentages(bc, B)
    row_results[key] = {
        "table_1_recalculated_pct": aa, "table_1_printed_pct": ap,
        "table_3_recalculated_pct": bb, "table_3_printed_pct": bp,
        "same_print_across_tables": equal(ap, bp),
        "table_1_ordinary_match": equal(aa, ap),
        "table_3_ordinary_match": equal(bb, bp),
        "table_1_all_groups_count": sum(ac), "table_3_all_groups_count": sum(bc),
    }

same = sum(sum(v["same_print_across_tables"]) for v in row_results.values())
mismatch_same = sum(sum(x and not y for x, y in zip(v["same_print_across_tables"],
    v["table_3_ordinary_match"])) for v in row_results.values())
matched_1 = sum(sum(v["table_1_ordinary_match"]) for v in row_results.values())
matched_3 = sum(sum(v["table_3_ordinary_match"]) for v in row_results.values())
grand_totals_agree = sum(v["table_1_all_groups_count"] == v["table_3_all_groups_count"]
                         for v in row_results.values())
controls = {n: {"recalculated_pct": percentages(c, B), "printed_pct": p}
            for n, c, p in D["table3_positive_controls"]}
assert all(v["recalculated_pct"] == v["printed_pct"] for v in controls.values())

pairs_close = all(col_sums([R[i][1], R[i+1][1]]) == A
                  and col_sums([R[i][3], R[i+1][3]]) == B for i in range(0, len(R), 2))
assert [sum(r) for r in C] == A
assert col_sums(C) == B
assert sum(A) == sum(B) == D["initial_clinical_n"] - D["lost_follow_up_n"] == D["long_term_n"]
assert sum(D["location_methods_and_results_prose"]) == D["long_term_n"]
assert D["location_methods_and_results_prose"] == [A[1], A[0], A[2]]
assert (same, mismatch_same, matched_1, matched_3, grand_totals_agree, pairs_close) == (22, 22, 20, 2, 8, True)
ampullary_share = percentages([sum(C[1][1:])], [A[1]])[0]
assert ampullary_share == D["table2_prose_ampullary_non_intestinal_pct"]

print(json.dumps({
    "location_counts_in_prose": D["location_methods_and_results_prose"],
    "location_counts_in_table1": A, "table2_location_totals": list(map(sum, C)),
    "table2_phenotype_totals": col_sums(C), "long_term_n": D["long_term_n"],
    "table2_ampullary_non_intestinal_fraction": [sum(C[1][1:]), A[1]],
    "table2_ampullary_non_intestinal_pct": ampullary_share,
    "compared_percent_cells": len(R)*len(A), "same_position_printed_percent_cells": same,
    "same_cells_with_table_3_arithmetic_mismatch": mismatch_same,
    "table_1_rate_matches_own_denominator": matched_1,
    "table_3_rate_matches_own_denominator": matched_3,
    "binary_pair_counts_close_in_each_column": pairs_close,
    "grand_totals_matching_by_row": grand_totals_agree,
    "same_table_positive_controls": controls, "rows": row_results,
}, indent=2, ensure_ascii=False))
