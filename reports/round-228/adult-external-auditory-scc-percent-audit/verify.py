#!/usr/bin/env python3
"""R228: exact one-place percentages from public aggregate inputs."""
import json
from decimal import Decimal, ROUND_HALF_UP

D = Decimal
def pct(k, n, places=1):
    unit = D(1).scaleb(-places)
    return str((D(100)*D(k)/D(n)).quantize(unit, rounding=ROUND_HALF_UP))

def denominators(k, expected, maximum):
    return [n for n in range(max(k, 1), maximum+1) if pct(k, n) == expected]

n_primary = 21
grades_n = [13, 3, 1, 4]
grades_table = ["61.9", "14.3", "4.8", "19.1"]
grades_text = ["61.9", "14.3", "4.8", "9.1"]
pni_counts = [4, 17]
pni_yes_text = "19.1"
pni_table = ["19.5", "81.0"]

labels = ["all cT4", "cT4a", "cT4b", "cT4c"]
header_n = [130, 48, 38, 37]
clinically_node_negative = [111, 39, 33, 34]
pt_counts = {
    "pT1": [2, 2, 0, 0],
    "pT2": [3, 2, 1, 0],
    "pT3": [7, 4, 2, 1],
    "pT4": [118, 40, 35, 36],
}
pt_published = {
    "pT1": ["1.5", "4.2", "0.0", "0.0"],
    "pT2": ["2.3", "4.2", "2.6", "0.0"],
    "pT3": ["6.3", "10.3", "6.1", "2.9"],
    "pT4": ["90.8", "83.3", "92.1", "97.3"],
}
pt_header_rates = {key: [pct(k,n) for k,n in zip(v,header_n)] for key,v in pt_counts.items()}
pt3_negrecalc = [pct(k,n) for k,n in zip(pt_counts["pT3"], clinically_node_negative)]
fixed = [sum(column) for column in zip(*pt_counts.values())]
assert sum(grades_n) == sum(pni_counts) == n_primary
assert pct(4,21) == "19.0"
assert fixed == header_n
assert pt_header_rates["pT3"] != pt_published["pT3"] == pt3_negrecalc
assert all(a != b for a,b in zip(pt_header_rates["pT3"], pt_published["pT3"]))
assert all(pt_header_rates[key] == pt_published[key] for key in ("pT1","pT2","pT4"))
assert header_n[0] == sum(header_n[1:]) + 7
assert clinically_node_negative[0] == sum(clinically_node_negative[1:]) + 5

audit = {
    "strict_primary_n21_Huang": {
        "doi": "10.1002/lio2.1216",
        "age_range_years": [41,79],
        "histologic_grade_labels": ["well", "moderate", "poor", "unspecified"],
        "histologic_grade_counts": grades_n,
        "grade_published_percent_table": grades_table,
        "grade_published_percent_text": grades_text,
        "grade_one_place_percent_from_counts": [pct(k,n_primary) for k in grades_n],
        "total_table_percent": str(sum(map(D,grades_table))),
        "total_text_percent": str(sum(map(D,grades_text))),
        "pni_yes_no": pni_counts,
        "pni_percent_table_yes_no": pni_table,
        "pni_yes_percent_text": pni_yes_text,
        "pni_one_place_percent_yes_no": [pct(k,n_primary) for k in pni_counts],
    },
    "broader_origin_cT4_table_Nabuurs": {
        "doi": "10.1002/hed.27082",
        "age_range_years": [38,84],
        "columns": labels,
        "table_header_n": header_n,
        "table_cN_none_n": clinically_node_negative,
        "counts_column_total": fixed,
        "published_percent_by_pT_row": pt_published,
        "percent_by_pT_row_using_table_header": pt_header_rates,
        "pT3_percent_using_cN_none": pt3_negrecalc,
        "pT3_nearest_one_place_denominators_up_to_header_n": [
            denominators(k,p,n) for k,p,n in zip(pt_counts["pT3"],pt_published["pT3"],header_n)
        ],
    }
}
print(json.dumps(audit, ensure_ascii=False, sort_keys=True, indent=2))
