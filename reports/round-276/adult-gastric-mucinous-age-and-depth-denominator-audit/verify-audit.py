#!/usr/bin/env python3
"""Reproduce table counts and percentage arithmetic from public aggregates."""
from decimal import Decimal, ROUND_HALF_UP
import json
from math import erfc, sqrt
from pathlib import Path

a = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
m = a["meng"]
s = m["subtypes"]
den = m["all"]
b = a["bu"]
u = b["table1_depth"]
x, y = u["mgc"]
w, z = u["srcc"]

def decimal_ratio(k, n, place, factor=1):
    return str((factor * Decimal(k) / Decimal(n)).quantize(
        Decimal(place), rounding=ROUND_HALF_UP))

pearson = (x+y+w+z)*(x*z-y*w)**2/((x+y)*(w+z)*(x+w)*(y+z))
o = {
    "round": a["round"],
    "meng": {
        "subtype_count_total": sum(g["n"] for g in s),
        "table_age_sums": [sum(g[k] for g in s) for k in ("at_or_below60", "over60")],
        "table_age_total": sum(m["printed_table_age"]),
        "table_sex_sums": [sum(g[k] for g in s) for k in ("male", "female")],
        "table_male_female_ratio": decimal_ratio(*m["printed_table_sex"], "0.01"),
        "text_male_female_ratio_printed": m["text"]["male_to_female"],
        "text_age_fraction_pct": decimal_ratio(m["text"]["over60_num"], den, "0.1", 100),
        "table_age_fraction_pct": decimal_ratio(m["printed_table_age"][1], den, "0.1", 100),
        "subtype_depth_totals": [sum(g["depth"]) for g in s],
        "table_depth_col_sums": [sum(g["depth"][i] for g in s) for i in range(2)],
        "depth_unallocated_by_printed_pure_row": s[0]["n"] - sum(s[0]["depth"]),
        "printed_pure_node_and_morphology_count_sums": [sum(s[0]["node_status"]), sum(s[0]["borrmann"])],
        "table_depth_total": sum(m["printed_table_depth"]),
    },
    "bu": {
        "table1_group_sums": [x+y,w+z],
        "high_depth_labels_tables_1_2_3": [u["high_label"], b["table2_depth_high"], b["table3_depth_high"]],
        "unadjusted_Pearson_chisquare": round(pearson, 9),
        "unadjusted_Pearson_p_df1": round(erfc(sqrt(pearson / 2)), 9),
        "printed_p": u["pearson_p_printed"],
    },
}
print(json.dumps(o, ensure_ascii=False, indent=2, sort_keys=True))
