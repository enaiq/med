import json
from decimal import Decimal, ROUND_HALF_UP

def percentage(k, n, display):
    return str((Decimal(100) * k / n).quantize(Decimal(display), rounding=ROUND_HALF_UP))

out = {
    "cancers_published_text_and_table": {
        "column_sizes": {"UTUC": 1600, "SCUT": 121},
        "text_subject_of_more_likely": "SCUT",
        "unreported_t_stage_counts": {"UTUC": 402, "SCUT": 70},
        "stages": {}
    },
    "yunnan_author_abstract_control": {
        "title_total": 9,
        "primary_group": 8,
        "main_group_age_years_minmax": [52, 73],
        "main_group_renal_pelvis_n": 4,
        "main_group_ureter_n": 4,
        "separate_sensitivity_only_n": 1
    }
}
stages = [("T2", [12, 2], [186, 2]), ("T3", [36, 26], [590, 32])]
for label, pct, count in stages:
    a, b = pct
    u, s = count
    out["cancers_published_text_and_table"]["stages"][label] = {
        "prose_pct_in_scut_versus_utuc_order": {"SCUT": a, "UTUC": b},
        "printed_table_pct_used_for_columns": {"UTUC": a, "SCUT": b},
        "printed_table_counts": {"UTUC": u, "SCUT": s},
        "conditional_display_if_full_n1600_for_utuc": percentage(u, 1600, "0.001"),
        "conditional_display_if_full_n121_for_scut": percentage(s, 121, "0.001"),
        "printed_order_reversal": a != b
    }
assert len(out["cancers_published_text_and_table"]["stages"]) == 2
assert all(x["printed_order_reversal"] for x in out["cancers_published_text_and_table"]["stages"].values())
assert percentage(590, 1600, "1") == "37"
assert sum([4, 4]) == 8 and sum([8, 1]) == 9
print(json.dumps(out, ensure_ascii=False, indent=2, sort_keys=True))
