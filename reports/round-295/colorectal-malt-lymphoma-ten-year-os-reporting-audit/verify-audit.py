#!/usr/bin/env python3
"""Check published same-time percentage fields and group-level arithmetic."""
import json
from decimal import Decimal
from pathlib import Path

data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
half_unit = Decimal("0.05")
result = {}
for field, cell in data["mayo"]["ten_year_report_percent"].items():
    r = Decimal(cell["results"])
    c = Decimal(cell["figure_caption_text"])
    gap = abs(c - r)
    result[field] = {
        "printed_gap_pp": str(gap),
        "results_rounding_bin": [str(r - half_unit), str(r + half_unit)],
        "caption_rounding_bin": [str(c - half_unit), str(c + half_unit)],
        "minimum_gap_from_rounding_bins_pp": str(max(Decimal("0.00"), gap - 2 * half_unit)),
    }
tw = data["changhua"]
print(json.dumps({
    "mayo_group_n": data["mayo"]["sample_n"],
    "ten_year_fields": result,
    "changhua_recomputed_analysis_n": tw["pathologies_mixed_initial"] - tw["lost_to_followup_excluded"],
    "changhua_malt_table_sum": sum(tw["malt_aggregate_table_counts"]),
}, indent=2, ensure_ascii=False, sort_keys=True))
