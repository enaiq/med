#!/usr/bin/env python3
"""Reconcile printed age group labels and headcounts; no model refit."""
from pathlib import Path
import json

x=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
ages=x["table_1_age_bins"]
d=x["published_design"]
s=x["printed_age_contrasts"]
totals={k:sum(row[k] for row in ages) for k in ("all","training","validation")}
assert totals=={k:d[k] for k in totals}
actual={v["label"]:v["training"] for v in ages}
match={endpoint:s["narrative"][endpoint]==s["table_2"][endpoint] for endpoint in ("OS","DSS")}
assert all(match.values())
out={
    "training_headcount_in_table_2_reference_age_range_from_table_1":actual["18–49"],
    "training_headcount_in_narrative_reference_age_range_from_table_1":actual["18–49"]+actual["50–59"],
    "table_2_reference_label":s["table_2"]["reference_age"],
    "narrative_reference_label":s["narrative"]["reference_age"],
    "identical_printed_hr_and_ci_by_endpoint":match,
    "table_1_totals_from_age_bins":totals,
}
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
