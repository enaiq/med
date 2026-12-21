#!/usr/bin/env python3
"""Reproduce only the publication-level SEER cohort accounting."""
from decimal import Decimal
import json

source_cdc = 439
excluded = 192
reported = 247
training, held_out = 165, 82
assert source_cdc - excluded == reported == training + held_out
share = lambda n: str((Decimal(100 * n)/Decimal(reported)).quantize(Decimal(".000001")))
print(json.dumps({
    "SEER_case_window": [2004,2015],
    "identified_CDC": source_cdc,
    "excluded": excluded,
    "total_analyzed": reported,
    "same_SEER_random_partition": {"training": training, "held_out": held_out},
    "partition_share_pct": {"training": share(training), "held_out": share(held_out)},
    "printed_c_index": {"training": "0.769", "held_out": "0.767"},
}, ensure_ascii=False, sort_keys=True, indent=2))
