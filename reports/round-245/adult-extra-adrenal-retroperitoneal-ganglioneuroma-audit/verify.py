#!/usr/bin/env python3
"""Replay arithmetic using only publicly printed aggregate fields."""
import json
from decimal import Decimal, ROUND_HALF_UP
D = Decimal

def pct(k, n):
    return str((100 * D(k) / D(n)).quantize(D("0.01"), rounding=ROUND_HALF_UP))

separation = D("5.8") - D("5.2")
halfstep = D("0.05")
mean_a = [D("5.2")-halfstep, D("5.2")+halfstep]
mean_b = [D("5.8")-halfstep, D("5.8")+halfstep]
n_hebei = 4 + 14
both, ct_only, mr_only = 15, 1, 3
n_lishui = both + ct_only + mr_only
assert n_hebei == 18 and n_lishui == 19 and 12+5+2 == 19
assert mean_b[0] > mean_a[1]

out = {
    "hebei_adult_nonadrenal_parent": {
        "age_range_years": [21,65],
        "n": n_hebei,
        "anatomic_group_sum": n_hebei,
        "abstract_uneventful_if_all_applied": n_hebei,
        "body_postoperative_event_n": 1,
        "body_uneventful_if_remaining": n_hebei - 1,
        "mean_size_cm_abstract_rounding_interval": [str(v) for v in mean_a],
        "mean_size_cm_methods_rounding_interval": [str(v) for v in mean_b],
        "interval_convention": "[lower inclusive, upper exclusive)",
        "difference_printed_cm": str(separation),
        "distance_between_rounded_intervals_cm": str(mean_b[0]-mean_a[1]),
    },
    "lishui_adult_mixed_anatomy_parent": {
        "age_range_years": [22,63],
        "modality_categories_sum": n_lishui,
        "with_ct_n": both + ct_only,
        "with_ct_percent_of_enrolled": pct(both+ct_only,n_lishui),
        "with_mri_n": both + mr_only,
        "with_mri_percent_of_enrolled": pct(both+mr_only,n_lishui),
        "shape_categories_sum": 12 + 5 + 2,
    }
}
print(json.dumps(out, indent=2, sort_keys=True))
