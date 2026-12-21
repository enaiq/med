#!/usr/bin/env python3
"""Compare two published abstract texts and round only their published crude fractions."""
import json
from decimal import Decimal, ROUND_HALF_UP

groups = (
    ("glandular_differentiation", 78, [38, 81], 51, 22, ["65.4", "28.2"], 41, 39),
    ("pure_urothelial_carcinoma", 130, [40, 82], 50, 19, ["38.5", "14.6"], 55, 54),
)
data = []
for name, n, ages, nr, np, print_pct, recur, prog in groups:
    exact = [100 * Decimal(a) / n for a in (nr, np)]
    rounded = [str(a.quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)) for a in exact]
    assert rounded == print_pct
    data.append({
        "group": name,
        "group_size": n,
        "age_range_years_published": ages,
        "crude_event_numerators_recurrence_progression": [nr, np],
        "published_percent_recurrence_progression": print_pct,
        "replayed_percent_recurrence_progression": rounded,
        "median_recurrence_months_both_languages": recur,
        "median_progression_months_both_languages": prog,
        "progression_population_label_chinese": "patients with recurrence within that group",
        "progression_population_label_english": "that group; recurrence-subset qualifier not stated",
    })
print(json.dumps({"doi": "10.3760/cma.j.cn112152-20190809-00511",
                  "published_group_total": sum(x[1] for x in groups), "groups": data},
                 ensure_ascii=False, indent=2))
