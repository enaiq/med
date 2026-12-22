from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import json

x = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
n = x["table_1_counts"]
e = dict(x["results_deaths"])
assert n["female"] + n["male"] == n["total"]
e["total"] = e["female"] + e["male"]
out = {}
for role in ("female", "male", "total"):
    pct = Decimal(100) * e[role] / n[role]
    nearest_tenth = pct.quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)
    printed = x["results_percentage_printed"][role]
    out[role] = {
        "deaths": e[role], "full_table_1_denominator": n[role],
        "crude_pct_full_denominator": str(pct.quantize(Decimal("0.000001"), rounding=ROUND_HALF_UP)),
        "nearest_tenth_pct_no_double_rounding": str(nearest_tenth),
        "printed_pct": printed,
        "printed_minus_unrounded_percentage_points": str((Decimal(printed)-pct).quantize(Decimal("0.000001"), rounding=ROUND_HALF_UP)),
        "printed_percent_reproduced": nearest_tenth == Decimal(printed),
    }
assert not out["female"]["printed_percent_reproduced"]
assert out["male"]["printed_percent_reproduced"] and out["total"]["printed_percent_reproduced"]
print(json.dumps(out, ensure_ascii=False, indent=2))
