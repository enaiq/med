"""Reproduce only the officially published group-level text and arithmetic."""
from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path

a = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
p, c = a["adult_paper"], a["citation"]

def pct(k, n, places):
    return str((Decimal(100) * Decimal(k) / Decimal(n)).quantize(Decimal(places), rounding=ROUND_HALF_UP))

n = p["sample_count"]
k = p["status_count"]
m = p["status_other_count"]
u, v = p["print_results_pct"], p["print_discussion_pct"]
assert k + m == n and c["selected_n"] + c["comparison_n"] == c["consultation_n"]
result = {
    "same_published_status": {
        "common_population_count": n,
        "common_status_count": k,
        "printed_results_pct": u,
        "printed_discussion_pct": v,
        "calculated_pct_6dp": pct(k, n, "0.000001"),
        "calculated_pct_1dp": pct(k, n, "0.1"),
        "calculated_matches_results_print": pct(k, n, "0.1") == u,
        "calculated_matches_discussion_print": pct(k, n, "0.1") == v,
        "difference_between_prints_percentage_points": str(abs(Decimal(v) - Decimal(u))),
        "complement_count": m,
        "complement_pct_6dp": pct(m, n, "0.000001"),
        "complement_pct_1dp": pct(m, n, "0.1"),
        "complement_matches_print": pct(m, n, "0.1") == p["print_complement_pct"],
        "status_counts_sum": k + m,
    },
    "citation_labels": c,
    "consultation_counts_sum": c["selected_n"] + c["comparison_n"],
}
print(json.dumps(result, ensure_ascii=False, indent=2))
