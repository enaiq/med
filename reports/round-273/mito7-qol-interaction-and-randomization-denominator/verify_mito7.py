from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path

try:
    evidence = INPUT
except NameError:
    evidence = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

t = evidence["trial"]
m = t["modified_itt"]
q = t["quality_of_life"]
n_base = sum(q["questionnaire_baseline_availability_by_group"])
assert t["enrolled"] - t["withdrew_immediately_after_randomisation"] == sum(m["by_group"]) == m["total"]
assert all(a <= b for a, b in zip(q["questionnaire_baseline_availability_by_group"], m["by_group"]))
assert n_base == 609 == evidence["sources"]["independent_review"]["qol_participant_count_reported"]
coverage = Decimal(100) * n_base / m["total"]
assert coverage.quantize(Decimal("1"), rounding=ROUND_HALF_UP) == q["rounded_coverage_percent_reported"]
print(f"Baseline questionnaires: {n_base}/{m['total']} ({coverage:.1f}%).")
print(f"Enrollment {t['enrolled']}; post-randomization withdrawal {t['withdrew_immediately_after_randomisation']}; modified ITT {m['total']}.")
print(f"QoL interaction P<{q['published_p_threshold']}; separate PFS P={t['pfs']['p']}.")
