"""Cross-check published aggregate cohort and official public registration dates."""
from datetime import date
import json
from pathlib import Path

x = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
p, r = x["adult_paper"], x["official_registry"]
assert p["registration_id"] == r["registration_id"]
assert p["age_range_years"][0] >= 18
k = ["first_submitted", "first_submitted_meeting_qc", "first_posted"]
docs = [date.fromisoformat(r[key]) for key in k]
assert docs == sorted(docs)
month = p["reported_registration_month"]
out = {
    "same_registration_id": p["registration_id"],
    "article_registration_month": month,
    "same_id_public_registration_fields": {
        key: {
            "date": dt.isoformat(),
            "month": dt.isoformat()[:7],
            "appears_in_article_month": dt.isoformat()[:7] == month,
        } for key, dt in zip(k, docs)
    },
    "actual_study_start_separate_from_reg_dates": r["actual_study_start"],
    "actual_study_start_same_day_as_qc_milestone": r["actual_study_start"] == r["first_submitted_meeting_qc"],
    "article_adult_n": p["n"],
    "article_age_range_years": p["age_range_years"],
}
print(json.dumps(out, ensure_ascii=False, indent=2))
