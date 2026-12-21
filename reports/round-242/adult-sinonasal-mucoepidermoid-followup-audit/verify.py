"""Reproduce the conservative date and published group accounting checks."""
from datetime import date
import calendar
import json


def add_months(d, months):
    pos = d.year * 12 + d.month - 1 + months
    year, m = divmod(pos, 12)
    return date(year, m+1, min(d.day, calendar.monthrange(year, m+1)[1]))


earliest = date(2014, 1, 1)
publication = date(2024, 3, 1)
months = (publication.year-earliest.year)*12 + publication.month-earliest.month
if add_months(earliest, months) > publication:
    months -= 1
start_for_exact_reported_max = add_months(publication, -144)
assert months == 122 and add_months(earliest, months) == publication
assert start_for_exact_reported_max == date(2012, 3, 1)
assert 11+14+3+2 == 30 and 5+6 == 11

print(json.dumps({
    "calendar": {
        "conditional_latest_end_date": publication.isoformat(),
        "inclusive_earliest_possible_start_date": earliest.isoformat(),
        "calendar_duration_days": (publication-earliest).days,
        "whole_calendar_months_bound": months,
        "published_followup_months": {"minimum":24, "maximum":144, "mean":59, "median":48},
        "other_text_repeat_of_upper_endpoint_months":144,
        "nominal_max_minus_bound_months":144-months,
        "latest_start_for_exact_144_calendar_months_if_end_at_publication":
            start_for_exact_reported_max.isoformat(),
    },
    "group_counts": {
        "initial_labels_all_sites": 30,
        "final_MEC_both_origins": 11,
        "other_reclassified_count": 14+3+2,
        "all_final_MEC_ages_years": [31,82],
        "final_MEC_sinonasal_primary": 5,
        "final_MEC_nasopharyngeal_primary": 6,
        "published_followup_denominator_both_origins": 11,
    }
},indent=2,sort_keys=True))
