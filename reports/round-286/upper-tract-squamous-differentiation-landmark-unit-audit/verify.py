#!/usr/bin/env python3
"""Check the incompatible time-unit labels in the published aggregate text."""
import json

landmark_months = 25
discussion_years = 25
discussion_in_months = 12 * discussion_years
full_cohort_followup_months = {"minimum": 2, "median": 50, "maximum": 150}
group_n = {"presence_of_squamous_differentiation": 101, "pure_UTUC": 669}
assert sum(group_n.values()) == 770
assert landmark_months <= full_cohort_followup_months["maximum"] < discussion_in_months
print(json.dumps({
    "doi": "10.21037/atm.2019.07.31",
    "publication_scope": "primary upper-tract urothelial carcinoma",
    "comparison_group_counts": group_n, "whole_cohort_n": sum(group_n.values()),
    "whole_cohort_followup_months": full_cohort_followup_months,
    "early_stage_high_grade_results": {"landmark_months": landmark_months, "printed_p": ".045"},
    "early_stage_high_grade_discussion": {"printed_years": discussion_years,
                                          "converted_months": discussion_in_months},
    "when_a_common_followup_clock_is_assumed": {
        "discussion_to_results_time_ratio": discussion_in_months // landmark_months,
        "discussion_time_minus_full_cohort_max_months": discussion_in_months - full_cohort_followup_months["maximum"],
    },
}, indent=2))
