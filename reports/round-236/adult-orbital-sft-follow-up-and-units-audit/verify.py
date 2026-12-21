#!/usr/bin/env python3
"""Replay publication-calendar bounds and the denominators printed in two papers."""
from datetime import date
from fractions import Fraction as F
from json import dumps
from math import ceil

window_first = date(2003, 1, 1)
article_day = date(2021, 1, 26)
calendar_reference = date(2021, 1, 1)
calendar_months = (calendar_reference.year-window_first.year)*12 + calendar_reference.month-window_first.month
extra_days = (article_day - calendar_reference).days
ordinary_elapsed_days = (article_day-window_first).days
assert (calendar_months, extra_days, ordinary_elapsed_days) == (216, 25, 6600)

published_upper_months = 228
gregorian_mean_days_per_month = F(146097,4800)
round_half_month = F(1,2)
lower_months = published_upper_months - round_half_month
min_net_days_from_printed_upper = ceil(lower_months*gregorian_mean_days_per_month)
min_extra_days = min_net_days_from_printed_upper - ordinary_elapsed_days
assert min_extra_days == 325
assert (ordinary_elapsed_days+1)/gregorian_mean_days_per_month < lower_months
assert published_upper_months-calendar_months == 12

adult_yang = F(10, 16)
per_episode_yang_a = F(10,12)
per_episode_yang_b = F(3,17)
per_episode_yang_all = F(13,29)
adult_ren = F(2,13)
assert round(100*adult_yang,1) == F("62.5")
assert round(100*per_episode_yang_a,1) == F("83.3")
assert round(100*per_episode_yang_b,1) == F("17.6")
assert round(100*per_episode_yang_all,1) == F("44.8")
assert round(100*adult_ren,1) == F("15.4")
assert 10+3 == 13 and 12+17 == 29

print(dumps({
 "publication_calendar_conditional":{
   "earliest_center_window": str(window_first), "publication_latest_cutoff": str(article_day),
   "published_followup_summary_months": [74,8,228], 
   "max_calendar_months": calendar_months, "plus_calendar_days": extra_days,
   "max_elapsed_days": ordinary_elapsed_days,
   "calendar_year_conversion_mean_month_days": float(gregorian_mean_days_per_month),
   "max_elapsed_mean_months": float(ordinary_elapsed_days/gregorian_mean_days_per_month),
   "if_both_calendar_endpoints_counted_mean_months": float((ordinary_elapsed_days+1)/gregorian_mean_days_per_month),
   "nearest_integer_months_lower_edge": float(lower_months),
   "minimum_extra_elapsed_days_to_reach_lower_edge": min_extra_days},
 "denominator_groups":{
 "yang_any_recurrence_per_person":{"counts":[10,16],"percent":float(100*adult_yang)},
 "yang_source_stratum_a_per_episode":{"counts":[10,12],"percent":float(100*per_episode_yang_a)},
 "yang_source_stratum_b_per_episode":{"counts":[3,17],"percent":float(100*per_episode_yang_b)},
 "yang_all_per_episode":{"counts":[13,29],"percent":float(100*per_episode_yang_all)},
 "ren_any_recurrence_separate_cohort":{"counts":[2,13],"percent":float(100*adult_ren),
                                     "published_age_range_years":[19,72]}}
},indent=2))
