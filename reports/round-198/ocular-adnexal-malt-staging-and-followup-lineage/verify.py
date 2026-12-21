"""R198 public aggregate staging-label and calendar checks; Python standard library."""
from functools import lru_cache
from fractions import Fraction as F
import json


@lru_cache(None)
def km_factors(n):
    """Event-or-censor continuation from n at risk, with optional stopping."""
    if n == 0:
        return frozenset({F(1)})
    smaller = km_factors(n-1)
    return frozenset({F(1)} | set(smaller) | {F(n-1,n)*s for s in smaller})


groups_cjk = ("N0", "Ann Arbor I", ">=N1", "Ann Arbor >=II")
groups_eng = ("N0", ">=N1", "Ann Arbor I", "Ann Arbor >=II")
values = tuple(F(s) for s in ("79.6", "78.1", "0", "0"))
cn, en = dict(zip(groups_cjk, values)), dict(zip(groups_eng, values))
changes = [x for x in groups_cjk if cn[x] != en[x]]
assert changes == ["Ann Arbor I", ">=N1"]

nplus_poss = sorted(km_factors(3))
assert nplus_poss == [F(0), F(1,3), F(1,2), F(2,3), F(1)]
first_event_upper = max(x for x in nplus_poss if x < 1)
p_ne_lower, p_ne_upper = F("78.05"), F("78.15")
matches = [float(100 * x) for x in nplus_poss if p_ne_lower <= 100*x < p_ne_upper]
assert not matches
ann_sizes = (72, 2)
min_positive = [float(F(100, x)) for x in ann_sizes]
assert all(x > .5 for x in min_positive)

pfs_event_total, local, systemic = 19, 12, 8
overlap_min = local + systemic - pfs_event_total
assert overlap_min == 1

def months_between(a, b):
    ya, ma = a
    yb, mb = b
    return 12*(yb-ya)+mb-ma

earliest, meeting_end, followup_end, article_end = (2008,4), (2021,8), (2021,10), (2021,12)
assert months_between(followup_end, article_end) == 2
assert months_between(meeting_end, article_end) == 4
assert months_between(meeting_end, followup_end) == 2
assert months_between(earliest, followup_end) >= 156

output = {
    "tianjin": {
        "cjk_label_to_3_year_pfs_pct": {k:float(v) for k,v in cn.items()},
        "english_label_to_3_year_pfs_pct": {k:float(v) for k,v in en.items()},
        "label_changes": changes,
        "N_ge_1_count": 3,
        "possible_equal_weight_km_pct_without_delayed_entry_for_n_3": [
            float(100*x) for x in nplus_poss],
        "printed_78_1_lower_pct": float(p_ne_lower),
        "max_nonflat_for_n_3_pct": float(100*first_event_upper),
        "min_gap_pct_points": float(p_ne_lower - 100*first_event_upper),
        "solutions_in_78_1_rounding_window": matches,
        "ann_arbor_1_2_published_counts": list(ann_sizes),
        "ann_arbor_positive_km_lower_bounds_pct": min_positive,
        "pooled_printed_3_year_pfs_pct": 75.6,
        "if_both_complete_disjoint_strata_km_zero_pooled_km_ceiling_pct": 0,
        "progression_or_relapse_members": pfs_event_total,
        "minimum_local_systemic_overlap_if_subsets": overlap_min
    },
    "tongren": {
        "common_published_total_and_split": [166, 52, 114],
        "conference_window_end_year_month": list(meeting_end),
        "journal_followup_end_year_month": list(followup_end),
        "journal_eligibility_window_end_year_month": list(article_end),
        "month_index_difference_followup_to_end_of_window": months_between(followup_end, article_end),
        "month_index_difference_conference_to_end_of_window": months_between(meeting_end, article_end),
        "month_index_difference_conference_to_followup": months_between(meeting_end, followup_end)
    }
}
print(json.dumps(output, ensure_ascii=False, indent=2))
