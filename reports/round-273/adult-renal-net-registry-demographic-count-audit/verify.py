"""Reproduce the paper's printed aggregate counts, without patient data."""
import json
from fractions import Fraction as F

N = 166


def pct(n, d=N):
    return float(F(100 * n, d))


def rounded_count_candidates(display, d=N):
    p = F(display)
    delta = F(1, 20)  # one decimal, percent points
    return [n for n in range(d + 1) if p - delta <= F(100 * n, d) < p + delta]


age = {"counts": [48, 118], "printed_pct": [18.9, 71.1]}
sex = {"counts": [85, 91], "printed_pct": [51.2, 48.8]}
for rows in (age, sex):
    rows.update(
        count_total=sum(rows["counts"]),
        printed_pct_total=sum(rows["printed_pct"]),
        percent_replayed_at_166=[round(pct(n), 6) for n in rows["counts"]],
        integer_count_candidates_for_printed_pct=[
            rounded_count_candidates(str(p)) for p in rows["printed_pct"]
        ],
    )
assert age["integer_count_candidates_for_printed_pct"] == [[], [118]]
assert sex["integer_count_candidates_for_printed_pct"] == [[85], [81]]
assert age["count_total"] == N and sex["count_total"] == N + 10
result = {
    "adult_seer_nen_kidney_and_renal_pelvis_total": N,
    "table2_age_below50_and_at_least50": age,
    "table2_sex_male_and_female": sex,
    "table3_reported_pools": {
        "renal_parenchyma": 154,
        "renal_pelvis": 12,
        "all_sites_NET_G1": 56,
        "all_sites_NET_G2": 2,
    },
    "adult_domestic_scope_controls": {
        "fudan_primary_renal_nen": {"n": 8, "age_range": [42, 72], "wd_g1": 3,
                                    "wd_g2": 3, "poorly_differentiated": 2},
        "zunyi_renal_parenchyma_wdnet": {"n": 4, "age_range": [45, 63]},
    },
}
print(json.dumps(result, ensure_ascii=False, indent=2))
