#!/usr/bin/env python3
"""R202 reproduction using only public paper aggregates (Python stdlib)."""
from math import erfc, exp, gamma, sqrt
import json

# Zhengzhou original paper Table 1, rounded as published.
TABLE_1 = [
    ("age",              2, "1.673", "0.196"),
    ("laterality",       2, "0.562", "0.453"),
    ("ldh",              2, "4.489", "0.175"),
    ("adrenal_function", 2, "6.152", "0.018"),
    ("pathology",        5, "4.836", "0.305"),
    ("b_symptoms",       2, "4.680", "0.031"),
]

def chi2_sf(x, df):
    """Integer degrees: Q(1/2,z), Q(1,z), and upward recurrence."""
    z = x / 2
    start = 1 if df % 2 else 2
    p = erfc(sqrt(z)) if start == 1 else exp(-z)
    for d in range(start, df, 2):
        a = d / 2
        p += exp(-z) * z**a / gamma(a + 1)
    return p

def rounded_range(s):
    """Widened closed envelope of rounding to the last printed digit."""
    v = float(s)
    eps = 0.5 * 10 ** (-len(s.split(".")[1]))
    return [v - eps, v + eps]

def compatible(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])

def record(row):
    name, k, chi, p = row
    xlo,xhi = rounded_range(chi)
    print_p = rounded_range(p)
    df = k - 1
    ps = {
        str(d): [chi2_sf(xhi, d), chi2_sf(xlo, d)]
        for d in range(1, 5)
    }
    return {
        "row": name, "levels_as_printed":k, "standard_df":df,
        "published_chi2":float(chi), "published_p":float(p),
        "standard_upper_tail_at_published_chi2":chi2_sf(float(chi),df),
        "p_envelope_df1_to_df4":ps, "published_p_envelope":print_p,
        "standard_envelopes_intersect":compatible(ps[str(df)],print_p),
    }

rows = [record(x) for x in TABLE_1]
assert [r["standard_envelopes_intersect"] for r in rows] == [True, True, False, False, True, True]
brackets = {"ldh": (2, 3), "adrenal_function": (1, 2)}
for r in rows:
    if r["row"] in brackets:
        lower, upper = brackets[r["row"]]
        e=r["p_envelope_df1_to_df4"]
        published=r["published_p_envelope"]
        assert e[str(lower)][1] < published[0] < published[1] < e[str(upper)][0]
        # Chi-square survival at a fixed positive statistic increases in df.
        r["integer_df_adjacent_bracket"] = [lower,upper]

n = 28
at_most_60 = 10
over_60 = 18
dlbcl = 22
assert at_most_60 + over_60 == n
median_ranks = [n//2,n//2+1]
assert all(x > at_most_60 for x in median_ranks)
assert dlbcl < n

l = {"groups": [{"inputs": [14,8], "analysis_n":22}, {"adrenal_primary_dlbcl":22, "pal_cohort_n":28}]}
assert sum(l["groups"][0]["inputs"]) == l["groups"][0]["analysis_n"]
l["dlbcl_percent_of_pal"] = 100*dlbcl/n
l["gcb_split_percent_of_dlbcl"] = [100*v/dlbcl for v in l["groups"][0]["inputs"]]
print(json.dumps({
    "table_1":rows,
    "age_order":{
        "cohort_n":n,"printed_cutoff_years":60,"printed_median_years":60,
        "count_at_most_cutoff":at_most_60,"count_over_cutoff":over_60,
        "ranks_defining_even_sample_median":median_ranks,
        "minimum_median_if_age_in_integer_years":61,
    },
    "zhengzhou_histology_denominators":l,
    "citation_values_as_printed_in_both_sources":{
        "os_5_year_percent":19.17,"os_10_year_percent":3.33,
        "upstream_seer_dlbcl_n":136,
    }
},sort_keys=True,indent=2))
