#!/usr/bin/env python3
"""Recompute only public article aggregates. No patient input or network."""
from fractions import Fraction as F
from math import ceil, comb, erfc, exp, lgamma, log, sqrt
import json

def pct(num, den):
    return float(F(100 * num, den))

def fs(x):
    return {"fraction": str(x), "value": float(x)}

def exact_2x2(m):
    a, b, c, d = (v for row in m for v in row)
    n, r, s = a+b+c+d, a+b, a+c
    support = range(max(0, r+s-n), min(r, s)+1)
    pmf = {x: F(comb(s, x)*comb(n-s, r-x), comb(n, r)) for x in support}
    lower = sum((v for x, v in pmf.items() if x <= a), F(0))
    upper = sum((v for x, v in pmf.items() if x >= a), F(0))
    two = sum((v for v in pmf.values() if v <= pmf[a]), F(0))
    expected = F((a+b)*(a+c)+(c+d)*(b+d), n*n)
    kappa = (F(a+d, n)-expected)/(1-expected)
    disc = b+c
    mc = min(F(1), F(2*sum(comb(disc,i) for i in range(min(b,c)+1)), 2**disc))
    return {"n": n, "fisher_probability_ordered": fs(two),
            "fisher_double_small_tail": fs(min(F(1), 2*min(lower,upper))),
            "cohen_kappa": fs(kappa), "mcnemar_exact": fs(mc)}

def chi2_tail_df11(w):
    y = w/2
    ans = erfc(sqrt(y))
    for i in range(5):
        s = i+0.5
        ans += exp(s*log(y)-y-lgamma(s+1))
    return ans

def wald_2s(b, se):
    return erfc(abs(b)/se/sqrt(2))

def stage(beta_milli, se_milli, printed_hr, printed_ci, printed_p, pair_deaths):
    # Max SE compatible with three-place rounding, bounded using fractions.
    se_max = F(2*se_milli+1,2000)
    beta_max = F(2*beta_milli+1,2000)
    var_min = sum((1/F(d) for d in pair_deaths), F(0))
    generic_budget = ceil(4/se_max**2)
    lower = sqrt(float(var_min))
    return {"reported_beta": beta_milli/1000, "reported_se": se_milli/1000,
            "reported_hr": printed_hr, "reported_95ci": printed_ci, "reported_p": printed_p,
            "se_rounding_outer_upper": float(se_max),
            "minimum_event_count_from_se": generic_budget,
            "wald_p_recalculated_at_printed_beta_and_se": wald_2s(beta_milli,se_milli),
            "stage_margin_model_based_se_lower": lower,
            "stage_margin_wald_p_lower_at_printed_beta_rounding_outer_upper": wald_2s(float(beta_max),lower)}

n, deaths, relapse, levels = 79, 4, 12, 12
# Published death margins at the FIGO-factor level, not at rare-subtype level.
loose_se = 2/sqrt(deaths)
by_stage = {
    "II_vs_I": stage(714,651,2.042,[0.570,7.321],0.273,[1,1]),
    "III_or_IV_vs_I": stage(1734,583,5.665,[1.808,17.746],0.003,[2,1])
}
ct = exact_2x2([[0,3],[2,12]])
mri = exact_2x2([[5,11],[1,43]])
m = (n+1)//2
km = {str(d):fs(F(m-d,m)) for d in (relapse,relapse+deaths)}

assert [x["minimum_event_count_from_se"] for x in by_stage.values()] == [10,12]
assert [round(x["wald_p_recalculated_at_printed_beta_and_se"],3) for x in by_stage.values()] == [0.273,0.003]
assert loose_se == 1 and levels-deaths == 8
assert [round(chi2_tail_df11(v),3) for v in (18.434,18.611)] == [0.072,0.068]
assert ct["fisher_probability_ordered"]["fraction"] == "1"
assert ct["cohen_kappa"]["fraction"] == "-12/73"
assert mri["cohen_kappa"]["fraction"] == "17/47"
assert round(mri["fisher_probability_ordered"]["value"],3) == 0.004
assert round(mri["fisher_double_small_tail"]["value"],3) == 0.008
assert mri["mcnemar_exact"]["fraction"] == "13/2048"
assert km["16"]["fraction"] == "3/5"
assert sum((30,44,25)) == 99
assert sum((12,24,10)) == 46 and sum((24,41,24)) == 89

result = {
    "liu_2026": {
        "cohort_n": n, "deaths_reported": deaths, "recurrences_reported": relapse,
        "death_percent_recalculated": pct(deaths,n), "recurrence_percent_recalculated": pct(relapse,n),
        "model_based_binary_indicator_se_lower_for_reported_death_budget": loose_se,
        "univariate_stage_contrasts": by_stage,
        "pathology_levels": levels, "contrasts_printed": levels-1,
        "minimum_zero_death_levels_if_same_mortality_terminus": levels-deaths,
        "omnibus_pathology_wald_recalculated": {
             "table4_18.434_df11": chi2_tail_df11(18.434),
             "table5_18.611_df11": chi2_tail_df11(18.611)},
        "ct_table2": {"printed_fisher": 1.0, "printed_kappa": -0.164, **ct},
        "mri_table3": {"printed_fisher": 0.032, "printed_kappa": 0.362, **mri},
        "dfs_conditional_bound": {
             "common_threshold_months":20, "median_observation_n_at_least":m,
             "reported_dfs_at_12_months":0.882,
             "conditional_km_lower_by_event_cap_at_common_threshold":km}
    },
    "he_2024": {
        "n_after_review_and_local_report":28,"recurrence_or_metastasis_evaluable":21,
        "events":6,"evaluable_percent":pct(6,21),
        "all_28_crude_percent_missing_outcome_envelope":[pct(6,28),pct(13,28)]},
    "pors_2021_control": {
        "n_ma_cervix":30,"n_mla_endometrium":44,"n_mla_ovary":25,
        "cervical_ma_recurrence_n":24,"cervical_ma_recurrence_events":12,
        "cervical_ma_five_year_dss_n":26,"cervical_ma_five_year_dss_published":0.74}
}
print(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False))
