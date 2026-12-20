"""R144. Offline checks of published aggregate statistics (standard library)."""
from fractions import Fraction as F
from math import ceil, comb, erfc, log, sqrt
from statistics import NormalDist
import json


Z95 = NormalDist().inv_cdf(.975)
LIMIT95 = Z95**2


def out(x):
    return round(float(x), 12)


def interval(token):
    exact = F(token)
    places = len(token.partition(".")[2])
    half = F(1, 2*10**places)
    return float(exact-half), float(exact+half)


def cox(h, l, u, p, deaths):
    hmin, hmax = interval(h)
    lmin, _ = interval(l)
    _, umax = interval(u)
    _, pmax = interval(p)
    step_l = log(hmax/lmin)
    step_u = log(umax/hmin)
    width_cap, hi_cap, lo_cap = log(umax/lmin)/(2*Z95), step_u/Z95, step_l/Z95
    se_cap = min(width_cap, hi_cap, lo_cap)
    event_floor = ceil(4/se_cap**2)
    se_floor = 2/sqrt(deaths)
    max_beta = max(abs(log(hmin)), abs(log(hmax)))
    p_floor = erfc(max_beta*sqrt(deaths/8))
    profile_min = min(deaths*step_l**2/4, deaths*step_u**2/4)
    return {
        "printed": {"hr": h, "ci": [l, u], "p": p},
        "events_limit": deaths,
        "se_from_printed_width": out(log(float(u)/float(l))/(2*Z95)),
        "se_caps_rounding_width_upper_lower": [out(width_cap), out(hi_cap), out(lo_cap)],
        "se_cap": out(se_cap),
        "se_floor": out(se_floor),
        "min_events_for_ordinary_wald_ci": event_floor,
        "wald_ci_necessary_budget_passes": deaths >= event_floor,
        "lr_profile_statistic_cap_upper_endpoint": out(deaths*step_u**2/4),
        "lr_profile_statistic_cap_lower_endpoint": out(deaths*step_l**2/4),
        "lr_profile_ci_necessary_budget_passes": profile_min >= LIMIT95,
        "p_floor_ordinary_wald_or_lr": out(p_floor),
        "printed_p_rounding_upper": out(pmax),
        "p_necessary_budget_passes": p_floor <= pmax,
    }


def paired(a, b):
    n = a + b
    return min(1, 2*F(sum(comb(n,j) for j in range(min(a,b)+1)),2**n))


def binom_tail_at_least(n, k, p):
    return sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(k,n+1))


def lower_cp(n, k):
    if k == 0:
        return 0.0
    lo, hi = 0.0, 1.0
    for _ in range(90):
        mid = (lo+hi)/2
        if binom_tail_at_least(n,k,mid) < .025:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def clopper_pearson(n,k):
    return [out(100*lower_cp(n,k)), out(100*(1-lower_cp(n,n-k)))]


def pct(x, n):
    return out(100*F(x,n))


def rounded_matches_one_decimal(x, n, pct_printed):
    # Exact comparison with a half-ulp rounding window.
    target = F(pct_printed)
    return target-F(1,20) <= 100*F(x,n) < target+F(1,20)


focus = {
    "zhong_side_table3": cox(".793",".432","1.457",".46",13),
    "li_nodes": cox("2.89","1.03","8.12",".044",14),
    "li_adjuvant_chemotherapy": cox(".31",".11",".86",".024",14),
    "li_lymphovascular_invasion": cox("2.41",".88","6.61",".087",14),
}
control = {
    "zhong_histology_table3": cox("3.144","1.099","8.991",".03",18),
    "zhong_stage_table3": cox("5.047","1.098","23.200",".04",15),
    "li_stage": cox("3.42","1.12","10.45",".031",14),
    "li_small_cell_proportion_gt50": cox("3.67","1.18","11.38",".025",14),
}
events_needed = [r["min_events_for_ordinary_wald_ci"] for r in focus.values()]
assert events_needed == [42,15,15,16]
assert all(not r["wald_ci_necessary_budget_passes"] and
           not r["lr_profile_ci_necessary_budget_passes"] and
           not r["p_necessary_budget_passes"] for r in focus.values())
assert all(r["wald_ci_necessary_budget_passes"] for r in control.values())
early_pct = [(num, den) for den in range(1,14) for num in range(den+1)
             if rounded_matches_one_decimal(num,den,"9.4")]
denominator_options = [n for n in range(8,33)
    if rounded_matches_one_decimal(3,n,"9.4") and rounded_matches_one_decimal(8,n,"25.0")]
assert early_pct == [] and denominator_options == [32]
mcnemar = [paired(a,b) for a,b in [(10,0),(21,0),(4,1)]]
assert mcnemar == [F(1,512), F(1,1048576), F(3,8)]
result = {
    "z95": out(Z95), "chi2_1_95": out(LIMIT95),
    "cox_focus": focus, "cox_controls": control,
    "zhong_total_32_death_counterfactual": cox(".793",".432","1.457",".46",32),
    "pooling_and_nodal_denominators": {
        "peking_local_plus_published": [4,28], "cited_source_reports": 24, "total": 32,
        "side_available": 25,
        "table2_nodes": {"known": 28, "positive": 8, "percent": pct(8,28)},
        "results_text_nodes": {"stated_base": 28, "positive": 4, "percent": pct(4,28)},
        "table3_nodes": {"analysis_summed_n": 24, "positive": 4, "percent": pct(4,24)},
        "denominator_control_rnu": {"numerator": 25, "type_known_percent": pct(25,29),
                                   "full_cohort_percent": pct(25,32)},
    },
    "propagation": {
        "cohort": 32, "early_stage_known": 9, "stage_missing": 4,
        "published_full_numerators": [3,8], "full_percentages": [pct(3,32),pct(8,32)],
        "early_integer_9_4_percent_options_through_base_13": len(early_pct),
        "shared_denominators_through_all_32_for_3_and_8": denominator_options,
    },
    "li_paired_positive_controls": {
        "n_pairs":27,
        "exact_McNemar": [out(q) for q in mcnemar],
        "26_of_27_percentage": pct(26,27),
        "26_of_27_Clopper_Pearson95_percentage": clopper_pearson(27,26),
    },
    "yan_scope": {"overall":10, "node_assessed":6, "known_positive":6,
                  "observed_over_total_pct":pct(6,10), "positive_in_assessed_pct":pct(6,6)},
    "early_and_final_pooled_shared_fingerprint": {
        "known_public_versions":["2016 AB183","2020 final abstract"],
        "shared_report_count":55, "shared_case_count":76, "shared_medians_months_os_css":[14,15],
        "shared_hr_p":[[3.228,.005],[6.249,.035],[3.332,.004],[7.784,.025]],
        "exact_fields_manual_check":12,
    },
}
print(json.dumps(result, ensure_ascii=False, sort_keys=True, indent=2))
