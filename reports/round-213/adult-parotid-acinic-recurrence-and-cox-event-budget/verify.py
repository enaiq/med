"""Audit published adult acinic-cell carcinoma aggregate results; Python 3 stdlib."""
from json import dumps
from math import ceil, erfc, log, sqrt
from statistics import NormalDist

N_ZZ, N_DM, N_IPN_KNOWN, N_IPN_POS = 144, 19, 107, 34
EPS = 0.0005
NORMAL = NormalDist()
Z95 = NORMAL.inv_cdf(.975)
RECORDS = {
    "intraparotid_node": (1.854, 1.061, 4.144, ".011"),
    "high_grade_transformation": (4.219, 1.948, 15.553, "<.001")
}

def cox_replay(h, a, b, printed_p, n_event_cap=N_DM):
    center = sqrt(a*b)
    center_lo = sqrt((a-EPS)*(b-EPS))
    center_hi = sqrt((a+EPS)*(b+EPS))
    h_lo,h_hi=h-EPS,h+EPS
    max_width=log((b+EPS)/(a-EPS))
    se95=log(b/a)/(2*Z95)
    se95_max=max_width/(2*Z95)
    beta_max=log(h_hi)
    se_model_lower=2/sqrt(n_event_cap)
    normal_z_coverage_upper=max_width/(2*se_model_lower)
    least_significant_allowed_p=0.0115 if printed_p==".011" else 0.001
    z_required=NORMAL.inv_cdf(1-least_significant_allowed_p/2)
    return {
        "printed_hr":h,"printed_bracket":[a,b],"printed_p":printed_p,
        "geometric_center":center,
        "geometric_center_print_rounding_envelope":[center_lo,center_hi],
        "hr_rounding_envelope":[h_lo,h_hi],
        "center_and_point_intersect":max(center_lo,h_lo)<=min(center_hi,h_hi),
        "max_log_bracket_width_including_rounding":max_width,
        "model_se_lower_bound_if_binary_and_at_most_19_events":se_model_lower,
        "ordinary_log_Wald_95_ci_width_se":se95,
        "max_Wald_95_ci_width_se_allowing_rounding":se95_max,
        "min_events_if_same_binary_term_and_95_log_Wald_bracket":ceil(4/se95_max**2),
        "max_symmetric_normal_bracket_coverage_given_model_bound":2*NORMAL.cdf(normal_z_coverage_upper)-1,
        "min_two_sided_ordinary_Wald_p_given_event_cap_and_hr_rounding":erfc(beta_max/se_model_lower/sqrt(2)),
        "min_events_if_p_is_ordinary_2s_model_Wald_and_same_reported_hr":ceil(4*(z_required/beta_max)**2),
    }

R=9
printed_a, printed_b, printed_m, printed_sd=4.0,361.0,53.1,69.2
rounded_a_hi,rounded_b_lo=printed_a+.5,printed_b-.5
r_nominal=printed_b-printed_a
r_restrictive=rounded_b_lo-rounded_a_hi
median_hi=printed_m+.05

# For any mean, the extremes incur at least range^2/2 in SSE.
# Median bound: once mu > median_hi, at least four other times besides
# the minimum lie at or below median_hi in an odd sample of nine.
sse_anchor_center=(rounded_a_hi+rounded_b_lo+4*median_hi)/6
sse_median=(rounded_a_hi-sse_anchor_center)**2+(rounded_b_lo-sse_anchor_center)**2+4*(median_hi-sse_anchor_center)**2
assert rounded_a_hi < median_hi < sse_anchor_center < rounded_b_lo

data={
    "zhengzhou_adult144":{
        "cohort_n":N_ZZ,"age_range":[26,76],"reported_event_cap":N_DM,
        "known_IPN_profiles":[N_IPN_KNOWN,N_IPN_POS],
        "ipn_positive_pct_known":100*N_IPN_POS/N_IPN_KNOWN,
        "ipn_positive_pct_overall_as_different_denominator":100*N_IPN_POS/N_ZZ,
        "eligibility_followup_years":5,
        "reported_observation_range_months":[16,211],
        "descriptive_clock_gap_if_identical":5*12-16,
        "nominal_dmc_10yr_pct":86,
        "ordinary_dmc_event_diagnostics":{k:cox_replay(*v) for k,v in RECORDS.items()}
    },
    "italian_adult81":{
        "all_followup_n":81,
        "all_followup_printed_range_months":[4,361],
        "first_recurrence_n":R,
        "first_recurrence_printed_range_median_sd":[printed_a,printed_b,printed_m,printed_sd],
        "ordinary_sd_lower_exact_endpoints_population":r_nominal/sqrt(2*R),
        "ordinary_sd_lower_exact_endpoints_sample":r_nominal/sqrt(2*(R-1)),
        "ordinary_sd_lower_rounded_endpoints_population":r_restrictive/sqrt(2*R),
        "ordinary_sd_lower_rounded_endpoints_sample":r_restrictive/sqrt(2*(R-1)),
        "max_possible_printed_sd_after_rounding":printed_sd+.05,
        "min_n_for_rounded_range_and_printed_ordinary_population_sd":ceil(r_restrictive**2/(2*(printed_sd+.05)**2)),
        "min_n_for_rounded_range_and_printed_ordinary_sample_sd":1+ceil(r_restrictive**2/(2*(printed_sd+.05)**2)),
        "ordinary_sd_lower_including_median_population":sqrt(sse_median/R),
        "ordinary_sd_lower_including_median_sample":sqrt(sse_median/(R-1)),
    }
}
p=data["zhengzhou_adult144"]["ordinary_dmc_event_diagnostics"]["intraparotid_node"]
assert p["min_events_if_same_binary_term_and_95_log_Wald_bracket"]==34
assert not p["center_and_point_intersect"]
assert data["italian_adult81"]["ordinary_sd_lower_rounded_endpoints_population"] > printed_sd+.05
assert data["italian_adult81"]["ordinary_sd_lower_including_median_population"] > data["italian_adult81"]["ordinary_sd_lower_rounded_endpoints_population"]
print(dumps(data,indent=2,ensure_ascii=False))
