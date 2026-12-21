"""R200: public clock labels and conditional Cox-table arithmetic."""
import json
import math
from fractions import Fraction as F

Z95 = 1.959963984540054

def wald_p(hr, lo, hi):
    sd = math.log(hi/lo)/(2*Z95)
    return sd, math.erfc(abs(math.log(hr))/(math.sqrt(2)*sd))


def conservative_wald_p_upper(hr, lo, hi, h=.005):
    """Outer interval: choose maximal log width and HR closest to unity."""
    h0 = min(max(hr-h, 1.), hr+h)
    return wald_p(h0, lo-h, hi+h)

# Dates here are observed labels in publications, not patient-level durations.
tcr_cohort = [719, 161]
followup_abstract_mo, followup_results_mo = 87, 111
os_results_mo = 87
assert sum(tcr_cohort) == 880
assert followup_results_mo-followup_abstract_mo == 24
assert os_results_mo == followup_abstract_mo

lo, hr, hi = .38, .54, .77
se, p = wald_p(hr, lo, hi)
se_hi, p_hi = conservative_wald_p_upper(hr, lo, hi)
printed_lower = F(15,2000)
assert p_hi < float(printed_lower)
stage_iv_se, stage_iv_p = wald_p(.94,.70,1.26)
assert round(stage_iv_p, 2) == .68
stage_iii_se, stage_iii_p = wald_p(.72,.39,1.32)
assert round(stage_iii_p, 2) == .29

output = {
    "liu_TCR_880": {
        "sample": sum(tcr_cohort),
        "published_component_group_counts": tcr_cohort,
        "abstract_median_followup_mo": followup_abstract_mo,
        "results_median_followup_mo": followup_results_mo,
        "results_median_OS_mo": os_results_mo,
        "median_followup_label_difference_mo": followup_results_mo-followup_abstract_mo,
        "results_median_OS_CI_mo": [72,105],
        "results_5_year_OS_pct": 65.4,
        "stage_unknown_multivariable_matched_OS": {
            "published_HR_CI": [hr, lo, hi],
            "published_P": .008,
            "printed_P_rounding_lower_edge": float(printed_lower),
            "central_Wald_SE": se,
            "central_Wald_P": p,
            "generous_Wald_SE_ceiling": se_hi,
            "generous_Wald_two_sided_P_ceiling": p_hi
        },
        "table3_adjacent_Wald_controls_stage_III_IV": [stage_iii_p,stage_iv_p]
    },
    "hu_50_primary_pulmonary_lymphoma": {
        "total_included": 50,
        "DLBCL_subset": 12,
        "followup_status_summary": [45,5],
        "DLBCL_fraction_pct_of_total": float(100*F(12,50)),
        "abstract_and_results_age_mean_label": [57.6,15.6],
        "discussion_age_median_label": [57.6,15.6]
    }
}
print(json.dumps(output, ensure_ascii=False, indent=2))
