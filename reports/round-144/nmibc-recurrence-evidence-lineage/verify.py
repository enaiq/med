#!/usr/bin/env python3
"""Offline reproduction from published aggregate text and tables; Python standard library."""
import argparse
import json
import math
from fractions import Fraction
from pathlib import Path

Z95 = 1.959963984540054
R = 0.0005

def wald(hr, lo, hi):
    se = math.log(hi / lo) / (2 * Z95)
    center = math.sqrt(lo * hi)
    return {
        "printed_point": hr, "ci_low": lo, "ci_high": hi,
        "log_wald_se": se, "ci_geometric_center": center,
        "p_from_ci_center": math.erfc(abs(math.log(center)) / (math.sqrt(2) * se)),
        "p_from_printed_point": math.erfc(abs(math.log(hr)) / (math.sqrt(2) * se)),
        "se_upper_after_rounding": math.log((hi + R) / (lo - R)) / (2 * Z95),
    }

def fisher_two_sided(a, n1, b, n2):
    total = a + b
    denom = math.comb(n1 + n2, total)
    mass = lambda x: math.comb(n1, x) * math.comb(n2, total-x)
    observed = mass(a)
    num = sum(mass(x) for x in range(max(0,total-n2), min(n1,total)+1) if mass(x) <= observed)
    return float(Fraction(num, denom))

def solve(x):
    a = x["nimbus"]; ex = a["reduced"]; ref = a["standard"]
    q = Fraction(ex["events"],ex["total"]); p = Fraction(ref["events"],ref["total"])
    rr = float(q / p); rd = float(q - p)
    h = a["hr_standard_over_reduced"]
    half = 0.5 * 10 ** (-a["hr_digits"])
    rrse = math.sqrt(1/ex["events"] - 1/ex["total"] + 1/ref["events"] - 1/ref["total"])
    nimbus = {
        "total_interim_check": ex["total"] + ref["total"],
        "event_total": ex["events"] + ref["events"],
        "reduced_crude_pct": 100 * float(q),
        "standard_crude_pct": 100 * float(p),
        "reduced_minus_standard_pp": 100 * rd,
        "crude_rr_reduced_over_standard": rr,
        "crude_rr_reduced_over_standard_log_wald_95": [math.exp(math.log(rr) - Z95*rrse),math.exp(math.log(rr) + Z95*rrse)],
        "crude_fisher_p": fisher_two_sided(ex["events"],ex["total"],ref["events"],ref["total"]),
        "standard_relative_hazard_decrease_pct": 100*(1-h),
        "reduced_over_standard_hr_from_reciprocal": 1/h,
        "reduced_relative_hazard_increase_pct": 100*(1/h - 1),
        "reduced_relative_hazard_increase_pct_rounding_envelope": [100*(1/(h+half)-1),100*(1/(h-half)-1)],
        "reciprocal_one_sided_lower": 1/a["upper_one_sided_hr"],
        "consensus_relative_increase_equivalent_hr": 1 + a["consensus_increase"],
        "additional_randomizations_after_interim_cut": a["recruitment_stop_n"]-a["interim_n"],
    }
    assert nimbus["total_interim_check"] == 345 and nimbus["event_total"] == 67
    assert q / p == Fraction(115,51) and q - p == Fraction(64,425)
    assert nimbus["reduced_relative_hazard_increase_pct_rounding_envelope"][0] > 60

    b = x["west_china"]
    t, pct = b["times_months"][-1],b["printed_rfs_pct"][-1]
    west = {
        "crude_recurrence_pct":100*b["events"]/b["n"],
        "crude_count_candidates_from_display":[i for i in range(b["n"]+1) if b["crude_print_pct"]-.05 <= 100*i/b["n"] < b["crude_print_pct"]+.05],
        "summed_risk_groups":sum(b["risk_groups"]),
        "last_month":t,
        "survival_at_last_month_lower_pct_after_rounding":pct-.05,
        "max_survival_at_last_month_if_printed_median_is_full_cohort_KM_pct":50,
        "separation_lower_percentage_points":pct-.05-50,
    }
    assert west["crude_count_candidates_from_display"] == [122]
    assert west["summed_risk_groups"] == b["n"]
    assert t > b["printed_median_rfs_months"] + .05
    assert all(i >= j for i,j in zip(b["printed_rfs_pct"],b["printed_rfs_pct"][1:]))

    c = x["sun_yat_sen"]
    cox = {}
    for name,hr,lo,up,pval in c["cox_print"]:
        cox[name] = {"printed_p":pval,**wald(hr,lo,up)}
    sex = cox["RFS 性别"]; stage = cox["PFS 分期"]
    required_lo = 4/(sex["se_upper_after_rounding"]**2)
    assert round(sex["p_from_ci_center"],3) == 0.480
    assert round(stage["ci_geometric_center"],3) == 0.716 and round(stage["p_from_ci_center"],3) == 0.316
    assert stage["printed_point"] + R < stage["ci_low"] - R
    assert math.ceil(required_lo) == 198 > c["rfs_events"]+c["overall_deaths"]
    assert round(cox["RFS 复发史分层：单因素"]["p_from_ci_center"],3) == 0.045
    assert round(cox["RFS 复发史分层：多因素"]["p_from_ci_center"],3) == 0.007
    assert round(cox["PFS 年龄：单因素"]["p_from_ci_center"],3) == 0.012
    pfs_a={row[0]:row[1:] for row in c["pfs_model_abstract"]}; pfs_b={row[0]:row[1:] for row in c["pfs_model_table3"]}
    common_models={i:{"abstract":pfs_a[i],"table3":pfs_b[i]} for i in sorted(set(pfs_a) & set(pfs_b)) if pfs_a[i]!=pfs_b[i]}
    clinical = {
        "cox_line_checks":cox,
        "stage_hr_vs_lower_ci_gap_min":stage["ci_low"]-R-stage["printed_point"]-R,
        "rfs_gender_se_min_for_88_unit_events":2/math.sqrt(c["rfs_events"]),
        "rfs_gender_se_min_even_after_adding_all_14_deaths":2/math.sqrt(c["rfs_events"]+c["overall_deaths"]),
        "rfs_gender_interval_low_bound_events_unrounded":required_lo,
        "rfs_gender_interval_min_integer_events":math.ceil(required_lo),
        "pfs_multivariate_shared_fields_changed":common_models,
        "pfs_covariates_in_abstract_only":sorted(set(pfs_a)-set(pfs_b)),
        "pfs_univariate_cyfra_p_above_declared_limit":cox["PFS CyFra21-1：单因素"]["printed_p"] > c["screen_p_limit"],
        "by_table1_count":{name:{"sum":sum(v),"difference_from_total":c["n"]-sum(v)} for name,v in c["table1_counts"].items()},
    }
    assert clinical["by_table1_count"]["rfs_status"]["difference_from_total"]==c["unavailable_rfs"]
    assert clinical["by_table1_count"]["pfs_status"]["difference_from_total"]==c["unavailable_pfs"]
    assert len(common_models)==2 and len(clinical["pfs_covariates_in_abstract_only"])==1

    d=x["eortc_30962"]; e=x["swog_8507"]
    assert d["randomized_gross"]-d["excluded_preanalysis"]==d["retained_itt"]
    ea={str(i):{"analyzed_pct":100*i/d["retained_itt"],"illustrative_gross_division_pct":100*i/d["randomized_gross"]} for i in d["eortc_printed_2012_event_n"]}
    assert [round(i["analyzed_pct"]) for i in ea.values()]==d["printed_event_pct"]
    eh=wald(d["recurrence_hr_highrisk_short_over_long"],*d["recurrence_hr_highrisk_95"])
    assert 0.008 <= eh["p_from_printed_point"] <= 0.010
    assert e["started_induction"]>e["randomized"]>e["primary_recurrence_analysis"]
    return {"nimbus":nimbus,"west_china":west,"sun_yat_sen":clinical,
            "controls":{"eortc_30962":{"excluded_original_pct":100*d["excluded_preanalysis"]/d["randomized_gross"],
                                       "event_denominator_checks":ea,"highrisk_recurrence_check":eh,
                                       "one_sided_ni_nominal_results":[d["all_pt_p_ni_by_dose"],d["all_pt_p_ni_by_duration"]]},
                        "swog_8507":{"primary_fraction_of_randomized":e["primary_recurrence_analysis"]/e["randomized"],
                                     "median_rfs_maintenance_to_control_ratio":e["median_rfs_months_maintenance"]/e["median_rfs_months_no_maintenance"]}}}

def main():
    arg=argparse.ArgumentParser()
    arg.add_argument("--data",default="source-values.json")
    opts=arg.parse_args()
    print(json.dumps(solve(json.loads(Path(opts.data).read_text(encoding="utf8"))),ensure_ascii=False,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
