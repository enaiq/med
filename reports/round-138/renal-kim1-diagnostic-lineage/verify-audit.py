"""Offline recheck of public aggregate ROC, confidence intervals and sample strata."""
import json
import math
from fractions import Fraction
from pathlib import Path

D = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
Z = 1.959963984540054


def scalar(v):
    return float(f"{float(v):.13g}")


def from_percent(v, n):
    """Unweighted integer numerators that round to the stated 0.1 percentage point."""
    target = Fraction(str(v))
    return [x for x in range(n+1) if target-Fraction(1,20) <= Fraction(100*x,n) < target+Fraction(1,20)]


def closest(v,n):
    """Closest empirical 1/n grid point, not a claim to have raw numerators."""
    delta, k = min((abs(Fraction(str(v))-Fraction(100*k,n)),k) for k in range(n+1))
    return (k,n,scalar(Fraction(100*k,n)),scalar(delta))


def cp_exact(k,n,alpha=.05):
    def cumulative(p, indexes):
        return sum(math.comb(n,j)*p**j*(1-p)**(n-j) for j in indexes)
    def increasing(fun, target):
        a,b=0.0,1.0
        for _ in range(70):
            m=(a+b)/2
            if fun(m)<target: a=m
            else: b=m
        return (a+b)/2
    lcl=0 if k==0 else increasing(lambda p:cumulative(p,range(k,n+1)),alpha/2)
    ucl=1 if k==n else increasing(lambda p:1-cumulative(p,range(k+1)),1-alpha/2)
    return [scalar(k/n),scalar(lcl),scalar(ucl)]


def roc_integer_rows(xs, ns):
    return [{"published_percent":v,"n":n,"empirical_numerators":from_percent(v,n),"nearest_raw_fraction":closest(v,n)} for v,n in zip(xs,ns)]


def log_wald(hr,lo,hi):
    z=math.log(hr)*2*Z/math.log(hi/lo)
    zlow=math.log(hr-.005)*2*Z/math.log((hi+.005)/(lo-.005))
    zhigh=math.log(hr+.005)*2*Z/math.log((hi-.005)/(lo+.005))
    ci_implied_min_center=math.sqrt((lo-.005)*(hi-.005))
    ci_implied_max_center=math.sqrt((lo+.005)*(hi+.005))
    return {
        "center_if_symmetric_log_interval":scalar(math.sqrt(lo*hi)),
        "rounded_triplet_has_possible_common_log_center":ci_implied_max_center>=hr-.005 and ci_implied_min_center < hr+.005,
        "log_interval_wald_p":scalar(math.erfc(abs(z)/math.sqrt(2))),
        "conservative_wald_p_range_from_rounding":[scalar(math.erfc(abs(zhigh)/math.sqrt(2))),scalar(math.erfc(abs(zlow)/math.sqrt(2)))],
    }


s = D["scelo2018"]
scelo = {
  "unweighted_at_detectability_not_the_five_year_score":{
      "sensitivity":scalar(Fraction(s["detectable_case_control"][0],s["case_control_n"][0])),
      "specificity":scalar(1-Fraction(s["detectable_case_control"][1],s["case_control_n"][1]))
  },
  "roc_conflict_at_95_percent_specificity_pp":scalar(100*(s["weighted_roc_results"]["points_specificity_base_full"][1][2]-s["discussion_roc_specificity_se"][1])),
  "base_then_full_points":s["weighted_roc_results"],
  "scelo_effect_approx_log_wald":[{**log_wald(*x[:3]),"reported_p":x[3]} for x in s["irr_p_rows"]],
  "implied_per_doubling_for_quantile_contrast_and_ci":[scalar(r**(1/math.log2(s["quantile_contrast_pg_ml"][0]/s["quantile_contrast_pg_ml"][1]))) for r in s["irr_quantile_contrast"]]
}

b = D["bialek2021"]
bialek={}
for scope,k in (("all","main_uc_target"),("egfr","egfr_uc_target")):
    a=b[k]
    sn,sp=roc_integer_rows(a["printed_sensitivity_specificity_percent"],a["uc_rcc_n"])
    # A joint label/prediction reversal swaps sensitivity and specificity.
    # Closest integers only triangulate the printed meta-analysis CI.
    rcc={"sensitivity":cp_exact(sp["nearest_raw_fraction"][0],sp["n"]),
         "specificity":cp_exact(sn["nearest_raw_fraction"][0],sn["n"])}
    p=b["west_"+("main" if scope=="all" else "egfr")+"_rcc_target"]
    matches=sum(round(g,2)==z for col in ("sensitivity","specificity") for g,z in zip(rcc[col],p[col]))
    bialek[scope]={
      "original_uc_target": {"sensitivity":sn,"specificity":sp},
      "meta_printed_rcc_target":p,
      "meta_candidate_rcc_target_exact_cp_from_nearest_integer":rcc,
      "two_decimal_matches_of_six":matches,
      "printed_ci_contains_point": {col:g[1]<=g[0]<=g[2] for col,g in p.items()},
      "auc_if_flip_class_only":scalar(1-a["auc"]),
      "auc_if_flip_class_and_test_direction":a["auc"]
    }
bialek["unique_people_and_appearances_if_both_rows_tallied"]={
    "unique_at_most":sum(b["main_uc_target"]["uc_rcc_n"]),
    "appearances":sum(b["main_uc_target"]["uc_rcc_n"])+sum(b["egfr_uc_target"]["uc_rcc_n"]),
    "subset_repeated":sum(b["egfr_uc_target"]["uc_rcc_n"])
}
u=b["utuc_target"]
bialek["utuc_original_workpoint_empirical_grids"]=roc_integer_rows(u["printed_sensitivity_specificity_percent"],u["utuc_rcc_n"])

h=D["west_he2025"]
x=D["xu2024"]
r=D["ratajczyk2026"]
out = {
  "scelo_2018":scelo,
  "bialek_2021":bialek,
  "he_2025": {
    "os_cited_and_source_lower": [h["xu_follow_up_reference_23"]["os"][1],x["os"][1]],
    "os_meta_cited_log_wald_check":log_wald(*h["xu_follow_up_reference_23"]["os"]),
    "os_source_log_wald_check":log_wald(*x["os"][:3]),
    "mfs_faithful_transcription":h["xu_follow_up_reference_23"]["mfs"]==x["mfs"],
    "endpoint_comparator_groups":h["strata_studies"]
  },
  "xu_2024": {
    "same_assay_test_cutoff_empirical_grids":roc_integer_rows(
        x["cohort1_same_assay_test_sensitivity_specificity_percent"],x["cohort1_same_assay_test_rcc_benign"]),
    "cohort1_n":sum(x["cohort1_rcc_benign"]),"cohort2_n":sum(x["cohort2_rcc_benign"]),
    "same_assay_external_test_n":sum(x["cohort1_same_assay_test_rcc_benign"])
  },
  "ratajczyk_2026":{
    "urine_audit_cited_auc_values":r["urine_auc_abstract_body"],
    "urine_auc_abstract_minus_results":scalar(r["urine_auc_abstract_body"][0]-r["urine_auc_abstract_body"][1]),
    "plasma_auc_positive_control":r["plasma_auc_abstract_body"],
    "roc_count_from_healthy_comparison":r["ccrcc_other_tumor_healthy_counts"][0]+r["ccrcc_other_tumor_healthy_counts"][2],
    "urine_grids":roc_integer_rows(r["healthy_control_only_urine_roc_sensitivity_specificity_percent"],[r["ccrcc_other_tumor_healthy_counts"][i] for i in (0,2)]),
    "plasma_grids":roc_integer_rows(r["healthy_control_only_plasma_roc_sensitivity_specificity_percent"],[r["ccrcc_other_tumor_healthy_counts"][i] for i in (0,2)])
  }
}
assert bialek["all"]["two_decimal_matches_of_six"] == 6
assert bialek["egfr"]["two_decimal_matches_of_six"] == 5
assert not bialek["egfr"]["meta_printed_rcc_target"]['specificity'][0] <= bialek["egfr"]["meta_printed_rcc_target"]['specificity'][2]
print(json.dumps(out,indent=2,sort_keys=True))
