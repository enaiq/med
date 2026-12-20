#!/usr/bin/env python3
"""Check publication labels and aggregate values for three distinct PET-adapted trials."""
from decimal import Decimal, ROUND_HALF_UP
import json
from math import sqrt
from pathlib import Path

def rd(x, n=0):
    return Decimal(str(x)).quantize(Decimal(1).scaleb(-n),rounding=ROUND_HALF_UP)

def inside(point, bounds):
    return bounds[0]<=point<=bounds[1]

def main():
    s=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
    c=s["chinese"]["PET_adapted"]; r=s["rathl"]; h=s["hd18"]; a=s["ahl2011"]; w=s["s0816"]
    ni=[]
    for rec in r["iterations"]:
        lo,hi=rec["CI_pp"]; threshold=r["primary_NI_margin_pp"]
        lo_hi=Decimal(str(hi)); delta=lo_hi-Decimal(threshold)
        eps=Decimal(".05")
        ni.append({"version":rec["kind"],"comparison_at_years":rec["pfs_time_years"],"followup":rec["followup"],
            "difference_and_CI":[rec["difference_pp"],lo,hi],"upper_minus_margin_pp":float(delta),
            "full_rounding_envelope_relative_to_margin_pp":[float(delta-eps),float(delta+eps)],
            "excludes_5_pp_shortfall_even_across_rounding":delta+eps<0})
    assert [x["excludes_5_pp_shortfall_even_across_rounding"] for x in ni]==[False,True,True]
    assert ni[0]["full_rounding_envelope_relative_to_margin_pp"][0]>0
    assert 3 in r["negative_DS"] and 3>=h["PET2_positive_DS_min"]
    matched=[name for name in ("standard","shortened") if rd(h[name+"_PFS"])==c["HD18_short_quoted_PFS_print_integer"]]
    assert matched==["standard"]
    assert rd(h["shortened_PFS"]-h["standard_PFS"],1)==rd(h["short_minus_standard"],1)
    assert a["standard_n"]+a["PET_driven_n"]==a["total_n"]
    assert c["AHL_label_scans"]==a["prognostic_reassessment_scans"]!=a["post_random_decision_scans"]
    assert c["AHL_quoted_PFS"]==a["PET2_negative_PET_driven_selected_PFS"]!=a["whole_double_negative_5yr_PFS"]
    ci_print=a["published_JCO_abstract_CI"]; ci_post=a["ASCO_Post_CI"]; hr=a["published_PET2_positive_PET4_negative_HR"]
    b0,b1=ci_post; eps=.005
    wald_point_outer=[sqrt((b0-eps)*(b1-eps)),sqrt((b0+eps)*(b1+eps))]
    hr_envelope=[hr-eps,hr+eps]
    assert ci_print[0]>ci_print[1] and not inside(hr,sorted(ci_print)) and inside(hr,ci_post)
    assert max(wald_point_outer[0],hr_envelope[0])<min(wald_point_outer[1],hr_envelope[1])
    source_negative=r["iterations"][0]["randomized_negative_arms_PFS"]
    complement=[float(100-Decimal(str(v))) for v in source_negative+[w["negative_5yr_PFS"]]]
    assert complement==[14.3,15.6,24.0]
    assert w["positive_5yr_PFS"]==c["S0816_positive_5y_PFS"]
    out={
      "RATHL_primary_threshold_5pp_by_available_public_versions":ni,
      "unadjusted_difference_between_printed_arm_rates_2016_pp":float(Decimal(str(source_negative[0]))-Decimal(str(source_negative[1]))),
      "HD18_published_5y_PFS":[h["standard_PFS"],h["shortened_PFS"]],"HD18_rounding":{"91_matches":matched,"standard_integer":int(rd(h["standard_PFS"])),"shortened_integer":int(rd(h["shortened_PFS"]))},
      "Deauville_3_at_PET2":{"RATHL":"negative","HD18_initial_design":"positive"},
      "AHL2011_scans_and_population":{"cohort":a["total_n"],"arms":[a["standard_n"],a["PET_driven_n"]],"decision":a["post_random_decision_scans"],"joint_prognostic_assessment":a["prognostic_reassessment_scans"],
        "five_year_PFS_selected_vs_whole_dual_negative":[a["PET2_negative_PET_driven_selected_PFS"],a["whole_double_negative_5yr_PFS"]],
        "descriptive_difference_pp":float(Decimal(str(a["whole_double_negative_5yr_PFS"]))-Decimal(str(a["PET2_negative_PET_driven_selected_PFS"])))},
      "AHL2011_CI_version_checks":{"ascopubs_abstract_endpoints_as_printed":ci_print,"ascopubs_ordered_contains_point":inside(hr,sorted(ci_print)),
        "related_ASCO_Post_endpoints":ci_post,"ASCO_Post_contains_point":inside(hr,ci_post),"ASCO_Post_geometric_center":sqrt(b0*b1),
        "ASCO_Post_CI_center_outer_bounds_under_two_decimal_rounding":wald_point_outer,"related_figure_HR_two_decimal_rounding_bounds":hr_envelope,
        "publisher_note_tables":a["publisher_note_scope"]["tables"]},
      "negative_PFS_complements_only":{"RATHL_3yr_then_S0816_5yr":complement,"not_raw_recurrence_rates_in_this_arithmetic":True}
    }
    print(json.dumps(out,ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
