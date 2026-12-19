#!/usr/bin/env python3
"""Recompute R73 from aggregate published numbers. Python standard library only."""
from decimal import Decimal as D, ROUND_HALF_UP
from json import dumps,loads
from math import erfc,sqrt
from pathlib import Path
from statistics import NormalDist

d=loads((Path(__file__).resolve().parent/"inputs.json").read_text(encoding="utf-8"))
r={}
q=d["cohorts"]
g=sum(q["global_core_randomized"].values())
asia={a:sum(v[a] for v in q["region_asia_inside_global"].values()) for a in ("lecanemab","placebo")}
c=q["chinese_separate"]
assert g+q["chinese_separate"]==q["registry_total"] and sum(asia.values())==294
r["cohorts"]={"global_core_randomized_n":g,"global_core_mITT_n":sum(q["global_core_modified_ITT"].values()),
              "regional_Asia_randomized_n":sum(asia.values()),"regional_Asia_arm_sizes":asia,"outside_global_China_n":q["registry_total"]-g}
def possible_p(count,p):
    x=D(str(p))
    return [n for n in range(count+1) if (100*D(n)/count).quantize(D("0.1"),rounding=ROUND_HALF_UP)==x]
r["cohorts"]["integer_counts_if_each_percentage_divided_by_its_randomized_N"]={
  "China_n111_40_5_and_34_2":[possible_p(c,p) for p in q["reported_china_pandemic_protocol_deviation_pct"]],
  "global_n1795_11_0_and_5_4":[possible_p(g,p) for p in q["reported_global_pandemic_protocol_deviation_pct"]]
}

a=d["cdrsb"]
e=a["global_month18"]
o=a["global_ole_month36"]
p1,t1=D(e["placebo_cfb"]),D(e["lecanemab_cfb"])
p2,t2=D(o["adni_observational_cfb"]),D(o["early_start_cfb"])
assert t1-p1==D(e["published_delta"]) and t2-p2==D(o["published_delta"])
r["cdr_18_36_comparator_numerical_fingerprints"]={
  "18m_randomized_placebo_minus_active":str(p1-t1),
  "18m_relative_to_randomized_placebo_pct":float(100*(p1-t1)/p1),
  "36m_external_ADNI_minus_active":str(p2-t2),
  "36m_relative_to_external_ADNI_pct_descriptive":float(100*(p2-t2)/p2),
  "36m_if_using_active_denominator_pct_not_equivalent":float(100*(p2-t2)/t2),
  "36m_early_delayed_ADNI_counts_as_plotted":o["fig3b_n_early_n_delayed_n_adni"]
}
a=a["asia_month18"]
theta=D(a["point"])
def check_printed_wald(ci):
    l,u=map(D,ci)
    d=D("0.0005")
    center=(l+u)/2
    band_center=(center-d,center+d)
    band_point=(theta-d,theta+d)
    return {"includes_zero":l<=0<=u,
         "CI_midpoint":str(center),"midpoint_minus_point":str(center-theta),
         "rounding_compatible_with_symmetric_Wald_CI":max(band_center[0],band_point[0])<=min(band_center[1],band_point[1]),
         "left_and_right_halfwidths":[str(theta-l),str(u-theta)]}
c_l,c_u=map(D,a["abstract_95ci"])
se=float(c_u-c_l)/(2*NormalDist().inv_cdf(.975))
r["asia_primary_interval"]={
   "abstract":check_printed_wald(a["abstract_95ci"]),"body_and_Fig1A":check_printed_wald(a["body_Fig1A_95ci"]),
   "normal_diagnostic_from_abstract":{"SE":se,"two_sided_p":erfc(abs(float(theta))/se/sqrt(2))},
   "abstract_limits_to_two_decimals":[str(x.quantize(D("0.01"),rounding=ROUND_HALF_UP)) for x in (c_l,c_u)]
}
visual=a["fda_hosted_2023_forest_render"]
r["asia_primary_interval"]["fda_sponsor_slide_forest_reads_CI_and_point"]={
  k:(visual[k]-visual["zero_tick_x_px"])*.4/visual["one_tick_0_4_score_px_approx"]
  for k in ("left_endcap_x_px","point_x_px","right_endcap_x_px")
}
assert r["asia_primary_interval"]["abstract"]["rounding_compatible_with_symmetric_Wald_CI"]
assert not r["asia_primary_interval"]["body_and_Fig1A"]["rounding_compatible_with_symmetric_Wald_CI"]

pet=d["PET"]
u=pet["global_month18"]
assert D(u["lecanemab_cfb"])-D(u["placebo_cfb"])==D(u["published_delta"])
v=pet["asia_month18"]
y=v["axis_vertical_y_px"]; x=v["axis_CL"]; m=len(x)
xb=sum(x)/m; yb=sum(y)/m
beta=sum((i-xb)*(j-yb) for i,j in zip(x,y))/sum((i-xb)**2 for i in x)
a=yb-beta*xb
border=v["approximate_marker_error_px"]/abs(beta)
p=(v["month18_placebo_marker_y_px"]-a)/beta
t=(v["month18_lecanemab_marker_y_px"]-a)/beta
r["pet_checks"]={
  "global_active_within_arm":u["lecanemab_cfb"],"global_placebo_within_arm":u["placebo_cfb"],
  "global_active_minus_placebo":u["published_delta"],
  "asia_published_active_minus_placebo":v["published_delta"],
  "asia_image_geometry_check":{"decline_positive_px_per_minus_CL":-beta,
    "approx_placebo_within_arm":p,"approx_active_within_arm":t,"approx_active_minus_placebo":t-p,
    "marker_reading_margin_if_three_pixels":border,"figure_CL_calibration_max_residual_px":max(abs(j-(a+beta*i)) for i,j in zip(x,y))
  },
  "asia_PET_week79_n_active_placebo":list(reversed(v["Fig1B_placebo_active_week79_n"]))
}
positive=abs(D(d["cdrsb"]["conference_low_tau_month18"]["difference"]))
relative=D(d["cdrsb"]["conference_low_tau_month18"]["relative_pct"])/100
r["tau_relative_effect_conditional"]={
  "if_contrast_over_placebo_change_placebo_change_implied":str(positive/relative),
  "if_contrast_over_placebo_change_active_change_implied":str(positive/relative-positive),
  "literal_wording_60_percent_of_non_declining_would_yield_pct_of_all":float(D("0.76")*60)
}
tau=d["cdrsb"]["conference_low_tau_month18"]
den=tau["arm_N_at_18m_as_plotted_by_sponsor"]
for endpoint in ("improve_pct","no_decline_pct"):
    r["tau_relative_effect_conditional"][endpoint+"_as_counts_and_denominators"]={
      arm:[[k,n] for k in range(n+1) if (D(k)*100/n).quantize(D("1"),rounding=ROUND_HALF_UP)==tau[endpoint][arm]]
      for arm,n in den.items()}
print(dumps(r,ensure_ascii=False,indent=2,allow_nan=False))

