"""Reproduce arithmetic, binomial and odds-ratio fingerprints from public cells."""
from pathlib import Path
import json
import math
from statistics import NormalDist

F=json.loads(Path(__file__).with_name("cells.json").read_text(encoding="utf-8"))
Z=NormalDist().inv_cdf(.975)
P=F["Peng2026_Htype_registry"]
C=F["Qin2022_CHARLS"]
H=F["Zhou2023_Htype_registry"]

def pct(n,d): return n/d*100
def rd(v,n=6): return round(v,n)

def wilson(a,n):
    p=a/n
    den=1+Z*Z/n
    c=p+Z*Z/(2*n)
    e=Z*math.sqrt(p*(1-p)/n+Z*Z/(4*n*n))
    return [pct(a,n),100*(c-e)/den,100*(c+e)/den]

def odds_stats(a,n,b,m):
    point=(a*(m-b))/(b*(n-a))
    l=math.log(point)
    se=math.sqrt(1/a+1/(n-a)+1/b+1/(m-b))
    return [point,math.exp(l-Z*se),math.exp(l+Z*se),math.erfc(abs(l)/(math.sqrt(2)*se))]

table_n=C["supp_figure1"]
assert table_n["start"]-table_n["age_missing_or_under_60"]==table_n["age_eligible"]
assert table_n["age_eligible"]-table_n["refusal_or_score_missing"]==table_n["included"]
a,n=C["table1_total"][:2]
h=table_n["age_eligible"]
m=table_n["refusal_or_score_missing"]
tbl1=[("overall",C["table1_total"]),*((f"age_band_{i}",r) for i,r in enumerate(C["table1_age"],1)),*C["table1_sex"].items()]
wil=[]
for s,(aa,nn,*published) in tbl1:
    got=wilson(aa,nn)
    wil.append([s,[rd(v) for v in got],published,[f"{v:.2f}" for v in got]==published])

male=C["table1_sex"]["male"]
female=C["table1_sex"]["female"]
co=odds_stats(*female[:2],*male[:2])
charls={
  "table1_wilson":wil,
  "table2_female":[rd(v,9) for v in co],
  "table2_female_printed":C["table2_female_unadjusted_OR"],
  "total_age_eligible":h,"complete_score_pct":rd(pct(n,h)),
  "removed_pct":rd(pct(m,h)),
  "unweighted_missing_score_unknown_extreme_percent":[rd(pct(a,h)),rd(pct(a+m,h))]
}
assert charls["table2_female"][0] < float(C["table2_female_unadjusted_OR"][1])
assert f"{co[0]:.2f}"==C["table2_female_unadjusted_OR"][0] and f"{co[3]:.3f}"==C["table2_female_unadjusted_OR"][-1]

q=P["table1_quartile_n"]; a=P["table1_education_threshold_cases"]; b=P["tableS1_uniform_under24_cases"]; 
pn=sum(q)
hr=P["figure1"]
assert pn == hr["included"] == hr["initial"]-hr["missing_CAMSE"]-hr["unknown_education"]-hr["stroke"]
assert H["initial"]==hr["initial"] and H["missing_score"]==hr["missing_CAMSE"]
assert H["included"]==sum(H["table1_wwi_group_n"])==hr["initial"]-hr["missing_CAMSE"]
d=sum(H["table1_dementia_label_n"])-sum(a)
ci=[]
for i, rep in zip((0,2,3),P["table3_Model_I_Q1_Q3_Q4"]):
    vals=odds_stats(a[i],q[i],a[1],q[1])
    risk_ratio=(a[i]/q[i])/(a[1]/q[1])
    assert [f"{v:.2f}" for v in vals[:3]]==rep[:3]
    ci.append({"Q":i+1,"OR_95_p":[rd(v,9) for v in vals],"prevalence_ratio":rd(risk_ratio),"printed_HR_row":rep})
means=[float(v) for v in P["table1_quartile_group_means"]]
contrasts=[means[i]-means[1] for i in (0,2,3)]
assert [f"{v:.2f}" for v in contrasts]==P["table2_Model_I_crude_dummies_Q1_Q3_Q4"]
B,L,U=map(float,P["table2_Model_I_continuous_point_95"]); Y=float(P["table1_CAMSE_total_mean_SD"][1])
SE=(U-L)/(2*Z)
within_simple_OLS_std_x_implied=Y/math.sqrt((pn-2)*SE**2+B**2)
std_se=math.sqrt((Y**2-B**2)/(pn-2))
range_for_printed_95_se=[(U-L-.01)/(2*Z),(U-L+.01)/(2*Z)]
range_for_standardized_SE=[
    math.sqrt(((Y-.005)**2-(B+.005)**2)/(pn-2)),
    math.sqrt(((Y+.005)**2-(B-.005)**2)/(pn-2))
]
lo_cut=float(P["table5_fold_ln_threshold"])
primary_abs=float(P["abstract_below_OR_95"][0])
primary_t5=float(P["table5_below_OR_95"][0])
ill=P["table1_illiterate_n"]
mx=float(P["tableS4_CAMSE_means_by_literacy"]["literate"])-float(P["tableS4_CAMSE_means_by_literacy"]["illiterate"])
rate1,rate2=[v[0]/v[1] for v in P["tableS5_CAMSE_case_counts_by_literacy"].values()]
diff=ill[0]/q[0]-ill[-1]/q[-1]
audit={
  "Qin2022_CHARLS":charls,
  "Zhou_and_Peng_same_registry":{
        "Zhou_table1_dementia_screen_count":[sum(H["table1_dementia_label_n"]),H["included"]],
        "Peng_table1_CI_screen_count":[sum(a),pn],
        "different_n":H["included"]-pn,
        "if_nested_identical_scores_and_education_rules_discarded_positives":d,
        "if_nested_and_identical_rules_min_max_stroke_positives":[max(0,d-hr["unknown_education"]),min(d,hr["stroke"])]
  },
  "Peng2026":{
    "sample_total":pn,"printed_in_methods":P["in_methods_section"],"printed_in_table1_N":P["in_table1_total_N_cell"],
    "raw_educational_screen_pct":rd(pct(sum(a),pn)),"raw_uniform_screen_pct":rd(pct(sum(b),pn)),
    "extra_positive_by_SUA_quartile":[y-x for x,y in zip(a,b)],"extra_positive_total":sum(b)-sum(a),
    "change_in_percentage_points":rd(pct(sum(b)-sum(a),pn)),
    "table3_crude_from_table1":ci,
    "table2_crude_Q1_Q3_Q4_minus_Q2":[rd(v) for v in contrasts],
    "linear_scale_check_iid_OLS_conditional":{
      "N":pn,"SE_from_published_interval":rd(SE),
      "SE_if_exposure_standardized":rd(std_se),
      "SE_range_from_published_CI_if_last_place_rounding":[rd(v) for v in range_for_printed_95_se],
      "SE_range_if_standardized_from_beta_and_outcome_SD_rounding":[rd(v) for v in range_for_standardized_SE],
      "implied_log_SUA_sd_if_ordinary_unstandardized_model":rd(within_simple_OLS_std_x_implied),
      "implied_slope_per_SD_if_same_raw_log_model":rd(B*within_simple_OLS_std_x_implied)
    },
    "incompatible_claims_same_threshold":{
      "OR_95_in_abstract":P["abstract_below_OR_95"],
      "OR_95_in_table5":P["table5_below_OR_95"],
      "difference_in_reduction_percentage_points":rd(100*(primary_t5-primary_abs)),
      "e_power_6_1":rd(math.exp(lo_cut)),
      "10_power_6_1":rd(10**lo_cut),
      "table5_OR_natural_log_converted_to_one_log10_unit":rd(primary_t5**math.log(10))
    },
    "illustrative_literacy_composition_only":{
      "illiteracy_percent_Q1_Q4":[rd(pct(ill[0],q[0])),rd(pct(ill[-1],q[-1]))],
      "expected_mean_score_difference_due_to_marginal_composition_if_group_means_held_fixed":rd(diff*mx),
      "actual_crude_mean_score_difference":rd(means[-1]-means[0]),
      "expected_CI_prevalence_difference_in_pp_if_marginal_group_rates_held_fixed":rd(100*diff*(rate1-rate2)),
      "actual_CI_prevalence_difference_in_pp":rd(pct(a[0],q[0])-pct(a[-1],q[-1]))
    }
  }
}
print(json.dumps(audit,ensure_ascii=False,indent=2))
