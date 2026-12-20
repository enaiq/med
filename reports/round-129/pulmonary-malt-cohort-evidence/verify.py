#!/usr/bin/env python3
"""Recalculate article-level pulmonary MALT aggregates without networking."""
from decimal import Decimal
from fractions import Fraction
from math import erfc, log, sqrt
import json

RFS = {
    "Age": (".063", "1.247", ".672", "1.423"),
    "Gender": (".237", "1.236", ".725", "1.324"),
    "Smoking status": (".365", ".899", ".637", "1.267"),
    "Preoperative blood-count abnormality": (".729", ".830", ".315", "3.918"),
    "Symptom": (".424", "1.139", ".323", "1.206"),
    "Symptom B": (".089", "1.217", ".608", "1.097"),
    "Stage": (".011", "1.105", "1.021", "1.197"),
    "Surgery type": (".686", "1.399", ".169", "1.675"),
    "Lymph node dissection": (".675", "1.135", ".554", "1.253"),
    "CT image expression": (".765", ".875", ".341", "1.692"),
    "Tumor Size": (".003", "1.211", "1.158", "1.968"),
    "Blood type": (".738", ".736", ".551", "1.983"),
}
OS = {
    "Age": (".072", "1.325", ".823", "1.383"),
    "Gender": (".315", "1.315", ".843", "1.245"),
    "Smoking status": (".765", ".823", ".937", "1.123"),
    "Preoperative blood-count abnormality": (".822", ".933", ".815", "3.766"),
    "Symptom": (".624", "1.139", ".323", "1.206"),
    "Symptom B": (".119", "1.417", ".912", "1.453"),
    "Stage": (".085", "1.235", "1.321", "1.457"),
    "Surgery type": (".214", "1.256", ".356", "2.578"),
    "Lymph node dissection": (".765", "1.211", ".897", "1.564"),
    "CT image expression": (".879", ".876", ".756", "1.992"),
    "Tumor Size": (".023", "1.714", "1.558", "1.968"),
    "Blood type": (".738", ".736", ".551", "1.983"),
}
ADJUSTED_TUMOR_SIZE = {
    "RFS": (".356", "1.274", "1.125", "1.621"),
    "OS": (".356", "1.234", ".926", "1.621"),
}
OUTSIDE = {}
for label, table in {"RFS":RFS, "OS":OS}.items():
    for name, printed in table.items():
        p,h,lo,hi=map(Decimal,printed)
        if h < lo or h > hi:
            OUTSIDE[label+" "+name]=printed
assert set(OUTSIDE)=={"RFS Symptom B","OS Gender","OS Smoking status","OS Stage"}
common={name:[field for field,a,b in zip(("p","hr","lower","upper"),RFS[name],OS[name]) if a==b]
        for name in RFS}
common={key:fields for key,fields in common.items() if fields}
assert common=={"Symptom":["hr","lower","upper"],"Blood type":["p","hr","lower","upper"],"Tumor Size":["upper"]}
assert Decimal(ADJUSTED_TUMOR_SIZE["RFS"][2]) > 1 and Decimal(ADJUSTED_TUMOR_SIZE["RFS"][0]) > Decimal(".05")

def binary_cox_bounds(d, upper_hr):
    # Finite MLE, unweighted binary predictor, same likelihood and risk sets.
    # I(b) = sum Bernoulli variances <= d/4; |I'(b)| <= I(b).
    # Taylor integration bounds LR; integrating I(b) <= I(0)*exp(|b|)
    # bounds the score statistic. Chi-square(1) tails via erfc.
    z=log(upper_hr)*sqrt(d/4)
    score= (upper_hr-1)*sqrt(d/4)
    return {"events":d,"se_min":2/sqrt(d),"wald_lr_p_min":erfc(z/sqrt(2)),
            "score_p_min":erfc(score/sqrt(2))}

stage_se=log(1.197/1.021)/3.92
stage_se_rounding_upper=log(1.1975/1.0205)/3.92
bounds=[binary_cox_bounds(d,1.1055) for d in (6,9,32)]
assert all(x["se_min"] > stage_se_rounding_upper and x["score_p_min"] > .011 for x in bounds)

def lesion_moments(variance_type):
    meanlo,meanhi=Fraction(337,200),Fraction(339,200)
    varlo,varhi=Fraction(447,200)**2,Fraction(449,200)**2
    mean_support=[]
    moment_support=[]
    feasible_support=[]
    # Observed published range 1..10: require both endpoints in a
    # constructive moment check, keeping only aggregate moment pairs.
    fixed_sum,fixed_q=11,101
    states={(0,0)}
    for n in range(2,21):
        if n>2:
            states={(s+x,q+x*x) for s,q in states for x in range(1,11)}
        for s in range(n,10*n+1):
            if not meanlo <= Fraction(s,n) < meanhi:
                continue
            mean_support.append([n,s])
            for q in range(n,100*n+1):
                if (q-s)%2:
                    continue
                denom=n-1 if variance_type=="sample" else n
                variance=(q-Fraction(s*s,n))/denom
                if varlo <= variance < varhi:
                    moment_support.append([n,s,q])
                    if (s-fixed_sum,q-fixed_q) in states:
                        feasible_support.append([n,s,q])
    return mean_support,moment_support,feasible_support

mm,qs,fs = lesion_moments("sample")
mp,qp,fp = lesion_moments("population")
assert mm==mp==[[13,22],[16,27]]
assert qs==fs==[[16,27,121]] and qp==fp==[]
assert not any(n==20 for n,s in mm)

def pct(num,den):
    return 100*num/den

joffe_group = {"surgery":51,"active_surveillance":58,"systemic":14}
joffe = {"overall":[69,93],"surgery":[74,100],
          "active_surveillance":[65,91],"systemic":[62,76]}
review_joffe = {"overall":[69,93],"surgery":[74,100],
                 "active_surveillance":[65,91],"systemic":[62,76]}
cross_cells=sum(a==b for k in joffe for a,b in zip(joffe[k],review_joffe[k]))
cross_props={}
for key, n, expected in (("female",78,63),("smoking",75,61),("autoimmune",26,21)):
    cross_props[key]={"cases":n,"review_print_percent":expected,
                      "with_final_123":pct(n,123),"with_preliminary_127":pct(n,127)}
    assert round(pct(n,123))==expected and round(pct(n,127))!=expected
assert sum(joffe_group.values())==127-4==123 and cross_cells==8
assert round(pct(123-78,123))==37
yiigle = [[75.7,35.1],[95.0,76.8]]
cn_review_yiigle = [[75.7,35.1],[95.0,76.8]]
assert yiigle==cn_review_yiigle
assert sum([58,17,11])==86 and 86-3==83 and sum([17,49,19])==85
assert sum([58,27])==85 and 17+29+12==58
assert sum([10,2,1,9,1,1,2,1])==27
assert (sum([6,2,1,4,1,1]),sum([4,3,1,1]),sum([2,1]))==(15,9,3)
assert round(pct(29+12,58),2)==70.69 and round(pct(15,27),2)==55.56
assert sum([24,8])==32 and sum([7,4])==11
assert pct(17,20)==85 and pct(14,20)==70
assert pct(20,20)==100
out={
 "joffe_source_tracking":{
  "review_table_cohort_n":127,"original_eligible_before_marrow_check":127,
  "marrow_involvement_excluded_from_analysis":4,"original_analytical_n":123,
  "original_eligible_group_sizes":joffe_group,"eight_repeated_6y_EFS_OS_cells":cross_cells,
  "review_and_source_rates_percent":joffe,"review_proportions":cross_props,
  "cco_same_123_frame_male_percent_print":27,
  "male_percent_if_all_binary_sex_fields_recorded":pct(123-78,123)},
 "xu_32":{
  "table_and_abstract_surgery_counts_lobectomy_sublobectomy":[11,21],
  "body_surgery_counts_lobectomy_sublobectomy":[21,11],
  "body_sublobectomy_subtypes_sum":7+4,
  "univariable_outside_interval":OUTSIDE,"same_position_cell_matches":common,
  "multivariable_tumor_size_P_HR_CI":ADJUSTED_TUMOR_SIZE,
  "stage_RFS_print_P_HR_CI":RFS["Stage"],"stage_HR_95_CI_implied_SE":stage_se,
  "stage_HR_95_CI_implied_SE_upper_with_rounding":stage_se_rounding_upper,
  "standard_binary_cox_bounds":bounds},
 "zhao_20":{
  "bronchiectasis_abstract_percent":85,"table_2_count_and_percent":[14,70],
  "discussion_bronchial_dilation_beaded_cystic_counts":[17,9,8],
  "table_bronchiectasis_beaded_cystic_counts":[14,8,6],"air_bronchogram_count_percent":[20,100],
  "mean_only_n_and_sum":mm,"sample_sd_compatible_n_sum_sumsq":fs,
  "sample_sd_if_n16_s27_q121":sqrt((121-27*27/16)/15),
  "as_population_sd_compatible_n_sum_sumsq":fp},
 "tiantan":{
  "chinese_english_both_n":19,"chinese_end_month":"2025-09","english_end_month":"2025-06"},
 "source_definition_controls":{
  "surgical_CMA_n_and_followed":[86,83],"surgical_CMA_followed_5_10y_PFS_OS":yiigle,
  "nanchang_total_lung_only_multi_system":[85,58,27],
  "nanchang_lung_only_unilateral_percent":pct(29+12,58),
  "nanchang_multi_system_bilateral_percent":pct(15,27)}
}
# Only published aggregations or deduced moment totals, no source microdata.
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
