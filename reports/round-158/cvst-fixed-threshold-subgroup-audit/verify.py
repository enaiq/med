#!/usr/bin/env python3
"""Offline calculations on published aggregate values only."""
from fractions import Fraction as Q
from itertools import product
from math import comb, erfc, exp, log, sqrt
import json

Z=1.959963984540054

def q(value):
    return Q(str(value))

def fit(k, n, shown):
    if n==0: return False
    d=len(shown.partition(".")[2])
    h=Q(1,2*10**d)
    return q(shown)-h <= Q(k,n) < q(shown)+h

def hits(n, shown):
    return [k for k in range(n+1) if fit(k,n,shown)]

def ft(it):
    return [float(x) for x in it]

def normp(z):
    return erfc(abs(z)/sqrt(2))

def mvals(tp, tn, pos, neg):
    fp,fn=neg-tn,pos-tp
    return [(tp,pos),(tn,neg),(tp,tp+fp),(tn,tn+fn),(tp+tn,pos+neg),(2*tp,2*tp+fp+fn)]

def cperf(k,n):
    def inv(k1,k2,rising):
        l,h=0.,1.
        for _ in range(65):
            p=(l+h)/2
            c=sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(k1,k2+1))
            if (c<.025)==rising: l=p
            else: h=p
        return (l+h)/2
    return [0. if k==0 else inv(k,n,True),1. if k==n else inv(0,k,False)]

# Huang et al., Table 3 outcome margins and Table 5 at the operational threshold.
P,N=46,106
shown=(".750",".824",".714",".852",".796",".731")
names=("sensitivity","specificity","PPV","NPV","accuracy","F1")
sols={};pairs=list(product(range(P+1),range(N+1)))
for j,(k,p) in enumerate(zip(names,shown)):
    sols[k]=[(a,b) for (a,b) in pairs if fit(*mvals(a,b,P,N)[j],p)]
near=[]
for P1 in range(1,152):
    N1=152-P1
    for a,b in product(hits(P1,shown[0]),hits(N1,shown[1])):
        if fit(a+b,152,shown[4]):
            near.append([P1,N1,a,b])
assert sols["sensitivity"]==[] and sols["specificity"]==[] and near==[]
correct=hits(152,".796")
assert correct==[121]
assert hits(P,".741")==[] and hits(N,".841")==[]
qpi=Q(P,P+N)
se,sp,ppv=map(q,shown[:3])
h=Q(1,2000)
def prevalence(s,t,pv):
    return pv*(1-t)/(s*(1-pv)+pv*(1-t))
def npv(s,t,pv):
    return 1/(1+(1-s)/s*(1-t)/t*pv/(1-pv))
b_npv=[npv(se-h,sp-h,ppv+h),npv(se+h,sp+h,ppv-h)]
b_pi=[prevalence(se+h,sp+h,ppv-h),prevalence(se-h,sp-h,ppv+h)]
assert b_npv[1] < q(shown[3]) - h and qpi < b_pi[0]
acc0=qpi*se+(1-qpi)*sp
aucgrid=[i for i in range(2*P*N+1) if fit(i,2*P*N,".862")]
out={"Huang_Table5_fixed_threshold":{
     "threshold":.42,"Table3_reference_positive_negative":[P,N],"printed":dict(zip(names,shown)),
     "number_of_confusion_tables_matching_each_rate_separately_on_46_106":{k:len(v) for k,v in sols.items()},
     "matching_Se_Sp_Acc_even_with_any_152_positive_negative_split":near,
     "accuracy_matching_correct_count_fixed_n152":correct,"accuracy_121over152":121/152,
     "exact_binomial_95_CI_for_121over152":cperf(121,152),
     "other_text_bootstrap_sensitivity_specificity":[.741,.841],
     "other_text_integer_grid_under_single_pool_assumption":[hits(P,".741"),hits(N,".841")],
     "continuous_single_table_NPV_bounds_shown_Se_Sp_PPV":ft(b_npv),
     "continuous_single_table_implied_prevalence_using_Se_Sp_PPV":ft(b_pi),
     "true_prevalence":float(qpi),
     "if_Se_Sp_and_actual_prevalence_then_Acc_rounding_box":ft([acc0-h,acc0+h]),
     "external_AUC_existence_half_credit_win_counts":aucgrid}}
# Tables 7–8: exact bounds on subgroup reference-class sizes using printed rates.
sex=[]
for p_m in range(1,P):
    p_f=P-p_m; n_m=91-p_m; n_f=61-p_f
    a,b=hits(p_m,".75"),hits(p_f,".73")
    if a and b:
        sex.append({"men_events":p_m,"women_events":p_f,"men_TP":a,"women_TP":b,
                    "men_FP":hits(n_m,".17"),"women_FP":hits(n_f,".18")})
assert [r["men_events"] for r in sex]==[16,20,24]
assert not any(r["men_FP"] and r["women_FP"] for r in sex)
age=[]
for p_y,n_y in product(range(1,P),range(1,N)):
    hits4=[hits(p_y,".76"),hits(P-p_y,".72"),hits(n_y,".16"),hits(N-n_y,".19")]
    if all(hits4):
        age.append({"under50_total":p_y+n_y,"under50_events":p_y,"under50_nonevents":n_y})
q3_floor_rank=1+(152-1)*3//4
assert q3_floor_rank==114 and max(r["under50_total"] for r in age)==111
out["Huang_Tables7_and8_single_pass"]={
     "Table7_TPR_compatible_subgroup_supports_and_FPR_tests":sex,
     "Table8_support_candidates":age,
     "Table8_on_printed_four_rates_range_under50":[min(r["under50_total"] for r in age),max(r["under50_total"] for r in age)],
     "Table1_external_age_Q3":47.5,
     "Table1_linear_empirical_quantile_requiring_under50_geq":q3_floor_rank}
# Table 1 baseline means: least missed cases needed to raise mixed means.
def mixture(label, ret,pro,pooled,sd1,sd2,sd_all):
    ret,pro,pooled,sd1,sd2,sd_all=map(q,(ret,pro,pooled,sd1,sd2,sd_all))
    h=Q(1,200)
    ravg=lambda u:(u*ret+152*pro)/(u+152)
    candidates=[bad for bad in range(351) if ravg(350-bad)+h>=pooled-h]
    cmean=ravg(350)
    return {"label":label,"printed_group_and_pooled":ft([ret,pro,pooled,sd1,sd2,sd_all]),
        "equal_weight_complete_groups_mean":float(cmean),
        "feasible_rounded_mean_envelope_on350_152":ft([cmean-h,cmean+h]),
        "conservative_minimum_development_missing_if_any_external_n_at_most152":min(candidates),
        "max_cohort_mean_with_development_missing_4percent_allowing_rounding":float(ravg(336)+h)}
M=[mixture("PT","12.80","13.10","12.91","1.15","1.31","1.22"),
   mixture("lactate","4.68","4.91","4.78",".92","1.28","1.05")]
assert [r["conservative_minimum_development_missing_if_any_external_n_at_most152"] for r in M]==[46,114]
out["Huang_Table1_group_means"]=M
# Binary logistic information bounds and a separate Wald arithmetic check.
base_main = [("sex indicator",194,.0289,.0141,.042),
             ("decompressive craniectomy",41,.0066,.0181,.715),
             ("thrombectomy",93,.0551,.0204,.285),
             ("anticoagulation",296,.0036,.0064,.582)]
m=[]
for label,group,b,se,pval in base_main:
    m.append({"row":label,"printed":[b,se,pval],"model_SE_floor_any_n_leq502_n_over16":4/sqrt(502),
      "model_SE_floor_if_pooled_502_and_use_published_exposure_count":sqrt(4*502/(group*(502-group))),
      "Wald_two_sided_P_at_printed_B_SE":normp(b/se),
      "pool_exposed_count":group})
assert all(row["printed"][1]+.00005 < row["model_SE_floor_any_n_leq502_n_over16"] for row in m)
thr=m[2]["printed"]
thr_iii=[normp((thr[0]+.00005)/(thr[1]-.00005)),normp((thr[0]-.00005)/(thr[1]+.00005))]
out["Huang_Table6_plain_unit_binary_logistic_precision"]={
 "rows":m,"thrombectomy_Wald_P_rounding_bounds":thr_iii,
 "if_pool_n502_and_d158_SEfloor_from_max_score_information":sqrt(4/(158*(1-158/502))),
 "if_external_n152_and_d46_SEfloor_from_max_score_information":sqrt(4/(46*(1-46/152)))}
# Standard linear-normal DeLong difference, keeping other CI frameworks distinct.
d,L,U=.016,-.031,.063
w=(U-L)/2
dr=[normp((d+.0005)*Z/(w-.0005)),normp((d-.0005)*Z/(w+.0005))]
assert dr[0]>.1825
out["Huang_DeLong_if_same_two_sided_normal_test_and_CI"]={
 "printed_difference_low_high_P":[d,L,U,.182],"SE_implied_by_CI_width":w/Z,
 "central_two_sided_P":normp(d*Z/w),"P_rounding_bounds":dr}
# Primary author abstract of Lian 2019, plus Ye's printed outcomes and independent positive controls.
lo,hi=6.222,348.079
out["Lian_2019_publisher_abstract_frontal_effect"]={
 "paired_prose_RRs":[46.538,146.538],"CI_printed":[lo,hi],
 "geometric_center":sqrt(lo*hi),"largest_CI_geometric_center_allowing_rounding":sqrt((lo+.0005)*(hi+.0005))}
ye0,ye1=37.51,52.20
foc_pear=47*(11-26*9)**2/(37*10*20*27)
foc_yates=47*(abs(11-26*9)-47/2)**2/(37*10*20*27)
assert abs(foc_yates-9.362)<.001
out["Ye_2024_group_counts_and_positive_controls"]={
 "official_short_term_reference_good_poor":[37,10],
 "collateral_count_totals_by_outcome":[sum([2,20,15]),sum([4,4,2])],
 "reference_poor_prose_subacute_form_denominator_11":[7,11],
 "published_age_average_center_total":40.64,
 "age_mean_when_37_10":(37*ye0+10*ye1)/47,
 "age_mean_when_36_11":(36*ye0+11*ye1)/47,
 "focal_deficit_table_counts_good_poor":[11,9],
 "focal_deficit_percent_of_total":100*20/47,
 "focal_deficit_crude_OR":9*26/11,
 "focal_deficit_Pearson_chi2":foc_pear,
 "focal_deficit_Yates_chi2":foc_yates,
 "focal_deficit_Yates_P":normp(sqrt(foc_yates)),
 "adjusted_focal_deficit_printed_OR":58.138,
 "adjusted_focal_deficit_two_sided_P_from_Wald_4_607":normp(sqrt(4.607))}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
