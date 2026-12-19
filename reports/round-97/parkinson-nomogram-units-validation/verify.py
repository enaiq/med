#!/usr/bin/env python3
"""Reproduce R97 from transcribed publisher aggregates; no patient-level input."""
import json
import math
from fractions import Fraction

Z95 = 1.959963984540054
N_PD_TRAIN = 150
# [training yes, validation yes, printed table 1 Pearson P,
#  table 2 univariable OR, lower upper 95% CI]. Sex uses female for "yes".
RUIJIN = {
    "female": [167,54,"0.633","0.703","0.445","1.111"],
    "agedness": [219,80,"0.278","2.979","1.732","5.122"],
    "diabetes": [38,17,"0.310","1.274","0.643","2.523"],
    "cognitive_decline": [218,73,"0.830","2.280","1.348","3.856"],
    "RBD": [212,71,"0.840","1.919","1.156","3.187"],
    "constipation": [214,74,"0.814","2.383","1.418","4.005"],
    "hyposmia": [212,64,"0.136","1.795","1.083","2.975"],
    "hypertension": [38,16,"0.440","0.785","0.396","1.556"],
    "postural_hypotension": [238,78,"0.542","1.562","0.890","2.741"],
    "smoking": [73,22,"0.570","1.296","0.759","2.211"],
    "drinking": [76,21,"0.333","0.732","0.422","1.268"],
}
# [OR, lower 95% CI, upper 95% CI, printed P] ordered by source label
RUIJIN_ABSTRACT = {
    "agedness":[3.987,2.126,7.477,"0.131"],
    "cognitive_decline":[3.094,1.654,5.787,"<0.001"],
    "constipation":[2.630,1.430,4.835,"0.002"],
    "RBD":[2.710,1.449,5.068,"0.002"],
    "hyposmia":[2.117,1.172,3.824,"0.013"],
    "CER":[3.356,1.923,5.855,"<0.001"],
}
RUIJIN_T3 = {
    "agedness":[3.413,1.884,6.182,"<0.001"],
    "cognitive_decline":[2.588,1.444,4.642,"<0.001"],
    "RBD":[1.945,1.090,3.471,"0.024"],
    "constipation":[2.897,1.623,5.169,"<0.001"],
    "hyposmia":[2.120,1.208,3.722,"0.009"],
    "CER":[3.356,1.923,5.855,"<0.001"],
}

def pnorm2(z):
    return math.erfc(abs(z)/math.sqrt(2))

def chi2(a,b,c,d):
    n=a+b+c+d
    x=n*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
    return x,pnorm2(math.sqrt(x))

def wald_or(a,c,n=150):
    b,d=n-a,n-c
    odds=a*d/(b*c)
    se=math.sqrt(1/a+1/b+1/c+1/d)
    m=math.exp(Z95*se)
    return odds,odds/m,odds*m,pnorm2(math.log(odds)/se)

def f3(x):
    return f"{x:.3f}"

def lower_tail(n, mean, sd, threshold):
    """Sample moments rounded to nearest 0.01; worst-case m with x <= threshold."""
    mu_min=mean-0.005
    sd_max=sd+0.005
    assert threshold<mu_min
    var=(n-1)*sd_max**2/n
    k=n*var/(var+(mu_min-threshold)**2)
    return dict(n=n,mean_printed=mean,sample_sd_printed=sd,threshold=threshold,
                continuous_count_upper=k,count_at_or_below_upper=math.floor(k),
                count_above_lower=n-math.floor(k))

def threshold_band(n, mean, sd, m):
    """Necessary interval for a threshold yielding exactly m low observations."""
    var=(n-1)*(sd+0.005)**2/n
    return [mean-.005-math.sqrt(var*(n-m)/m),
            mean+.005+math.sqrt(var*m/(n-m))]

def p_implied_by_log_wald(estimate,lower,upper):
    return pnorm2(math.log(estimate)/(math.log(upper/lower)/(2*Z95)))

def t_two_sided_small(t, df):
    # Integrate Student t density from 0 to the stated |t| using Simpson's rule.
    a=abs(t)
    n=4096
    h=a/n
    logc=math.lgamma((df+1)/2)-math.lgamma(df/2)-.5*math.log(df*math.pi)
    def f(x):
        return math.exp(logc-(df+1)/2*math.log1p(x*x/df))
    integral=h/3*(f(0)+f(a)+sum((2 if i%2==0 else 4)*f(i*h) for i in range(1,n)))
    return 1-2*integral

# Source inputs Chengdu: 2026 PDF pp. 836–838, Tables 1–3 and Figs 1–2.
cdu_lows=[lower_tail(51,276.01,70.79,10),lower_tail(56,319.43,89.23,10)]
cdu_ci_n,cdu_nc_n=51,56
cdu_snh_a,cdu_snh_c=46,28
snh_x2,snh_p=chi2(46,5,28,28)
cdu_binary_auc=(Fraction(46,51)+Fraction(28,56))/2
op=[(tp,tn) for tp in range(52) for tn in range(57)
    if f3(tp/51)=="0.843" and f3(tn/56)=="0.750"]
assert op==[(43,42)]
tp,tn=op[0]
fp,fn=56-tn,51-tp
assert f3(float(Fraction(tp,51)+Fraction(tn,56)-1))=="0.593"
assert f3(float(cdu_binary_auc))=="0.701" and f3(snh_x2)=="20.219"
assert sum(z["count_above_lower"] for z in cdu_lows)==100
u_diff=319.43-276.01
cdu={
    "cohort":{"PDCI":51,"PDNC":56,"scale":"MMSE","positive_rule":"score < 24",
              "site":"Chengdu Third People's Hospital","classification":"retrospective contemporaneous status; internally bootstrapped"},
    "uric_acid_figure1":{
        "printed_unit":"umol/L","printed_ticks":[10,9,8,7,6,5,4,3,2,1],
        "bound_by_group_CI_then_NC":cdu_lows,
        "at_least_above_axis":sum(z["count_above_lower"] for z in cdu_lows),
        "table3_beta":-0.652,"table3_OR":0.521,"exp_table3_beta":math.exp(-.652),
        "table1_mean_gap":u_diff,
        "OR_over_equal_increase_if_beta_is_per_umol_L":math.exp(-.652*u_diff),
        "hypothetical_mg_dL_scale_only":{
            "umol_L_per_mg_dL":59.48,
            "means_mg_dL":[276.01/59.48,319.43/59.48],
            "beta_per_umol_L_if_table3_unit_were_mg_dL":-.652/59.48,
            "OR_over_equal_increase":math.exp(-.652*u_diff/59.48),
        },
    },
    "same_pool_positive_controls":{
        "SNH_counts_positive_group_then_negative_group":[[46,5],[28,28]],
        "SNH_AUC_fraction":str(cdu_binary_auc),"SNH_AUC":float(cdu_binary_auc),
        "SNH_Pearson_chi2":snh_x2,"SNH_Pearson_p":snh_p,
        "joint_cutoff":.410,"joint_AUC_printed":.869,
        "unique_threshold_confusion_counts":{"TP":tp,"FP":fp,"FN":fn,"TN":tn},
        "youden":float(Fraction(tp,51)+Fraction(tn,56)-1),
        "net_benefit_if_empirical_unweighted_DCA_at_same_point":(tp-fp*.410/(1-.410))/107,
        "max_false_positives_for_positive_empirical_net_benefit_at_pt_0_988":0,
        "maximum_possible_TP_at_pt_0_988":51,
        "penalty_weight_one_false_positive_pt_0_988":.988/(1-.988),
    },
    "cholesterol_printed_t_p":{"t":-.102,"p":.819,"two_sided_t_df105":t_two_sided_small(-.102,105)},
}
assert cdu["same_pool_positive_controls"]["penalty_weight_one_false_positive_pt_0_988"]>51

# Source inputs Ruijin: 2023 PDF pp. 277–281, abstract, pp. 278–280 Tables 1–3;
# table 1 prints CER without a unit, original mg/L reading tested conditionally.
cer_bound=lower_tail(300,195.95,15.15,20)
cer_targets=["2.389","1.477","3.866"]
cer_or_hits=[]
cer_ci_hits=[]
for a in range(1,150):
    for c in range(1,150):
        v=wald_or(a,c)
        if f3(v[0]) == cer_targets[0]:
            row={"below_in_PD":a,"below_in_control":c,"pooled_below":a+c,
                 "or":v[0],"wald95_ci":[v[1],v[2]],"wald_p":v[3]}
            cer_or_hits.append(row)
            if [f3(v[1]),f3(v[2])]==cer_targets[1:]:
                row={**row,"threshold_necessary_band_on_Table_1_scale":threshold_band(300,195.95,15.15,a+c)}
                cer_ci_hits.append(row)
assert len(cer_or_hits)==6 and [r["pooled_below"] for r in cer_ci_hits]==[112,188]
assert cer_bound["count_at_or_below_upper"]==2

base=[]
for k,(m,n,p,*target) in RUIJIN.items():
    x2,calc_p=chi2(m,300-m,n,102-n)
    hits=[]
    for pos in range(max(1,m-149), min(149,m-1)+1):
        neg=m-pos
        for name,a,c in [("printed_yes_vs_no",pos,neg),("printed_no_vs_yes",150-pos,150-neg)]:
            v=wald_or(a,c)
            if [f3(e) for e in v[:3]]==target:
                hits.append({"contrast":name,"printed_yes_in_PD":pos,"printed_yes_in_control":neg})
    base.append({"variable":k,"table1_train_yes":m,"table1_holdout_yes":n,
                 "table1_printed_pearson_p":p,"p_pearson":calc_p,"chi2_pearson":x2,
                 "table2_or_ci":target,"wald_compatible_contrasts":hits})
assert sum(f3(b["p_pearson"])==b["table1_printed_pearson_p"] for b in base)==11
assert sum(bool(b["wald_compatible_contrasts"]) for b in base)==8
rj = {
    "cohort":{"site":"Ruijin Hospital","enrolment":"2013-06 to 2019-12",
              "training_PD_control":[150,150],"holdout_PD_control":[51,51],
              "AUC_internal_printed":.729,"AUC_holdout_labelled_external_printed":.714,
              "parent_PD_control":[201,201],"validation_label":"same-site same-period outcome-stratified random holdout"},
    "CER":{
        "conditional_table1_summary_bound":cer_bound,
        "table1_unit":"not printed in CER row",
        "abstract_and_section2_3_threshold":"CER < 20 mg/L",
        "ordinary_binary_complete_data_finite_OR_if_at_most_2_low":[1.0],
        "table2_OR_and_CI":cer_targets,
        "candidate_tables_count_examined":149**2,
        "three_decimal_OR_reconstructions":cer_or_hits,
        "three_decimal_OR_and_log_wald_95_CI_reconstructions":cer_ci_hits,
        "minimum_gap_in_low_count_OR_only":min(r["pooled_below"] for r in cer_or_hits)-2,
        "minimum_gap_in_low_count_Wald_OR_and_CI":min(r["pooled_below"] for r in cer_ci_hits)-2,
    },
    "table1_table2_internal_controls":base,
    "abstract_vs_table3_effects":[{
        "variable":k,"abstract":v,"table3":RUIJIN_T3[k],"same_OR":v[0]==RUIJIN_T3[k][0],
        "Wald_p_if_abstract_OR_and_log_CI_same_fit":p_implied_by_log_wald(*v[:3]),
        "Wald_p_if_table3_OR_and_log_CI_same_fit":p_implied_by_log_wald(*RUIJIN_T3[k][:3]),
        } for k,v in RUIJIN_ABSTRACT.items()],
    "MoCA":{"abstract_and_section1_2_1":"score > 26 defines impairment",
            "table3_footnote_and_discussion":"score < 26 defines impairment",
            "value_26":"negative under both printed strict inequalities"},
    "RBD":{"table3_footnote_prints":{"yes":1,"no":2},"table3_beta":.665,
           "conditional_OR_yes_vs_no_if_entered_as_numeric_given_printed_codes":math.exp(-.665)},
}
assert sum(x["same_OR"] for x in rj["abstract_vs_table3_effects"])==1
assert rj["CER"]["minimum_gap_in_low_count_OR_only"]==61
assert rj["CER"]["minimum_gap_in_low_count_Wald_OR_and_CI"]==110

# Synthetic boundary controls; these are arithmetic fixtures, not study data.
# x=(0,0,10,10): n=4, mu=5, sample SD=sqrt(100/3), threshold=0. The bound is attained.
n,mu,d=4,5,5
v=100/n
fixture=n*v/(v+d*d)
assert abs(fixture-2)<1e-12
# Rank-preserving positive recoding: observations are artificial, no RNG seed search.
x=[1,2,4,6,7]
assert sorted(range(len(x)),key=lambda i:x[i])==sorted(range(len(x)),key=lambda i:59.48*x[i])

print(json.dumps({
    "inputs":"transcribed aggregate source cells only; read sources.json for locator and PDF",
    "chengdu_2026":cdu,"ruijin_2023":rj,
    "arithmetic_controls":{"one_sided_moment_bound_attained":fixture,"positive_unit_conversion_preserves_ranks":True},
},ensure_ascii=False,indent=2,sort_keys=True))
