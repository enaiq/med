#!/usr/bin/env python3
"""Offline audit of printed aggregate fields only; no patient data or network."""
from fractions import Fraction as Q
from itertools import product
import json
from math import ceil, erfc, exp, lgamma, pi, sqrt

SIZES = (24, 20, 17)  # Table 2 order NC, MCI, AD.
BASE = {
    "age": (("60.25","65.95","68.18"), ("4.67","9.79","6.52"), "6.815"),
    "BMI": (("22.42","23.23","21.98"), ("2.60","2.31","3.01"), "1.093"),
    "MMSE": (("28.00","23.05","16.65"), ("0.98","2.01","2.34"), "201.731"),
}
ROI = ("frontal-right","frontal-left","temporal-right","temporal-left",
       "SN-right","SN-left","amygdala-right","amygdala-left","hippocampus-right",
       "hippocampus-left","putamen-right","putamen-left","thalamus-right","thalamus-left")
T6 = [["0.500","0.599","0.167","0.849","0.273","0.779"],["0.692","0.488","1.133","0.253","0.571","0.567"],["0.100","0.907","<0.001","0.979","0.091","0.936"],["0.700","0.470","1.818","0.081","2.545","0.014"],["0.200","0.860","1.167","0.233","1.091","0.273"],["0.429","0.661","0.375","0.711","<0.001","0.992"],["0.111","0.892","0.636","0.490","0.600","0.546"],["1.000","0.294","1.091","0.274","0.200","0.846"],["1.143","0.235","3.500","0.001","2.857","0.010"],["1.000","0.318","3.200","0.003","2.300","0.022"],["0.444","0.635","0.800","0.424","0.400","0.682"],["1.600","0.105","2.182","0.034","0.727","0.442"],["0.583","0.571","0.615","0.540","1.154","0.246"],["0.286","0.778","1.000","0.323","1.333","0.196"]]
CONTRAST = ("NC/MCI","NC/AD","MCI/AD")
# The implied positive class is the first class in the printed "vs." label.
# q is a printed thousandth of the proportion, corresponding to 0.1 percentage point.
T7 = [
 ("APT-frontal-right-AD/NC",17,24,832,1000,583),
 ("APT-SN-left-AD/MCI",17,20,824,941,600),
 ("APT-putamen-right-MCI/NC",20,24,788,950,529),
 ("QSM-amygdala-left-AD/NC",17,24,987,942,958),
 ("QSM-amygdala-right-AD/MCI",17,20,865,1000,600),
 ("QSM-hippocampus-left-AD/MCI",17,20,865,706,950),
 ("QSM-amygdala-left-MCI/NC",20,24,838,650,1000),
 ("ADC-hippocampus-right-AD/NC",17,24,843,941,667),
 ("ADC-hippocampus-left-AD/MCI",17,20,762,882,600),
 ("combined-AD/NC-sec2.6",17,24,988,1000,958),
]


def r9(x):
    return round(float(x),9)


def options(n,q,scale=1000):
    return [k for k in range(n+1) if (2*q-1)*n <= scale*2*k < (2*q+1)*n]


def f_ordinary(means,sds):
    n = sum(SIZES)
    mu = sum(x*m for x,m in zip(SIZES,means))/n
    ssb = sum(x*(m-mu)**2 for x,m in zip(SIZES,means))
    ssw = sum((x-1)*s*s for x,s in zip(SIZES,sds))
    return ssb*(n-3)/(2*ssw)


def f_welch(means, variances):
    ws = [n/v for n,v in zip(SIZES,variances)]
    m = sum(w*x for w,x in zip(ws,means))/sum(ws)
    z = sum((1-w/sum(ws))**2/(n-1) for w,n in zip(ws,SIZES))
    f = sum(w*(x-m)**2 for w,x in zip(ws,means)) / (2*(1+z/4))
    return f, 8/(3*z)


def sum_moments(n,m,sd):
    h = Q(1,200)
    out = []
    for s in range(30*n+1):
        if not (m-h <= Q(s,n) < m+h):
            continue
        lo = (n-1)*(sd-h)**2+Q(s*s,n)
        hi = (n-1)*(sd+h)**2+Q(s*s,n)
        # x^2 and x have the same parity for integer scores.
        out += [[s,z] for z in range(ceil(lo),ceil(hi)) if (z-s)%2==0]
    return out


def t_p(t,df):
    # Composite Simpson integration of the centered Student density.
    if not t:
        return 1.0
    k = 4096
    h = t/k
    a = exp(lgamma((df+1)/2)-lgamma(df/2))/sqrt(df*pi)
    d = lambda x: a*(1+x*x/df)**(-(df+1)/2)
    return max(0.0,1-2*h/3*(d(0)+d(t)+sum((4 if i%2 else 2)*d(h*i) for i in range(1,k))))


base = {}
h=Q(1,200)
for name,(means,sds,printed) in BASE.items():
    m,s,fp = tuple(map(Q,means)),tuple(map(Q,sds)),Q(printed)
    # The between-group sum of squares is convex in the group means.
    # Its maximum occurs at a box vertex. Minimum SDs minimize the denominator.
    upper = max(f_ordinary(me,tuple(x-h for x in s)) for me in product(*[(x-h,x+h) for x in m]))
    f = f_ordinary(m,s)
    record = {"printed_F":float(fp),"center_replay_F":r9(f),"ordinary_equal_variance_ANOVA_F_upper_bound":r9(upper),
              "center_replay_F_df_2_58_p":float((1+float(f)/29)**-29)}
    # Explicit continuous path holding all printed means fixed except if needed:
    # endpoints are valid trajectories, not bounds.
    candidates = [f_ordinary(me,sd) for me in product(*[(x-h,x+h) for x in m])
                  for sd in (tuple(x-h for x in s),tuple(x+h for x in s))]
    record["printed_F_between_two_rounding_box_examples"] = min(candidates) <= fp <= max(candidates)
    if name == "MMSE":
        moments = [sum_moments(n,x,v) for n,x,v in zip(SIZES,m,s)]
        assert moments == [[[672,18838]],[[461,10703]],[[283,4799]]]
        sums, ss = zip(*(xs[0] for xs in moments))
        gm = sum(sums)
        bw = sum(Q(z*z,n) for z,n in zip(sums,SIZES))
        ssb,ssw = bw-Q(gm*gm,sum(SIZES)),sum(ss)-bw
        wf,wdf = f_welch(tuple(Q(z,n) for z,n in zip(sums,SIZES)),
            tuple(Q(q,n-1)-Q(s*s,n*(n-1)) for n,s,q in zip(SIZES,sums,ss)))
        record.update({"unique_group_sum_and_sum_squares":moments,
                       "ordinary_F_from_integer_score_moments":r9(ssb*58/(2*ssw)),
                       "Welch_F_from_same_integer_moments":r9(wf),"Welch_denominator_df":r9(wdf)})
        assert upper < fp-Q(1,2000)
    base[name]=record

t_rows=[]
for roi,row in zip(ROI,T6):
    for j,(t,p) in enumerate(zip(row[::2],row[1::2])):
        t_hi = 0.001 if t.startswith("<") else float(Q(t)+Q(1,2000))
        p_hi = float(Q(p)+Q(1,2000))
        lower = erfc(t_hi/sqrt(2))
        t_rows.append({"ROI":roi,"pair":CONTRAST[j],"printed_t":t,"printed_p":p,
                       "lower_possible_ordinary_two_sided_p":r9(lower),
                       "printed_p_box_below_normal_bound":p_hi<lower})

roc=[]
for name,np,nn,auc,se,sp in T7:
    a = options(2*np*nn,auc)
    roc.append({"row":name,"positive_negative":[np,nn],"printed_auc_se_sp_per_1000":[auc,se,sp],
                "TP_from_sensitivity":options(np,se),"TN_from_specificity":options(nn,sp),
                "AUC_half_win_numerators":a,"AUC_denominator":2*np*nn,
                "alternate_effective_positive_denominators_up_to_nominal":[[n,options(n,se)] for n in range(1,np+1) if options(n,se)],
                "alternate_effective_negative_denominators_up_to_nominal":[[n,options(n,sp)] for n in range(1,nn+1) if options(n,sp)]})
assert sum(bool(x["TP_from_sensitivity"] and x["TN_from_specificity"]) for x in roc)==8
assert sum(x["printed_p_box_below_normal_bound"] for x in t_rows)==24
assert round(base["MMSE"]["Welch_F_from_same_integer_moments"],3)==201.731
assert all(x["AUC_half_win_numerators"] for x in roc)
assert roc[3]["alternate_effective_positive_denominators_up_to_nominal"]==[]
assert roc[2]["alternate_effective_negative_denominators_up_to_nominal"]==[[17,[9]]]

# 61 complete participants and three fitted regressors (one interest plus two covariates).
ctrl=t_p(2.196,57)
assert round(ctrl,3)==.032
result={"Table2_base":base, "Table6":t_rows,
        "Table6_number_below_normal_p_floor":sum(x["printed_p_box_below_normal_bound"] for x in t_rows),
        "Table7_and_combined_ROC":roc,
        "controls":{"section2.5_t_2.196_df57_unadjusted_two_sided_P":r9(ctrl),
                    "Table6_right_hippocampus_NC_AD_t3.500_df56_unadjusted_two_sided_P":r9(t_p(3.5,56)),
                    "AUC_difference_combined_minus_QSM_on_assumed_same_grid":r9(Q(1,816)),
                    "Table7_negative_class_up_to24_compatible_with_52.9":roc[2]["alternate_effective_negative_denominators_up_to_nominal"],
                    "smallest_denominator_94.2_rounding":min(n for n in range(1,100) if options(n,942)),
                    "range_p_nominal_vs_table6_threshold": {"p":0.007,"alpha":r9(Q(1,280))}}}
print(json.dumps(result,indent=2,sort_keys=True))
