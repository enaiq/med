#!/usr/bin/env python3
"""Published aggregate constants only; no data, extra libraries, or I/O."""
from fractions import Fraction as F
from math import ceil, comb, erfc, exp, log, pi, sqrt
from statistics import NormalDist
import json

NORMAL = NormalDist()


def chisf1(chisq):
    return erfc(sqrt(chisq/2))


def chisf2(chisq):
    return exp(-chisq/2)


def chisf3(chisq):
    t=chisq/2
    return erfc(sqrt(t))+2*sqrt(t/pi)*exp(-t)


hr_max=2.0405
b_max=log(hr_max)
D=50
rare=13
info_all=D/4
rare_info=rare-rare**2/D
assert rare_info>26/4
ordinary_bound=info_all*b_max**2
binary_margin_bound=rare_info*b_max**2
event_floor=lambda p: ceil(4*NORMAL.inv_cdf(1-p/2)**2/b_max**2)
assert event_floor(.001)==86 and event_floor(.0005)==96
assert chisf1(ordinary_bound)>.001 and chisf1(binary_margin_bound)>chisf1(ordinary_bound)

obs_n=[13,30,7]
obs_pos=[7,23,7]
npos=sum(obs_pos)
assert sum(obs_n)==50 and npos==37
x2=g=0
for ni,oi in zip(obs_n,obs_pos):
    for o,e in ((oi,F(ni*npos,D)),(ni-oi,F(ni*(D-npos),D))):
        x2+=(o-e)**2/e
        if o>0:
            g+=2*o*log(o/e)
expect_weight=comb(obs_n[0],obs_pos[0])*comb(obs_n[1],obs_pos[1])*comb(obs_n[2],obs_pos[2])
summed=0
for a in range(obs_n[0]+1):
    for b in range(obs_n[1]+1):
        c=npos-a-b
        if 0<=c<=obs_n[2]:
            w=comb(obs_n[0],a)*comb(obs_n[1],b)*comb(obs_n[2],c)
            if w<=expect_weight:
                summed+=w
fexact=F(summed,comb(D,npos))
assert round(chisf1(4.925),3)==.026
assert round(chisf1(4.525),3)==.033
assert chisf2(10.0795)<.0125 and chisf3(10.0805)>.0135

def denoms(numerator,target,dp,top):
    x=F(target)
    d=F(1,2*10**dp)
    return [n for n in range(numerator,top+1)
            if x-d<=F(100*numerator,n)<x+d]

n_candidates=denoms(78,"61.4",1,227)
assert n_candidates==[127]
nas=n_candidates[0]
nrec=227-nas
assert F(33,nrec)==F(33,100)
pos=nas//2+1+nrec//2
overall_rank=(227+1)//2
assert pos==overall_rank
q1=(21,24,21)
q3=(95,73,83)
assert all(min(a,b)<=x<=max(a,b) for a,b,x in (q1,q3))

data={
    "she_2014": {
        "reported_cases": 50, "reported_positive_count":37, "reported_negative_count":13,
        "CD133_published_HR":2.040,
        "largest_HR_after_allowing_rounding":hr_max,
        "base_bound_chisq_max":ordinary_bound,
        "base_bound_p_min":chisf1(ordinary_bound),
        "events_required_if_p_less_than_0p001":event_floor(.001),
        "events_required_if_p_rounds_to_0p000":event_floor(.0005),
        "fitted_indicator_wald_information_max":rare_info,
        "fitted_indicator_wald_chisq_max":binary_margin_bound,
        "fitted_indicator_wald_p_min":chisf1(binary_margin_bound),
        "publication_grade_test_chisq":10.080,"publication_grade_test_p":.013,
        "grade_3x2_pearson_chisq":float(x2),"grade_3x2_pearson_p":chisf2(float(x2)),
        "grade_3x2_likelihood_ratio_chisq":g,"grade_3x2_likelihood_ratio_p":chisf2(g),
        "grade_3x2_fisher_freeman_halton_p":float(fexact),
        "grade_chisq_10p080_p_at_df2":chisf2(10.080),
        "grade_chisq_10p080_p_at_df3":chisf3(10.080),
        "one_df_controls":[chisf1(4.925),chisf1(4.525)]
    },
    "shanghai_2025": {
        "n":227,"primary_n_from_percent_and_total":nas,"recurrent_if_partition_n":nrec,
        "rank_of_pooled_ordinary_median":overall_rank,
        "guaranteed_at_or_below_larger_group_median":pos,
        "ordinary_group_median_prints":[42,40],"pooled_followup_median_print":43,
        "Q1_primary_recurrent_overall":list(q1),"Q3_primary_recurrent_overall":list(q3)
    },
    "ma_2018":{
        "n":50,"complete_incomplete_counts":[45,5],
        "chinese_univariate_pathology_label":"grade",
        "english_univariate_pathology_label":"stage",
        "both_multivariate_pathology_label":"grade"
    }
}
print(json.dumps(data,indent=2,sort_keys=True))
