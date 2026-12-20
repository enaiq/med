#!/usr/bin/env python3
"""Offline reconstruction using only aggregate journal values."""
from fractions import Fraction as F
from math import comb, erfc, exp, lgamma, log, sqrt
import json

rows = [
 # key, coefficient, SE, Wald, odds ratio, lower CI, upper CI, P value
 ("age", .609, .389, 2.449, 1.838, 1.524, 4.613, .041),
 ("grade", .935, .381, 6.022, 2.548, 1.870, 5.116, .015),
 ("location", 1.205, .926, 11.840, 2.903, 1.870, 5.116, .021),
 ("diameter", .495, .830, .355, 1.640, 1.321, 1.928, .000),
 ("pathological_stage", 1.124, .498, 5.094, 3.078, 2.374, 6.012, .000),
 ("node_metastasis", .131, .630, .043, 1.140, 1.045, 1.628, .000),
 ("no_adjuvant_chemotherapy", .372, .402, .856, 1.450, .984, 5.431, .234),
]
clinically_binary = {row[0] for row in rows[1:]}

def interval(x):
    return x-.0005,x+.0005

def chi_tail(x,k):
    if k%2:
        y=erfc(sqrt(x/2))
        a=.5
    else:
        y=exp(-x/2)
        a=1.
    while a<k/2:
        y+=exp(a*log(x/2)-x/2-lgamma(a+1))
        a+=1.
    return y

def intersect(bounds,x):
    lo,hi=interval(x)
    return bounds[1]>=lo and bounds[0]<=hi

def fisher22(a,b,c,d):
    n1,n2=a+b,c+d
    m=a+c
    w=comb(n1,a)*comb(n2,c)
    weights=[comb(n1,k)*comb(n2,m-k) for k in range(max(0,m-n2),min(m,n1)+1)]
    return F(sum(x for x in weights if x<=w),sum(weights))

def pearson22(a,b,c,d):
    return F((a+b+c+d)*(a*d-b*c)**2,(a+b)*(c+d)*(a+c)*(b+d))

def outcomes():
    fields=[
      ("grade",77,31,5.729,.017),
      ("location",89,34,5.308,.021),
      ("diameter",75,30,5.836,.016),
      ("pathological_stage",95,35,4.617,.032),
      ("node_metastasis",8,6,3.933,.047),
      ("no_adjuvant_chemotherapy",112,42,7.958,.005)]
    o=[]
    for key,s,d,w,p in fields:
        conf=[s,188-s,d,52-d]
        ch=pearson22(*conf)
        more=chi_tail(float(ch),1)
        o.append(dict(field=key,survival_group_count=s,death_group_count=d,
                      survival_rate=s/188,death_rate=d/52,published_pearson=w,published_p=p,
                      ordinary_pearson=float(ch),ordinary_p=more,
                      ordinary_fisher_probability_ordered_p=float(fisher22(*conf))))
        o[-1]["pearson_rounding_reproduced"] = intersect([float(ch),float(ch)],w)
        o[-1]["p_rounding_reproduced"] = intersect([more,more],p)
    assert [r["field"] for r in o if r["pearson_rounding_reproduced"] and r["p_rounding_reproduced"]]==["grade","location","pathological_stage","node_metastasis","no_adjuvant_chemotherapy"]
    return o

total,events=240,52
info_upper=F(events)*(1-F(events,total))/4
min_se=1/sqrt(float(info_upper))
details=[]
for name,b,se,w,or_,lo,hi,p in rows:
    beta=interval(b)
    se_range=interval(se)
    w_recomputed=(b/se)**2
    w_range=((beta[0]/se_range[1])**2,(beta[1]/se_range[0])**2)
    p_from_print=chi_tail(w,1)
    p_source_range=(chi_tail(w+.0005,1),chi_tail(w-.0005,1))
    or_window=[exp(x) for x in beta]
    wald95=[exp(b-1.96*se),exp(b+1.96*se)]
    ci_upper_limit=log((hi+.0005)/(lo-.0005))/3.92
    details.append(dict(
        field=name,published=dict(beta=b,se=se,wald=w,odds_ratio=or_,ci95=[lo,hi],p=p),
        from_beta_se=dict(wald_chi_square=w_recomputed,wald_chi_interval_from_print_rounding=w_range,
            wald_chi_square_agrees=intersect(w_range,w),odds_ratio=exp(b),
            odds_ratio_within_publication_rounding=intersect(or_window,or_),
            wald_95_ci=wald95,p_using_printed_wald=p_from_print,
            p_using_printed_wald_rounding_range=p_source_range,
            ordinary_p_is_compatible_with_p_print_or_less_than_001=(p_source_range[0]<.001 if p==0 else intersect(p_source_range,p))),
        ci95_width_max_ordinary_se=ci_upper_limit,
        ordinary_score_information_limit_contradiction=(ci_upper_limit<min_se) if name in clinically_binary else None))
assert [r["field"] for r in details if not r["from_beta_se"]["odds_ratio_within_publication_rounding"]]==["location"]
assert [r["field"] for r in details if r["ordinary_score_information_limit_contradiction"]]==[
    "grade","location","diameter","pathological_stage","node_metastasis"]
assert details[1]["published"]["ci95"]==details[2]["published"]["ci95"]
assert not any(r["from_beta_se"]["ordinary_p_is_compatible_with_p_print_or_less_than_001"] for r in details)

auc_original,upper_ci=F(".847"),F(".839")
auc_min_gap=auc_original-upper_ci-F(1,1000)
assert auc_min_gap==F(".007")
pairs=2*188*52
auc_rank_grid=sum(1 for n in range(pairs+1) if F(".8465")<=F(n,pairs)<F(".8475"))

hl=[]
for group,n,chi,p,lower_df,exact in [
    ("training",204,7.555,.478,8,True), ("internal",88,7.365,.392,7,True),
    ("external",268,6.175,.538,7,False)]:
    low=chi_tail(chi,lower_df)
    high=chi_tail(chi,lower_df+1)
    lo_outer=chi_tail(chi-.0005,lower_df)
    hi_outer=chi_tail(chi+.0005,lower_df+1)
    if exact: assert abs(low-p)<.0005
    else: assert lo_outer<p-.0005<p+.0005<hi_outer
    hl.append(dict(study_role=group,n=n,chi_square=chi,published_p=p,reference_integer_df=lower_df,
                   usual_p_current_df=low,usual_p_next_df=high,
                   max_usual_p_current_df=lo_outer,min_usual_p_next_df=hi_outer,usual_integer_df_hit=exact))
out=dict(
    linyi=dict(n=total,events=events,reference_follow_up_years=2,table1=outcomes(),table2=details,
               binary_logistic_information_upper=float(info_upper),
               binary_logistic_model_based_se_lower=min_se,
               published_auc=.847,published_auc_ci=[.805,.839],
               minimum_endpoints_gap_under_rounding=float(auc_min_gap),
               compatible_empirical_auc_grid_points=auc_rank_grid),
    changsha=dict(n_primary=292,external=268,n_development_events=53,
                  printed_auc=[.864,.831,.847],printed_ci=[[.807,.921],[.769,.892],[.783,.911]],
                  hl_calibration=hl)
)
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
