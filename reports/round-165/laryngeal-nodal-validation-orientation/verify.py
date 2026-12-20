#!/usr/bin/env python3
"""Recompute published aggregate laryngeal nodal validation checks, offline."""
from fractions import Fraction as Q
from math import erfc, exp, factorial, lgamma, log, pi, sqrt
import json

def rounded(x, k, scale=1000):
    return Q(2*k-1,2*scale) <= x < Q(2*k+1,2*scale)

def cm_stats(p,n,tp,tn):
    fn,fp=p-tp,n-tn
    total=p+n
    chance=p*(tp+fp)+n*(tn+fn)
    return dict(se=Q(tp,p),sp=Q(tn,n),acc=Q(tp+tn,total),
                kappa=Q(total*(tp+tn)-chance,total*total-chance))

def table_grid(p,n,acc,se,sp,kappa=None):
    result=[]
    for tp in range(p+1):
        if not rounded(Q(tp,p),se):
            continue
        for tn in range(n+1):
            val=cm_stats(p,n,tp,tn)
            if rounded(val["sp"],sp) and rounded(val["acc"],acc) and (kappa is None or rounded(val["kappa"],kappa)):
                result.append([tp,n-tn,p-tp,tn])
    return result

loo_disease=table_grid(40,245,905,980,450,522)
loo_nondisease=table_grid(245,40,905,980,450,522)
tenfold_pooled=table_grid(245,40,905,980,450,483)
assert loo_disease == tenfold_pooled == []
assert loo_nondisease==[[240,22,5,18]]
assert table_grid(40,245,905,450,980,522)==[[18,5,22,240]]
assert table_grid(245,40,905,980,450)==loo_nondisease
nondisease_metrics=cm_stats(245,40,240,18)
disease_metrics=cm_stats(40,245,18,240)

def odds_risk(a,b,c,d):
    odds=Q(a*d,b*c)
    beta=log(odds)
    se=sqrt(1/a+1/b+1/c+1/d)
    z=beta/se
    return dict(odds_ratio=odds,risk_ratio=Q(a,a+b)/Q(c,c+d),
                exposed_rate=Q(a,a+b),reference_rate=Q(c,c+d),
                normal_wald_z=z,normal_wald_p=erfc(abs(z)/sqrt(2)))

cells={"non_scc_vs_scc_as_table1":[39,242,1,3],
       "scc_vs_non_scc_reverse":[1,3,39,242],
       "hypopharynx_vs_larynx":[13,5,27,240],
       "stage3_4_vs_stage1_2":[32,53,8,192],
       "male_vs_female":[38,237,2,8],
       "diabetes_vs_none":[2,23,38,222]}
effects={k: dict(cells=v,**odds_risk(*v)) for k,v in cells.items()}
assert effects["non_scc_vs_scc_as_table1"]["odds_ratio"]==Q(117,242)
assert rounded(effects["scc_vs_non_scc_reverse"]["odds_ratio"],2068)
assert rounded(effects["hypopharynx_vs_larynx"]["odds_ratio"],23111)
assert rounded(effects["stage3_4_vs_stage1_2"]["odds_ratio"],14491)
assert rounded(effects["male_vs_female"]["odds_ratio"],641)
assert rounded(effects["diabetes_vs_none"]["odds_ratio"],508)

def ttail(t,df):
    """Two-sided tail from the integral of the standard Student density."""
    N=8192
    x=abs(t)
    h=x/N
    k=exp(lgamma((df+1)/2)-lgamma(df/2)-.5*log(pi*df))
    f=lambda v:k*(1+v*v/df)**(-(df+1)/2)
    area=h*(f(0)+f(x)+sum((4 if i%2 else 2)*f(i*h) for i in range(1,N)))/3
    return 1-2*area

n0,n1=110,51
m0,m1,s0,s1=22.96,22.22,3.23,4.51
u,v=s0*s0/n0,s1*s1/n1
tw=(m0-m1)/sqrt(u+v)
dfw=(u+v)**2/(u*u/(n0-1)+v*v/(n1-1))
tpool=(m0-m1)/sqrt(((n0-1)*s0*s0+(n1-1)*s1*s1)/(n0+n1-2)*(1/n0+1/n1))
dft=n0+n1-2
p2=ttail(tw,dfw)
assert rounded(Q(p2/2),148)
wbc_t=(7.1987-6.892)/sqrt(((n0-1)*2.17**2+(n1-1)*2.36**2)/dft*(1/n0+1/n1))
wbc_p=ttail(wbc_t,dft)
assert rounded(Q(wbc_t),811) and rounded(Q(wbc_p),418)
pmin=erfc(1.0525/sqrt(2))
assert pmin>.1485

def chisq_df8(x):
    return exp(-x/2)*sum((x/2)**j/factorial(j) for j in range(4))

hl_in=[5.252,10.581,14.649,3.456,12.655,9.273]
hl_p_ticks=[730,227,66,903,124,320]
h_l=[dict(chi_square=x,reference_df8_p=chisq_df8(x),published_p=y/1000)
     for x,y in zip(hl_in,hl_p_ticks)]
assert all(rounded(Q(v["reference_df8_p"]),y) for v,y in zip(h_l,hl_p_ticks))
res=dict(wu_leave_one_out=dict(n=285,metastasis_total=40,nonmetastasis_total=245,
                same_published_rates_disease_positive=loo_disease,
                same_published_rates_nonmetastasis_positive=loo_nondisease,
                tpfpfntn_if_metastasis_positive=[18,5,22,240],
                reconstructed_no_metastasis_positive=nondisease_metrics,
                reconstructed_metastasis_positive=disease_metrics,
                ten_fold_same_rates_and_kappa483_under_single_pool=tenfold_pooled),
         wu_table1_table2=effects,
         tian_bmi=dict(unweighted_equal_variance_t=tpool,equal_variance_double_p=ttail(tpool,dft),
                welch_t=tw,welch_df=dfw,welch_double_p=p2,welch_single_p=p2/2,
                minimal_double_p_given_any_standard_df_and_t_rounding=pmin,
                neighbor_wbc_pooled_rounding_example=dict(group_means=[6.892,7.1987],absolute_t=wbc_t,double_p=wbc_p)),
         tian_hl_df8_compatibility=h_l)
print(json.dumps(res,default=lambda f: float(f),indent=2,sort_keys=True))
