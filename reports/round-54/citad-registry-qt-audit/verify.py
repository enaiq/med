#!/usr/bin/env python3
"""Recompute CitAD registry comparisons, exact 2x2 tests and public-figure aggregate OLS."""
from decimal import Decimal
from math import comb, exp, lgamma, log, log1p, sqrt
from pathlib import Path
import json
S=json.loads((Path(__file__).resolve().parent/'inputs.json').read_text())
r=S['trial_NCT00898807'];q=S['qt14'];g=S['fig3_digitization']
def fexact(a,n,b,m):
    K=a+b;den=comb(n+m,K);w0=comb(n,a)*comb(m,b)
    mass=[comb(n,i)*comb(m,K-i) for i in range(max(0,K-m),min(K,n)+1)]
    return sum(w for w in mass if w<=w0)/den
def cqt(v,a,b):
    return [(100*x/n) for x,n in zip(v,[a,b])]
def betacf(a,b,x):
    # Lentz evaluation of the regularized incomplete beta continued fraction.
    tiny=1.e-300;c=1.;d=1.-(a+b)*x/(a+1.)
    d=1./(d if abs(d)>tiny else tiny);h=d
    for m in range(1,150):
        aa=m*(b-m)*x/((a+2*m-1)*(a+2*m))
        d=1.+aa*d;c=1.+aa/c;d=1./(d if abs(d)>tiny else tiny);c=c if abs(c)>tiny else tiny;h*=d*c
        aa=-(a+m)*(a+b+m)*x/((a+2*m)*(a+2*m+1))
        d=1.+aa*d;c=1.+aa/c;d=1./(d if abs(d)>tiny else tiny);c=c if abs(c)>tiny else tiny
        h0=d*c;h*=h0
        if abs(h0-1.)<1.e-14:break
    return h
def ibeta(a,b,x):
    if x<=0:return 0.
    if x>=1:return 1.
    b0=exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log1p(-x))
    if x<(a+1)/(a+b+2):return b0*betacf(a,b,x)/a
    return 1-b0*betacf(b,a,1-x)/b
def tp(t,df):
    return ibeta(df/2,.5,df/(df+t*t))
def tcrit(df):
    a,b=0.,15.
    for _ in range(60):
        m=(a+b)/2
        if tp(m,df)>0.05:a=m
        else:b=m
    return (a+b)/2
def inv(m):
    n=len(m); v=[u[:]+[float(i==j) for j in range(n)] for i,u in enumerate(m)]
    for i in range(n):
        j=max(range(i,n),key=lambda u:abs(v[u][i]));v[i],v[j]=v[j],v[i]
        k=v[i][i];v[i]=[x/k for x in v[i]]
        for j in range(n):
            if i!=j:
                k=v[j][i];v[j]=[x-k*y for x,y in zip(v[j],v[i])]
    return [u[n:] for u in v]
def ols(u,v,adjust=True,interaction=False):
    n,x,y,xx,xy,yy,ge,gt=[a+b for a,b in zip(u,v)]
    M=[[n,x],[x,xx]];m=[y,xy]
    if adjust:
        n1,x1,y1,*_=u
        M=[[n,x,n1],[x,xx,x1],[n1,x1,n1]];m=[y,xy,y1]
    if interaction:
        n1,x1,y1,xx1,xy1,*_=u
        M=[[n,x,n1,x1],[x,xx,x1,xx1],[n1,x1,n1,x1],[x1,xx1,x1,xx1]];m=[y,xy,y1,xy1]
    C=inv(M);beta=[sum(a*b for a,b in zip(row,m)) for row in C]
    df=n-len(m);rss=yy-sum(a*b for a,b in zip(beta,m))
    se=[sqrt(C[i][i]*rss/df) for i in range(len(m))]
    k=tcrit(df)
    return {name:{'coef':b,'se':s,'95CI':[b-k*s,b+k*s],'p':tp(abs(b/s),df),'df':df}
            for name,b,s in zip(['intercept','baseline_slope','randomized_arm_difference','baseline_by_arm_interaction'],beta,se) if name!='intercept'}
out={'registry_NCT00898807':{},'chronology':{},'qt_fisher':{},'qt_fig3':{},'conditional_NPI_2016':{}}
p=r['posted_results']
for k in ['CMAI','NPI_A']:
    eq=[Decimal(str(i))==Decimal(str(j))
        for w,z in zip(p[k]['values_by_arm_mean_spread'],r['jama_T1_baseline_'+k]) for i,j in zip(w,z)]
    assert all(eq)
    x=p[k]['denoms'];y=r['jama_T2_9wk_cmai_npi_n']
    out['registry_NCT00898807'][k]={'matches_to_jama_T1_baseline':sum(eq),'posted_n_and_JAMA_week9_n':[x,y],
        'difference_posted_n_minus_week9_n':sum(x)-sum(y),'reported_means':[p[k]['values_by_arm_mean_spread'],r['jama_T2_9wk_'+k]],
        'placebo_raw_week9_mean_sd':r['rosenberg_T1_placebo_9wk_N_CMAI_NPI_A'][1:3] if k=='CMAI' else r['rosenberg_T1_placebo_9wk_N_CMAI_NPI_A'][3:]}
    assert x==r['jama_T2_any_followup_NBRS_n'] and x!=y
c,p0=r['jama_T2_9wk_CGIC_category_counts_best_to_worst']
assert [sum(c),sum(p0)]==p['CGIC']['denoms']
out['registry_NCT00898807']['positive_controls']={'NBRS_arm_values_match_SDs_SE_label_distinguished':
 [list(map(float,j)) for j in p['NBRS']['values_by_arm_mean_spread']]==r['jama_T2_9wk_NBRS'],
 'CGIC_top_two_pct':[100*sum(c[:2])/sum(c),100*sum(p0[:2])/sum(p0)],
 'CGIC_top_two_binary_crude_OR':sum(c[:2])*sum(p0[2:])/(sum(c[2:])*sum(p0[:2])),
 'CGIC_original_adjusted_proportional_odds_or':r['jama_T2_9wk_CGIC_OR_CI_p'][0]}
counts=[a+b for a,b in zip(q['before_FDA'],q['interim'])]
assert sum(counts)==q['jama_premonitor']==138
assert [a+b for a,b in zip(counts,q['enrolled_after'])]==q['N']
assert [a-b+c for a,b,c in zip(q['enrolled_after'],q['from_postintake_missing_pair'],q['from_prior_enrollment_with_pair'])]==q['pair_n']
out['chronology']={'reconstruction_N':[sum(counts),sum(q['enrolled_after']),sum(q['N'])],
 'PLOS_text_implied_total':q['text_premonitor']+sum(q['enrolled_after']),
 'paired_ECG':q['pair_n'],'any_followup_ECG':q['any_followup_ecg_n'],'sex_cutoff_difference_female_ms':q['JAMA_male_female_QTc_cutoffs'][1]-q['PLOS_male_female_QTc_cutoffs'][1]}
a,b=q['prolonged_events'];m,n=q['any_followup_ecg_n'];c,d=q['increase30_events'];j,k=q['pair_n']
out['qt_fisher']={'any_prolonged_as_tabulated':fexact(a,m,b,n),'any_prolonged_swap_only_denominators':fexact(a,n,b,m),
                  'any_prolonged_exclude_1_placebo_event':fexact(a,m,b-1,n-1),
                  'increase_30ms_as_tabulated':fexact(c,j,d,k),'increase_30ms_exclude_1_placebo_event':fexact(c,j,d-1,k-1)}
assert round(out['qt_fisher']['any_prolonged_as_tabulated'],3)==.340
assert round(out['qt_fisher']['any_prolonged_swap_only_denominators'],3)==.611
assert round(out['qt_fisher']['increase_30ms_as_tabulated'],3)==.046
a0=g['citalopram'];b0=g['placebo'];b1=g['placebo_excluding_leftmost_high_change']
assert [a0[0],b0[0],b1[0]]==[22,22,21] and [a0[6],b0[6]]==q['increase30_events']
for name,v in [('main',b0),('without_leftmost',b1)]:
    out['qt_fig3'][name]={'model_adjusted':ols(a0,v),'model_unadjusted_pooled':ols(a0,v,False),'model_with_group_interaction':ols(a0,v,True,True),
    'means_change':[a0[2]/a0[0],v[2]/v[0]],'counts_rounded_ge30_and_gt30':[[a0[6],v[6]],[a0[7],v[7]]]}
for name in ['hallucination','sleep']:
    d=S['leo16'];m,n=d['all_week9_N'];a,b=d[name+'_presence_n']
    out['conditional_NPI_2016'][name]={'presence_rates_pct':cqt([a,b],m,n),
       'presence_fisher_unadjusted_not_GEE':fexact(a,m,b,n),
       'presence_adjusted_OR_CI_p':d[name+'_presence_OR_CI_p'],
       'conditional_symptomatic_severity_medians':d[name+'_conditional_severity_medians'],
       'conditional_symptomatic_severity_p':d[name+'_conditional_p']}
print(json.dumps(out,ensure_ascii=False,indent=2))
