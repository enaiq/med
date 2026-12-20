#!/usr/bin/env python3
"""Offline: reproduce selected published aggregate checks. Stdlib only."""
import json
import math
import sys
from fractions import Fraction as Q
from pathlib import Path

p = Path(__file__).with_name('inputs.json') if len(sys.argv) == 1 else None
D = json.loads(p.read_text() if p else sys.argv[1])
def band(s):
    w = Q(1, 2 * 10**len(s.partition('.')[2]))
    return Q(s)-w, Q(s)+w
def rnd(x):
    return round(float(x),9)
def prob(x):
    return float(f'{x:.12g}')
def bfrac(a,b,x):
    qab,qap,qam=a+b,a+1,a-1
    c,d,h=1.0,1-qab*x/qap,1.0
    tiny=1e-300
    d=1/max(d,tiny)
    h=d
    for m in range(1,501):
        m2=2*m
        for aa in (m*(b-m)*x/((qam+m2)*(a+m2)),
                   -(a+m)*(qab+m)*x/((a+m2)*(qap+m2))):
            d=1+aa*d;c=1+aa/c
            d=1/(d if abs(d)>tiny else tiny); c=c if abs(c)>tiny else tiny
            step=d*c;h*=step
        if abs(step-1)<2e-14:
            return h
    raise ArithmeticError('incomplete beta did not converge')
def incbeta(a,b,x):
    if x<=0: return 0.0
    if x>=1: return 1.0
    m=math.exp(math.lgamma(a+b)-math.lgamma(a)-math.lgamma(b)+a*math.log(x)+b*math.log1p(-x))
    if x < (a+1)/(a+b+2): return m*bfrac(a,b,x)/a
    return 1-m*bfrac(b,a,1-x)/b
def t_p(t,df):
    return incbeta(df/2,.5,df/(df+t*t))
assert abs(t_p(1,1)-.5)<1e-12 and abs(t_p(0,28)-1)<1e-12

def li():
    a=D['Li2015'];n=a['cohort_enrolled']
    # D_i=4-GDS_i. Since D is an integer in [-3,3],
    # 2*1[D>0] >= 3D-D**2, with equality at D=0,1,2 only.
    dlo,dhi=[4-x for x in reversed(band(a['baseline_gds_mean']))]
    slo,shi=band(a['baseline_gds_sd'])
    m=[]
    for S in range(math.ceil(n*dlo),math.floor(n*dhi)+1):
        qlo=(n-1)*slo*slo+Q(S*S,n); qhi=(n-1)*shi*shi+Q(S*S,n)
        for SS in range(math.ceil(qlo),math.floor(qhi)+1):
            if (SS-S)%2: continue
            k=(3*S-SS)//2
            # At equality each observation has D=0,1,2, hence
            # integer counts for D=1,2 are forced by the moments.
            count1=2*S-SS; count2=(SS-S)//2
            eq=min(count1,count2,n-count1-count2)>=0
            m.append((k,eq))
    min_k=min(k for k,_ in m)
    strengthened=min(k+(not eq) for k,eq in m)
    assert any(k==strengthened and eq for k,eq in m)
    # With unknown complete n<=96, bound the entire wide rounding
    # interval by using d_lo and the largest sample to population factor.
    proportion=(3*dlo-dlo*dlo-Q(n-1,n)*shi*shi)/2
    assert 0<=dlo<=dhi<1.5
    pairs=[]
    for label,r,p in a['spearman']:
        rl,rh=map(float,band(r)); pl,ph=map(float,band(p))
        valid=[]
        for j in range(3,n+1):
            # Transform t=r*sqrt((n-2)/(1-r^2)); monotone in |r|.
            lower=incbeta((j-2)/2,.5,1-rh*rh)
            upper=incbeta((j-2)/2,.5,1-rl*rl)
            if lower<=ph and upper>=pl: valid.append(j)
        pairs.append(dict(label=label,printed_r=float(r),printed_p=float(p),
                          n_range=[min(valid),max(valid)],compatible_n_count=len(valid),
                          p_if_n_96=rnd(incbeta((n-2)/2,.5,1-float(r)**2))))
    common=set.intersection(*(set(range(d['n_range'][0],d['n_range'][1]+1)) for d in pairs))
    directions=[]
    for label,b,f,t in a['outcomes']:
        delta=Q(f)-Q(b)
        # Baseline minus follow-up convention predicts the observed t sign.
        assert delta*Q(t)<0
        directions.append(dict(label=label,delta_4y_minus_baseline=rnd(delta)))
    return dict(baseline_ordinal_moment_bound=dict(min_count_loose=min_k,
                        sharp_min_count_if_n96=strengthened,
                        share_if_n96=rnd(Q(strengthened,n)),
                        lower_share_with_unknown_n_at_most_96=rnd(proportion),
                        possible_rounded_sum_square_pairs=len(m)),
                directions=directions,numeric_decreases=sum(d['delta_4y_minus_baseline']<0 for d in directions),
                correlation_t_approximation=pairs,
                common_n_for_correlation_t_approximation=sorted(common))

def huang():
    a=D['Huang2023']; n=a['n_per_arm']; checked=[]
    for name,m1,s1,m0,s0,t,p in a['table1']+a['table2']+[
           ['Baseline age',*a['age']['mean_sd'][0],*a['age']['mean_sd'][1],None,None]]:
        m1l,m1h=map(float,band(m1)); m0l,m0h=map(float,band(m0))
        s1l,s1h=map(float,band(s1)); s0l,s0h=map(float,band(s0))
        dlo,dhi=m1l-m0h,m1h-m0l
        abslo=0 if dlo<=0<=dhi else min(abs(dlo),abs(dhi))
        abshi=max(abs(dlo),abs(dhi))
        lo=abslo*math.sqrt(n/(s1h*s1h+s0h*s0h))
        hi=abshi*math.sqrt(n/(s1l*s1l+s0l*s0l))
        t0=abs(float(m1)-float(m0))*math.sqrt(n/(float(s1)**2+float(s0)**2))
        d1,d0=float(s1)**2/n,float(s0)**2/n
        dfw=(d1+d0)**2*(n-1)/(d1*d1+d0*d0)
        ptlo,pthi=map(float,band(t)) if t else (None,None)
        checked.append(dict(row=name,published_t=float(t) if t else None,published_p=p,
          independent_abs_t=rnd(t0), independent_pooled_p=prob(t_p(t0,2*n-2)),
          welch_df=rnd(dfw),independent_welch_p=prob(t_p(t0,dfw)),
          abs_t_rounding_limits=[rnd(lo),rnd(hi)],
          published_t_rounding_compatible=(not(hi<ptlo or lo>pthi)) if t else None,
          p_if_published_t_and_pooled_df=prob(t_p(float(t),2*n-2)) if t else None))
    composite=[]
    for name,m1,_,m0,*_rest in a['table1'][2:]:
        for arm, mean in [('observation',m1),('control',m0)]:
            lo,hi=band(mean)
            possible=[]
            for j in range(1,n+1):
                kk=[k for k in range(j,22*j+1) if j*lo<=k<=j*hi]
                if kk: possible.append(j)
            composite.append(dict(row=name,arm=arm,published_mean=float(mean),
              n_15_possible=n in possible,compatible_n_at_most_15=possible,
              within_unmodified_BIMS=float(lo)<=a['bims_scale'][1],
              within_unmodified_GDS=float(lo)<=a['gds_scale'][1]))
    sat=a['table3']
    tbl=[sat['observation'],sat['control']]
    def pearson_chi(rows):
        total=sum(map(sum,rows))
        out=0.0
        for row in rows:
            for obs,col in zip(row,zip(*rows)):
                exp=sum(row)*sum(col)/total
                out+=(obs-exp)**2/exp
        return out
    T=pearson_chi(tbl); C=pearson_chi([[row[0],sum(row[1:])] for row in tbl])
    # Hypergeometric tail conditional on the 3 printed dissatisfied
    # participants, equally sized independent arms, and fixed margins.
    weights=[math.comb(n,k)*math.comb(n,3-k) for k in range(4)]
    exact=sum(w for w in weights if w<=weights[0])/sum(weights)
    outcomes=dict(three_level_pearson_chisq=rnd(T),
                   three_level_pearson_p=prob(math.exp(-T/2)),
                   satisfaction_binary_chisq=rnd(C),
                   satisfaction_binary_pearson_p=prob(math.erfc(math.sqrt(C/2))),
                   satisfaction_binary_fisher_p=prob(exact),
                   p_for_printed_chisq_df1=prob(math.erfc(math.sqrt(float(sat['printed_chisq'])/2))))
    return dict(table1=checked[:4],table2=checked[4:8],baseline_age=checked[8],
                satisfaction=outcomes, raw_integer_sum_implied_mean_grid=composite)

def yu():
    b=D['Yu2025']; a=D['Huang2023']; n=b['n_per_arm']
    mo=b['post_means_sd'][1]; rows=[]
    for label,m,s in [('observation',mo[1],mo[2]),('control',mo[3],mo[4])]:
        ok=[]; moments=[]; population_moments=[]
        ml,mh=band(m); sl,sh=band(s)
        for j in range(2,n+1):
            for total in range(math.ceil(j*ml),math.floor(j*mh)+1):
                ok.append(j)
                ql=(j-1)*sl**2+Q(total**2,j)
                qh=(j-1)*sh**2+Q(total**2,j)
                if any((k-total)%2==0 for k in range(math.ceil(ql),math.floor(qh)+1)):
                    moments.append(j)
                pl=j*sl**2+Q(total**2,j)
                ph=j*sh**2+Q(total**2,j)
                if any((k-total)%2==0 for k in range(math.ceil(pl),math.floor(ph)+1)):
                    population_moments.append(j)
        trunc=any(n*Q(m)<=k<n*(Q(m)+Q(1,100))
                  for k in range(math.floor(n*Q(m)),math.ceil(n*(Q(m)+Q(1,100)))+1))
        rows.append(dict(arm=label,possible_n_for_integer_mean=sorted(set(ok)),
                         possible_n_passing_mean_sample_sd_arithmetic=sorted(set(moments)),
                         possible_n_passing_mean_population_sd_arithmetic=sorted(set(population_moments)),
                         n_30_possible=n in ok,n_30_possible_mean_truncation=trunc))
    compared=[]
    for i,name in enumerate(['quality of life/ADL','MoCA vs BIMS/GDS']):
        x=b['post_means_sd'][i]; y=a['table1'][2*i+1]
        for arm, idx in [('observation',1),('control',3)]:
            compared.append(dict(role=name,arm=arm,
                abs_mean_difference=rnd(abs(Q(x[idx])-Q(y[idx]))),
                abs_sd_difference=rnd(abs(Q(x[idx+1])-Q(y[idx+1])))))
    return dict(standard_moca_grid=rows,
                common_n_for_both_raw_moca_means=sorted(set(rows[0]['possible_n_for_integer_mean']) &
                                                         set(rows[1]['possible_n_for_integer_mean'])),
                cross_article_post_test_comparison=compared,
                identical_followup_months=a['followup_adl_months']==b['followup_adl_months'])


o=dict(Li2015=li(),Huang2023=huang(),Yu2025=yu())
assert o['Li2015']['baseline_ordinal_moment_bound']['sharp_min_count_if_n96']==32
assert o['Li2015']['numeric_decreases']==2
assert not o['Li2015']['common_n_for_correlation_t_approximation']
assert not any(x['published_t_rounding_compatible'] for x in o['Huang2023']['table1'] + o['Huang2023']['table2'])
assert not any(x['n_30_possible'] for x in o['Yu2025']['standard_moca_grid'])
assert not o['Yu2025']['standard_moca_grid'][0]['possible_n_passing_mean_sample_sd_arithmetic']
print(json.dumps(o,ensure_ascii=False,indent=2))
