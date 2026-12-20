#!/usr/bin/env python3
"""Offline reconstruction. All inputs are published aggregate summaries."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import json
import math
import sys

D=json.loads(Path(__file__).with_name('inputs.json').read_text() if len(sys.argv)==1 else sys.argv[1])
def band(s):
    r=Q(1,2*10**len(s.partition('.')[2]))
    return Q(s)-r,Q(s)+r
def overlap(a,b):
    return max(a[0],b[0])<=min(a[1],b[1])
def rnd(q):
    return round(float(q),9)
def rr(xs):
    return list(map(rnd,xs))
def weighted(groups,pick):
    N=sum(g[0] for g in groups)
    return sum(g[0]*pick(g[1]) for g in groups)/N
def ab(x,y):
    d=(x[0]-y[1],x[1]-y[0])
    return (0 if d[0]<=0<=d[1] else min(abs(d[0]),abs(d[1])),max(abs(d[0]),abs(d[1])))
def moments(groups):
    n=sum(g[0] for g in groups)
    k=len(groups)
    mean=weighted(groups,Q)
    mb=[weighted(groups,lambda s,i=i:band(s)[i]) for i in range(2)]
    q=sum((ni-1)*Q(s)**2 for ni,_,s in groups)
    qb=[sum((ni-1)*band(s)[i]**2 for ni,_,s in groups) for i in range(2)]
    pairs=list(combinations(groups,2))
    b=sum(ni*nj*(Q(mi)-Q(mj))**2 for (ni,mi,_),(nj,mj,_) in pairs)/n
    # Pairwise identity for the between-group sum of squares. Taking
    # each difference bound independently is conservative jointly.
    bb=[sum(ni*nj*ab(band(mi),band(mj))[i]**2
            for (ni,mi,_),(nj,mj,_) in pairs)/n for i in range(2)]
    ff=[bb[0]*(n-k)/((k-1)*qb[1]),bb[1]*(n-k)/((k-1)*qb[0])]
    sb=[math.sqrt(float((qb[i]+bb[i])/(n-1))) for i in range(2)]
    return dict(N=n,mean=mean,mb=mb,sd=math.sqrt(float((q+b)/(n-1))),sb=sb,
                F=b*(n-k)/(q*(k-1)),fb=ff,msw=q/(n-k))
def result_mom(m,mean,sd,f=None):
    return dict(N=m['N'], reconstructed_mean=rnd(m['mean']),mean_bound=rr(m['mb']),
          printed_mean=mean,mean_compatible=overlap(m['mb'],band(mean)),
          reconstructed_sample_sd=rnd(m['sd']),sample_sd_bound=rr(m['sb']),
          printed_sd=sd,sample_sd_compatible=overlap(m['sb'],band(sd)),
          reconstructed_ordinary_F=rnd(m['F']),
          ordinary_F_bound=rr(m['fb']),printed_F=f,
          F_compatible=overlap(m['fb'],band(f)) if f else None)

def hou():
    a=D['Hou2019']; table=a['raw_table2']
    sib=next(row['groups'] for row in table if row['outcome']=='SIB')
    n,m,s=sib[2]
    gap=a['stage_sib_lower_severe']-band(m)[1]
    v=Q(n-1,n)*band(s)[1]**2
    # One-sided Cantelli; lower bound on count with X below cut.
    k=Q(n)*gap**2/(gap**2+v)
    n,m,s=sib[3]
    lo=band(m)[0]; cap=a['stage_sib_upper_very_severe']
    # Bhatia--Davis on the assumed conditional support [0, cap].
    assert lo>=cap/2
    sd_cap=math.sqrt(float(Q(n,n-1)*lo*(cap-lo)))
    out={row['outcome']:result_mom(moments(row['groups']),*row['overall'],row['printed_F']) for row in table}
    assert all(not e['F_compatible'] for e in out.values())
    return dict(severe_stage=dict(sib_gate=a['stage_sib_lower_severe'],lower_count_below_gate=rnd(k),ceiling_count=math.ceil(k)),
           very_severe_stage=dict(max_score_if_gate_enforced=cap,max_sample_sd=rnd(sd_cap),printed_sd_lower=rnd(band(s)[0])),
           table2=out)

def integer_counts(n,rate):
    lo,hi=band(rate)
    return list(range(math.ceil(n*lo),math.floor(n*hi)+1))

def huang():
    a=D['Huang2020']; t=a['tables']
    groups=t['partitions']; overall=t['total']
    vals={k:result_mom(moments(v),*overall) for k,v in groups.items()}
    p=[] 
    printed_subtotals=[overall[0],groups['Table 3 T-MMSE'][0][1],groups['Table 3 T-MMSE'][1][1],
                 groups['Table 4 CDR'][0][1],groups['Table 4 CDR'][1][1]]
    for (label,domain),g in zip(t['per_scale'].items(),printed_subtotals):
        interval=[sum(band(s)[i] for s in domain) for i in range(2)]
        p.append(dict(group=label,subdomains_sum=rnd(sum(map(Q,domain))),subdomains_bound=rr(interval),
             total=g,compatible=overlap(interval,band(g))))
    n0,n1=a['n_less_severe'],a['n_more_severe']
    n=n0+n1
    # Under the ordinary empirical AUC and Spearman midranks, 
    # Var(midrank)=(AUC-1/2)^2*n0*n1/rho^2.
    rlow=abs(band(a['cdr_spearman'])[1])
    aup=band(a['tsib_cdr_auc'])[1]
    vlim=(aup-Q(1,2))**2*n0*n1/rlow**2
    def rank_min_var(cap):
        # Cubic is convex; for fixed max block size, pack as many
        # full blocks as possible with a possible single remainder.
        large,remainder=divmod(n,cap)
        reduction=large*(cap**3-cap)+remainder**3-remainder
        return (Q(n*n-1,12)-Q(reduction,12*n))
    mmin=next(M for M in range(1,n+1) if rank_min_var(M)<=vlim)
    # If a q share are outside a single common score, all in [0,L],
    # Var(score)<=q/(1-q)*max(mu^2,(L-mu)^2). This is maximized at
    # q=1-minimum tied share and at one end of the rounded mu band.
    lo,hi=band(overall[0]); A,B=t['observed_score_range']
    rawvarmax=Q(n-mmin,mmin)*max((hi-A)**2,(B-lo)**2)
    rawsdmax=math.sqrt(float(Q(n,n-1)*rawvarmax))
    fp=integer_counts(n0,a['tsib_cdr_fpr_figure'])
    tp=integer_counts(n1,a['tsib_cdr_sensitivity_figure'])
    mcut=max(max(i+j,n-i-j) for i in fp for j in tp)
    # Existing report gives figure sensitivity to one decimal but the
    # abstract percentage to the nearest unit. Keep both separate.
    abstract_rate=Q(a['tsib_cdr_sensitivity_abstract_percent'])/100
    abstract_counts=[j for j in range(n1+1) if abs(Q(j,n1)-abstract_rate)<=Q(1,200)]
    assert mmin==85 and mcut==53 and rawsdmax<float(band(overall[1])[0])
    return dict(partitions=vals,subdomain_sums=p,
                same_empirical_sample=dict(rank_variance_max=rnd(vlim),
                    maximum_block_84_rank_variance_min=rnd(rank_min_var(mmin-1)),
                    required_minimum_largest_tie=mmin,raw_sample_sd_max=rnd(rawsdmax),
                    printed_sd_lower=rnd(band(overall[1])[0])),
                conditional_fixed_cut_point=dict(threshold=a['tsib_cdr_threshold'],
                    candidate_count_of_n21_with_one_decimal_sensitivity=len(tp),
                    candidate_count_of_n21_with_unit_percent_sensitivity=len(abstract_counts),
                    candidate_count_of_n79_with_three_decimal_tsib_fpr=len(fp),
                    candidate_count_of_n79_with_three_decimal_tmmse_fpr=len(integer_counts(n0,a['tmmse_cdr_fpr_figure'])),
                    largest_tie_upper=mcut,rank_variance_min=rnd(rank_min_var(mcut)),
                    minimum_empirical_auc=rnd(Q(1,2)+float(rlow)*math.sqrt(float(rank_min_var(mcut)/(n0*n1))))))

def fu():
    a=D['Fu2021']; n=a['n']; t=a['table5']; N=sum(n); k=len(n)
    out={}; comp=[]; exact=[]
    for key,*col in t:
        g=[[n[i],*col[i]] for i in range(k)]
        m=moments(g)
        out[key]=m
        res=[]
        for i,j,e in [(0,1,col[k]),(1,2,col[k+1])]:
            f=(Q(col[i][0])-Q(col[j][0]))**2/((k-1)*m['msw']*(Q(1,n[i])+Q(1,n[j])))
            # Exact survival of F(2,d)
            p=(1+2*float(f)/(N-k))**(-(N-k)/2)
            matches=(p>=.05 if e=='NS' else p<.001 if e=='<0.001'
                   else band(e)[0]<=p<=band(e)[1])
            res.append(dict(group_pair=f'{i+1}–{j+1}',reconstructed_p=float(f'{p:.10g}'),
                            printed=e,classification_matches=matches))
        comp.append(dict(row=key,scheffe=res))
    for j,ni in enumerate(n):
        aggregates=[row[j+1][0] for row in t]; total,*parts=aggregates
        # Each unweighted integer-score mean constrains an integer total.
        totals=[integer_counts(ni,x) for x in aggregates]
        assert all(len(xs)==1 for xs in totals)
        gap=Q(total)-sum(map(Q,parts))
        excess=totals[0][0]-sum(e[0] for e in totals[1:])
        part_bounds=[sum(band(x)[i] for x in parts) for i in range(2)]
        exact.append(dict(group=j+1,n=ni,printed_mean_gap=rnd(gap),
                          integer_sum_gap_total_vs_parts=excess,
                          rounding_interval_compatible=overlap(part_bounds,band(total))))
    c=out['cognitive total']
    group_total=sum(integer_counts(ni,t[0][i+1][0])[0] for i,ni in enumerate(n))
    overall_count=integer_counts(N,a['overall_cog'][0])
    assert overall_count==[group_total+1]
    return dict(total_checks=result_mom(c,*a['overall_cog'],a['text_anova_F']),
           group_vs_overall_raw_integer_sum_gap=overall_count[0]-group_total,
           subdomains=exact,scheffe=comp,
           table4_R2_check=rnd(Q(a['table_4_bpmse_sib_pearson'])**2))
o=dict(Hou2019=hou(),Huang2020=huang(),Fu2021=fu())
assert sum(x['mean_compatible'] for x in o['Huang2020']['partitions'].values())==1
assert sum(y['classification_matches'] for x in o['Fu2021']['scheffe'] for y in x['scheffe'])==10
print(json.dumps(o,ensure_ascii=False,indent=2))
