#!/usr/bin/env python3
"""Recompute Yang et al. printed aggregate constraints with Python 3."""
from fractions import Fraction as F
from pathlib import Path
import json
import math
from verify import fisher2, factor_pearson, interval, overlaps

def fi(s):
    e=len(s.split('.')[1]) if '.' in s else 0
    w=F(1,2*10**e)
    a=F(s)
    return a-w,a+w

def score_grid(n, mn, sd, scale, rate):
    amin,amax=[n*rate*r for r in fi(mn)]
    dmin,dmax=fi(sd)
    all_records=[]
    triples=[]
    lo_score,hi_score=[x*rate for x in scale]
    # Use closed rounding intervals as a conservative outer bound.
    for s in range(math.ceil(amin),math.floor(amax)+1):
        if not n*lo_score<=s<=n*hi_score:continue
        (a,k)=divmod(s,n)
        min_ss=((n-k)*(a*a)+k*((a+1)**2))
        max_ss=(lo_score+hi_score)*s-n*lo_score*hi_score
        ss_inter=[]
        for dd in [n-1,n]:
            lower=max(min_ss,math.ceil(F(s*s,n)+dd*(dmin*rate)**2))
            upper=min(max_ss,math.floor(F(s*s,n)+dd*(dmax*rate)**2))
            selected=[q for q in range(lower,upper+1) if q%2==s%2]
            ss_inter.append(selected)
        all_records.append({'score_sum_on_grid':s,
          'minimum_sample_sd':math.sqrt(float((F(min_ss)-F(s*s,n))/(n-1)))/rate,
          'minimum_population_sd':math.sqrt(float((F(min_ss)-F(s*s,n))/n))/rate,
          'possible_sum_of_squares_necessary_only_sample':ss_inter[0],
          'possible_sum_of_squares_necessary_only_population':ss_inter[1]})
        for q in ss_inter[0]:
            for center in (a,a+1):
                if not (lo_score<=center-1 and center+1<=hi_score):
                    continue
                b=s-n*center; v=q-2*center*s+n*center**2
                if not 0<=v<=n or abs(b)>v or (v+b)%2:continue
                cs=((v-b)//2,n-v,(v+b)//2)
                assert sum(cs)==n
                grids=[center-1,center,center+1]
                assert sum(g*c for g,c in zip(grids,cs))==s and sum(g*g*c for g,c in zip(grids,cs))==q
                triples.append({'scores':[g/rate for g in grids],'hypothetical_frequencies':cs})
    return {'scaled_score_sum_closed_limits':[float(amin),float(amax)],
            'integer_sum_candidates':all_records,
            'certified_three_adjacent_score_witnesses_using_sample_sd':triples,
            'integer_grid_and_moments_excluded_even_under_sample_or_population_sd':
                not any(v['possible_sum_of_squares_necessary_only_sample'] or v['possible_sum_of_squares_necessary_only_population'] for v in all_records)}

def t_bounds(n,x,s,two):
    (n1,n2),(x1,x2),(s1,s2)=n,tuple(map(float,x)),tuple(map(float,s))
    if two=='Welch':
        sev=lambda u,v:math.sqrt(u*u/n1+v*v/n2)
    else:
        sev=lambda u,v:math.sqrt((((n1-1)*u*u+(n2-1)*v*v)/(n1+n2-2))*(1/n1+1/n2))
    x1lo,x1hi=interval(x[0]); x2lo,x2hi=interval(x[1])
    s1lo,s1hi=interval(s[0]); s2lo,s2hi=interval(s[1])
    dl=max(x1lo-x2hi,x2lo-x1hi,0.)
    dh=max(abs(x1lo-x2hi),abs(x1hi-x2lo))
    return {'center':abs(x1-x2)/sev(s1,s2),
            'rounding_bounds':[dl/sev(s1hi,s2hi),dh/sev(s1lo,s2lo)]}

def audit(c):
    n=c['n']; out={}
    for k,v in c['measures'].items():
        data={}
        for i,group in enumerate(c['ordering']):
            data[group]={k0:{str(r):score_grid(n[i],v['mean'][i][j],v['sd'][i][j],v['scale'],r) for r in [1,2]}
                         for j,k0 in enumerate(c['measure_order'])}
        rows=[]
        for j,k0 in enumerate(c['measure_order']):
            x=[a[j] for a in v['mean']]; s=[b[j] for b in v['sd']]
            vals={t:t_bounds(n,x,s,t) for t in ['Welch','Pooled']}
            for z in vals.values():
                z['rounded_table_t_compatible']=overlaps(z['rounding_bounds'],interval(v['t_table'][j]))
                z['rounded_prose_t_compatible']=overlaps(z['rounding_bounds'],interval(v['t_prose'][j]))
            rows.append({'time':k0,'source_table_t':v['t_table'][j],'source_prose_t':v['t_prose'][j],'tests':vals})
        out[k]={'table':v['table'],'grid':data,'between_group_t':rows}
    synth=c['composite']
    cmp=[]
    for i,group in enumerate(c['ordering']):
        z=F(0); max_err=F(0)
        for u,w in synth['weights'].items():
            before,after=c['measures'][u]['mean'][i]
            w=F(w);z+=w*(F(after)-F(before));max_err+=w*((fi(before)[1]-fi(before)[0])/2+(fi(after)[1]-fi(after)[0])/2)
        cmp.append({'group':group,'from_rounded_component_means':float(z),
                  'rounding_bounds':[float(z-max_err),float(z+max_err)],
                  'compatible_reported_mean':overlaps([float(z-max_err),float(z+max_err)],interval(synth['published_means'][i]))})
    comp_stats={}
    for k,v in c['complications'].items():
        if k=='loc':continue
        a,c0=v['n_cases']; b,d=n[0]-a,n[1]-c0
        ff=fisher2(a,b,c0,d); pp=factor_pearson([(a,b),(c0,d)])
        comp_stats[k]={'source_cases':v['n_cases'],'published_p':float(v['p']),
            'fisher_two_sided_probability_ordering':ff, 'pearson':pp,
            'significant_stated_alpha_fisher':ff<float(c['main_secondary_alpha']),
            'usual_exact_percent':[100*a/n[0],100*c0/n[1]],
            'usual_exact_percent_matches_published':[
                overlaps([100*x/y]*2,interval(s)) for x,y,s in zip([a,c0],n,v['published_percent'])]}
    return {'source_n':n,'score_and_t':out,'composite':{'by_group':cmp,'t':t_bounds(n,synth['published_means'],synth['published_sd'],'Welch')},'complications':comp_stats}

if __name__=='__main__': print(json.dumps(audit(json.loads(Path(__file__).with_name('yang-cells.json').read_text())),ensure_ascii=False,indent=2))
