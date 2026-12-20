#!/usr/bin/env python3
"""Offline tests using published grouped counts and printed moments only."""
import json
from argparse import ArgumentParser
from itertools import combinations
from math import comb, erfc, sqrt
from pathlib import Path

def within(x,y,p):
    eps=.5*10**(-p)
    return y-eps<=x<y+eps

def break_apart(n,p,places=2):
    return [a for a in range(n+1) if within(100*a/n,p,places)]

def possible_denoms(a,p,stop):
    return [n for n in range(a,stop+1) if within(100*a/n,p,2)]

def describe(hist):
    a,n,p=hist
    return {'from_printed_fraction_pct':100*a/n,'print_pct':p,
      'integer_numerator_at_printed_denominator':break_apart(n,p),
      'denominators_at_printed_numerator_upto_166':possible_denoms(a,p,n)}

def joined(n,m,eps=.005):
    total=sum(n)
    avg=sum(k*mu for k,(mu,sd) in zip(n,m))/total
    low=sum((k-1)*(sd-eps)**2 for k,(mu,sd) in zip(n,m))
    high=sum((k-1)*(sd+eps)**2 for k,(mu,sd) in zip(n,m))
    point=sum((k-1)*sd**2 for k,(mu,sd) in zip(n,m))
    for i,j in combinations(range(len(n)),2):
        w=n[i]*n[j]/total
        d=abs(m[i][0]-m[j][0])
        point+=w*d**2
        low+=w*max(0,d-2*eps)**2
        high+=w*(d+2*eps)**2
    return {'mean':avg,'mean_conservative_rounding_range':[avg-eps,avg+eps],
        'sd':sqrt(point/(total-1)),
        'sd_conservative_rounding_range':[sqrt(low/(total-1)),sqrt(high/(total-1))]}

def checks(r,expected,eps=.005):
    def disjoint(a,b,x):
        return b<x-eps or a>x+eps
    for i,k in enumerate(('mean','sd')):
        r[k+'_print']=expected[i]
        r[k+'_strictly_separated_even_after_rounding']=disjoint(*r[k+'_conservative_rounding_range'],expected[i])
    return r

def pearson(tab):
    cs=list(map(sum,zip(*tab))); rs=list(map(sum,tab)); N=sum(rs)
    x=sum((a-k*c/N)**2/(k*c/N) for row,k in zip(tab,rs) for a,c in zip(row,cs))
    return x

def pearson2(tab):
    x=pearson(tab)
    assert len(tab[0])==2
    return {'statistic':x,'p':erfc(sqrt(x/2))}

def fisher2(tab):
    a,b=tab[0]; c,d=tab[1]; n1=a+b;m=a+c;N=a+b+c+d
    def mass(z):
        return comb(m,z)*comb(N-m,n1-z)
    p0=mass(a)
    return sum(mass(z) for z in range(max(0,n1-(N-m)),min(m,n1)+1) if mass(z)<=p0)/comb(N,n1)

def joined_t(ns,mm,welch=False):
    n1,n2=ns;(m1,s1),(m2,s2)=mm
    denom=(s1*s1/n1+s2*s2/n2) if welch else ((n1-1)*s1*s1+(n2-1)*s2*s2)/(n1+n2-2)*(1/n1+1/n2)
    return (m1-m2)/sqrt(denom)

def run(d):
    a,b,p,n,v=(d[k] for k in ('zhang2011','yang2026','zhejiang2025','nps','vanheijningen'))
    aa={k:describe(t) for k,t in a['abstract'].items()}
    bb={k:describe(t) for k,t in a['body'].items()}
    assert not aa['bleeding']['denominators_at_printed_numerator_upto_166']
    assert aa['lobular']['integer_numerator_at_printed_denominator']==[91]
    assert sum(a['body'][k][0] for k in ('bleeding','pain','other_symptoms'))==a['followup_group']
    assert sum(a['before_recurrence_tubular_villous'])==sum(a['followup_pathology_count'])==a['recurrence']
    assert b['n']==list(map(sum,b['types_n']))
    age=checks(joined(b['n'],b['population_age']['groups']),b['population_age']['all'])
    bmi=checks(joined(b['n'],b['population_bmi']['groups']),b['population_bmi']['all'])
    assert age['mean_strictly_separated_even_after_rounding'] and age['sd_strictly_separated_even_after_rounding']
    assert bmi['mean_strictly_separated_even_after_rounding'] and not bmi['sd_strictly_separated_even_after_rounding']
    age_t=joined_t(b['n'],b['population_age']['groups'])
    bmi_t=joined_t(b['n'],b['population_bmi']['groups'],True)
    assert within(age_t,b['population_age']['t'],3) and within(bmi_t,b['population_bmi']['t'],3)
    strat={}
    for key in b['in_table1_order']:
        strat[key]=[checks(joined(n,r),target) for n,r,target in zip(b['types_n'],b['in_table3_by_group_and_type'][key],b['in_table1_order'][key])]
    assert strat['TG'][0]['sd_strictly_separated_even_after_rounding']
    assert strat['TG_HDL'][0]['sd_strictly_separated_even_after_rounding']
    counts={'means':sum(y['mean_strictly_separated_even_after_rounding'] for r in strat.values() for y in r),
            'sds':sum(y['sd_strictly_separated_even_after_rounding'] for r in strat.values() for y in r)}
    ycol={k:pearson(b[k]) for k in ('polyp_size_by_group','polyp_count_by_group','types_n')}
    assert within(ycol['polyp_size_by_group'],6.345,3) and within(ycol['polyp_count_by_group'],19.390,3) and within(ycol['types_n'],14.484,3)
    assert p['accept']==p['direct']+p['fit'] and p['accept']+p['decline']==p['all']
    neg=p['fit']-p['fit_positive']; nonpart=p['fit_positive']-p['fit_pos_colono']
    assert p['fit_full']==neg+p['fit_pos_colono'] and p['fit_full_ccw']==p['fit_full']-p['fit_pos_colono_crc']
    z=n['randomized_comparison_april1993']; N=z['published_matched_by_method_set']; check={}
    for k in ('any','advanced'):
        guess=[break_apart(Ni,f,1) for Ni,f in zip(N,z[k+'_pct'])]
        assert all(len(g)==1 for g in guess)
        x=[w[0] for w in guess]
        table=[[a,n-a] for a,n in zip(x,N)]
        check[k]={'numerator':x,'analyzed_n':N,'pearson':pearson2(table),'fisher':fisher2(table)}
    assert within(check['any']['pearson']['p'],.006,3)
    z=n['incident_dec1993']
    m=n['mortality2012']
    return {'wcjd':{'abstract':aa,'body':bb,
           'followup_observed_pct_of_497':100*a['followup_group']/a['high_risk'],
           'recurrence_166_analysis_as_published':100*a['recurrence']/a['followup_group']},
      'cma2026':{'age':age,'bmi':bmi,'age_pooled_t':age_t,'bmi_welch_t':bmi_t,
                 'age_and_bmi_n':b['n'],'male_pct':100*sum(b['male_by_group'])/sum(b['n']),
                 'group_stratified_moment_agreement':strat,
                 'number_of_strictly_disjoint_group_summaries_out_of_10':counts,
                 'three_discrete_controls':ycol},
       'zhejiang':{'fit_negative':neg,'fit_positive_no_opt_in_colonoscopy':nonpart,
                   'fit_complete':p['fit_full'],'fit_complete_subtract_repeat_detected_case':p['fit_full_ccw'],
                   'fit_colono_adherence_pct':100*p['fit_pos_colono']/p['fit_positive']},
       'nps':{'april_interval_comparison':check,
              'dec_incidence_reductions_vs_three_external_cohorts_pct':[100*(1-z['found']/r) for r in z['expected_refs']],
              'mortality_reference_observed_div_expected':m['obs']/m['exp'],
              'mortality_external_relative_reduction_pct':100*(1-m['obs']/m['exp']),
              'mortality_internal_first10_rr_labeled_at_publication':m['RRI_adenoma_vs_nonenoma_first10']},
       'dutch':[100*x/y for x,y in [v['delayed_advanced_both_eras'],v['before2002_at_least3_delayed']]]}
if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--values',type=Path,default=Path(__file__).parent/'source-values.json')
    v=p.parse_args().values
    print(json.dumps(run(json.loads(v.read_text(encoding='utf-8'))),indent=2,sort_keys=True,allow_nan=False))
