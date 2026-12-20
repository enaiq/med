#!/usr/bin/env python3
"""Recompute published aggregate REACH II cells and source-metric distinctions."""
import json
from math import comb, erfc, sqrt
from pathlib import Path
from statistics import NormalDist

raw=json.loads(Path(__file__).with_name('inputs.json').read_text())
b=raw['belle']
c=raw['china']
z=NormalDist().inv_cdf(.975)

def pooled_sd(n,m,s,t):
    return sqrt(((n-1)*s*s+(m-1)*t*t)/(n+m-2))

def risk(n,x):
    return x/n

def net(n,iw):
    i,w=iw
    return {'improved':i,'worsened':w,'net':i-w,
            'improved_fraction':i/n,'worsened_fraction':w/n,'net_fraction':(i-w)/n}

def tests(n,m,a,b):
    c,d=n-a,m-b
    X=(n+m)*(a*d-b*c)**2/(n*m*(a+b)*(c+d))
    k=a+b
    threshold=comb(n,a)*comb(m,b)
    fisher=sum(
        w for h in range(max(0,k-m),min(k,n)+1)
        if (w:=comb(n,h)*comb(m,k-h))<=threshold
    )/comb(n+m,k)
    return {'pearson':erfc(sqrt(X/2)),'fisher_two_sided_probability_ordering':fisher}

def effect(ns, x):
    n,m=ns
    (mt,st),(mc,sc)=x
    psd=pooled_sd(n,m,st,sc)
    d=(mt-mc)/psd
    J=1-3/(4*(n+m)-9)
    g=d*J
    v=(n+m)/(n*m)+g*g/(2*(n+m-2))
    se=sqrt(v)
    return {'mean_difference_original_units':mt-mc,'pooled_sd':psd,
            'hedges_g_approx':g,'approx_se':se,'approx_95_ci':[g-z*se,g+z*se]}

ns=b['primary_available'][0]
netd=[net(n,x) for n,x in zip(ns,b['latino_t3_depression_improved_worsened'])]
netb=[net(n,x) for n,x in zip(ns,b['latino_t3_behavior_improved_worsened'])]
neta=[net(n,x) for n,x in zip(ns,b['latino_t3_across_all_domains_improved_worsened'])]
assert b['latino_prose_participants_with_depression_improvement']==[x['net'] for x in netd]
assert [x['improved'] for x in netd]==[43,24]
assert b['white_common_abstract_p']==b['white_common_unadjusted_p_appendix']
assert abs(b['white_common_adjusted_effect_sd'])==b['white_common_sd_discussion']
fraction_difference=netd[0]['improved_fraction']-netd[1]['improved_fraction']
two_stage={}
for label, denominators, numerators in [
    ('depression',b['six_month_depression_scored'],b['six_month_depression_positive']),
    ('permanent_institutionalization',b['randomized'],b['institutionalized'])
]:
    a=[list(x) for x in zip(*denominators)]
    k=[list(x) for x in zip(*numerators)]
    two_stage[label]={
        'combined_rate_intervention_control':[sum(i)/sum(n) for n,i in zip(a,k)],
        'combined_exact_pearson':tests(*map(sum,a),*map(sum,k)),
        'by_group_exact_pearson':[tests(*x,*y) for x,y in zip(denominators,numerators)],
    }
tc=two_stage
assert round(tc['depression']['combined_exact_pearson']['pearson'],4)==.0014
assert round(tc['permanent_institutionalization']['combined_exact_pearson']['pearson'],3)==.118
assert [round(x['fisher_two_sided_probability_ordering'],p)
        for x,p in zip(tc['permanent_institutionalization']['by_group_exact_pearson'],[3,3,2])]==[.119,.159,.53]
gvals=[effect(ns,x) for ns,x in zip(b['primary_available'],b['app_table4_problem_behavior_change_mean_sd'])]
gweights=[1/e['approx_se']**2 for e in gvals]
gnum=sum(w*e['hedges_g_approx'] for w,e in zip(gweights,gvals))
pooled=gnum/sum(gweights)
pse=1/sqrt(sum(gweights))
result={
  'white_five_domain':{
    'prose_vs_adj_magnitude':b['white_common_sd_following_prose']/abs(b['white_common_adjusted_effect_sd']),
    'adj_nominal_p_below_point_05':b['white_common_adjusted_p_appendix']<.05,
    'adj_nominal_p_below_sample_size_alpha':b['white_common_adjusted_p_appendix']<b['sample_size_bonferroni_alpha'],
    'abstract_and_unadjusted_p':b['white_common_abstract_p'],
  },
  'families_and_denominators':{
    'randomized':sum(map(sum,b['randomized'])),
    'primary_available':sum(map(sum,b['primary_available'])),
    'six_month_depression_present':sum(map(sum,b['six_month_depression_present'])),
    'six_month_depression_scored':sum(map(sum,b['six_month_depression_scored'])),
  },
  'latino_secondary_read_of_t3':{
    'depression_T_C':netd,'problem_behavior_T_C':netb,'all_domains_T_C':neta,
    'depression_improver_fraction_difference':fraction_difference,
    'depression_improvement_risk_ratio':netd[0]['improved_fraction']/netd[1]['improved_fraction'],
    'depression_net_fraction_difference':netd[0]['net_fraction']-netd[1]['net_fraction'],
    'half_pooled_depression_change_sd':pooled_sd(*ns,*b['latino_change_depression_sd'])/2,
  },
  'table4':tc,
  'problem_behavior_only_by_stratum':gvals,
  'problem_behavior_only_fixed_effect_sensitivity':{
    'approx_hedges_g':pooled,'approx_95_ci':[pooled-z*pse,pooled+z*pse],
    'cochrane_q_df2':sum(w*(e['hedges_g_approx']-pooled)**2 for w,e in zip(gweights,gvals)),
  },
  'chinese_program_controls':{
    'reach_hk_attrition_fraction':1-c['cheung_reach_hk_completers_primary_abstract']/c['cheung_reach_hk_baseline_reprint_number'],
    'lau_valid_item_fraction':c['lau_pac_hk_complete_items']/c['lau_pac_hk_eligible_baseline'],
  },
}
print(json.dumps(result,ensure_ascii=False,indent=2))
