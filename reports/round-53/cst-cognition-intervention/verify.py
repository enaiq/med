#!/usr/bin/env python3
"""Compute CST public aggregate identities and exact F upper tails."""
from decimal import Decimal, ROUND_HALF_UP, localcontext
from math import comb, ceil, erfc, sqrt
from pathlib import Path
import json
D=Decimal
r=json.loads((Path(__file__).resolve().parent/'inputs.json').read_text())
def fd(F,n,m):
    """Upper-tail F probability: two closed forms used in the published tests."""
    v=D(str(F))
    with localcontext() as ctx:
        ctx.prec=60
        if n==2:
            return (D(m)/(m+2*v))**(D(m)/2)
        if n==1 and m%2==0:
            # I_x(m/2,1/2), x=m/(m+F). With z=sqrt(1-x), integrate (1-z²)^(m/2−1) from z to 1.
            z=(v/(m+v)).sqrt()
            k=m//2-1
            coeff=[D(comb(k,i)*(-1)**i)/D(2*i+1) for i in range(k+1)]
            return (sum(w*(1-z**(2*i+1)) for i,w in enumerate(coeff)))/sum(coeff)
        raise ValueError((n,m))
def half(k):
    return D(5).scaleb(-1-k)
def inv(prob,n,m):
    lo=D(0);hi=D(200)
    for _ in range(120):
        mid=(lo+hi)/2
        if fd(mid,n,m)>prob:lo=mid
        else:hi=mid
    return float((hi+lo)/2)
def rounded(v,n=3):
    return str(D(str(v)).quantize(D('1').scaleb(-n),rounding=ROUND_HALF_UP))
def pc(k,n):return 100*k/n
def risk(a,n,b,m):
    p=a/n;q=b/m;d=p-q
    se=sqrt(p*(1-p)/n+q*(1-q)/m)
    l=d-1.95996398454*se;u=d+1.95996398454*se
    return {'counts':[a,n,b,m],'risk_difference':d,'inverse_risk_difference':1/d,
        'NNT_ceiling':ceil(1/d),'unpooled_Wald_RD_95CI':[l,u],
        'inversion_of_Wald_limits':[1/u,1/l] if l>0 else None}
def scan_anova(data,mapelli=False):
    q={}
    for name,(F,n,m,p,*z) in data.items():
        dp,eta=z if z else (3,None)
        lo,hi=fd(D(str(F))+half(dp),n,m),fd(D(str(F))-half(dp),n,m)
        f=fd(F,n,m)
        x={'F':F,'df':[n,m],'printed_p':p,'upper_tail_p':float(f),'p_when_F_rounded':[float(lo),float(hi)]}
        if p.startswith('<'):
            value=D(p[1:]);x['printed_p_compatible']=lo<value
        else:
            value=D(p);eps=half(len(p.partition('.')[-1]))
            x['printed_p_compatible']=lo<value+eps and hi>=value-eps
            if not x['printed_p_compatible']:
                x['F_compatible_with_printed_p']=[inv(value+eps,n,m),inv(value-eps,n,m)]
        if eta is not None:
            x['printed_eta2_partial']=eta;x['computed_eta2_partial']=F*n/(F*n+m)
        q[name]=x
    return q
out={}
o=r["or14"]
drop0=o["did_not_finish_initial_stage"]
assert o['received_initial_stage']-sum(drop0)==sum(o['allocation'])==236
three=[n-sum(l) for n,l in zip(o["allocation"],o["3m_lost_by_arm_death_health_declined_other"])]
six=[n-sum(l) for n,l in zip(three,o["6m_incremental_loss_by_arm_death_health_declined_other"])]
assert three==o["3m_assessed"] and six==o["6m_assessed_author_Fig1"] and sum(six)==o["6m_assessed_body_total"]==199
m6=o["6m_assessed_publisher_Fig1"]
assert m6==[106,106] and [j-k for j,k in zip(m6,six)]==[0,13]
out["or14_fig1"]={'3mo_reconstructed':three,'6mo_reconstructed':six,'6mo_publisher':m6,'6mo_author':o['6m_assessed_author_Fig1'],
    'published_Fig1_total_minus_body_at_6mo':sum(m6)-sum(six),'six_month_retained_percent':pc(sum(six),236),
    'ad_percent_original_N':pc(sum(o['AD_diagnosis']),236),'ad_total':sum(o['AD_diagnosis']),
    'AChEI_total':sum(o['AChEI_baseline']),'AChEI_percent_original_N':pc(sum(o['AChEI_baseline']),236)}
q=o['T3_diff_CI_median_p']
out['or14_T3_different_reported_summaries']={}
for time,bar in q.items():
    z={}
    for label,(delta,l,h,p) in bar.items():
        se=(h-l)/(2*1.95996398454)
        z[label]={'printed_diff_CI_median_p':[delta,l,h,p],'printed_95CI_covers_0':l<=0<=h,
                  'illustrative_single_normal_model_p_not_recombined_imputation':erfc(abs(delta/se)/sqrt(2))}
    out['or14_T3_different_reported_summaries'][time]=z
n=o['T4_subgroup_n']
assert [sum(n[:2]),sum(n[2:])]==list(reversed(o['allocation'])) and sum(n[::2])==sum(o['AChEI_baseline'])
resp={}
for t,row in o['T4_MMSE_time_by_subgroup'].items():
    ac,nac,ai,nai=row;g0=ai-ac;g1=nai-nac
    resp[t]={'AChEI_stratum_difference':g0,'no_AChEI_stratum_difference':g1,'descriptive_difference_of_differences':g0-g1}
for t,name in [('3m','delta_3m_vs_17_8'),('6m','delta_6m_vs_17_8')]:
    resp[t][name]=[a-b for a,b in zip(o['T4_MMSE_time_by_subgroup'][t],o['T4_MMSE_time_by_subgroup']['common_baseline'])]
out['or14_T4_MMSE']=resp
out['lo22_F']=scan_anova(r["lo22"])
assert [v['printed_p_compatible'] for v in out['lo22_F'].values()]==[True,True,False]
out['map13_F']=scan_anova(r["map13"],True)
assert [v['printed_p_compatible'] for v in out['map13_F'].values()]==[False,True,True,False]
s=r["sp03"]
z=[]
for row,src in zip(s['rivastigmine_print_NNT_no_deterioration_and_4pt'],s['rivastigmine_HTA_NNT_no_deterioration_and_4pt']):
    z.append({'Spector':row,'NIHR_HTA':src,'printed_point_in_printed_CI':row[1]<=row[0]<=row[2],
        'ratio_of_published_vs_HTA_upper':row[2]/src[2]})
out['sp03_rivastigmine']=z
out['rosler_original_single_trial_not_HTA_meta']= {name:risk(*vals) for name,vals in s['rosler_direct_trial'].items()}
n,m=s['RCT_allocated_CST_control']
out['sp03_CST_reported_response_checks']={}
for label in ['no_deterioration_events_CST_control','4pt_events_CST_control']:
    a,b=s[label];out['sp03_CST_reported_response_checks'][label]=risk(a,n,b,m)
j=r['jh']
p=[pc(a,b) for a,b in zip(j['2025_subsample_not_assessed'],j['2025_subsample'])]
assert [rounded(a,1) for a in p]==['11.1','14.3']
out['same_registered_2025_iCS_subsample']={'original_randomized':j['randomized_original'],'2025_subsample':j['2025_subsample'],
 'completion_reconstructed':[a-b for a,b in zip(j['2025_subsample'],j['2025_subsample_not_assessed'])],
 'AD_VD_counts':[sum(j['2025_subsample_AD']),sum(j['2025_subsample_VD'])],
 'printed_loss_pct_by_arm':j['2025_subsample_printed_pct'],
 'calculated_loss_pct_by_arm':p,
 'integer_numerators_for_printed_17_2_on_parent_control_29':
 [u for u in range(30) if rounded(pc(u,j['randomized_original'][1]),1)=='17.2']}
h=r['hk18']
res={}
for i,label in enumerate(['no_deterioration','at_least_4_points']):
    av=h['events_no_deterioration_4pt'][i]/h['post_n']
    hce=s['no_deterioration_events_CST_control' if not i else '4pt_events_CST_control'][1]/m
    avr=float(rounded(100*av,1))/100
    res[label]={'hk_response_pct':100*av,'with_reported_rounded_rates':1/(avr-h['historical_control_rounded_rates'][i]),
        'with_exact_historical_fractions_not_randomized_comparison':1/(av-hce)}
out['HK_historical_control_disclosed']={'attrition_percent':pc(h['initial_n']-h['post_n'],h['initial_n']),'estimates':res}
print(json.dumps(out,indent=2,ensure_ascii=False))
