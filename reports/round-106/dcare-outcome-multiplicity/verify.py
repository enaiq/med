#!/usr/bin/env python3
"""Reconcile original whole-cohort disposition and compare multiplicity fingerprints."""
import json
import math
from pathlib import Path
from statistics import NormalDist

x=json.loads(Path(__file__).with_name('inputs.json').read_text())
f=x['jama_fig1']; t=x['jama_t4']; s=x['scales_and_secondary_publication']
alpha=.95
z=NormalDist().inv_cdf((1+alpha)/2)

def raw_p(abs_effect,halfwidth):
    return math.erfc(abs_effect*z/(halfwidth*math.sqrt(2)))

def hochberg(ps):
    out=[0]*len(ps)
    best=1.
    for i,j in reversed(list(enumerate(sorted(range(len(ps)),key=ps.__getitem__)))):
        best=min(best,(len(ps)-i)*ps[j])
        out[j]=best
    return out

def rounding(x, digits):
    h=0.5*10**(-digits)
    return [float(x)-h,float(x)+h]

assert sum(f['first_excluded_components'])==f['first_excluded_total']
assert f['approached']-f['first_excluded_total']==f['baseline_eligible']
assert sum(f['second_excluded_components'])==f['second_excluded_total']
assert f['baseline_eligible']-f['second_excluded_total']==sum(f['randomized'])==2176
previous=f['randomized']
flows=[]
for i,(a,b,c,d) in enumerate(zip(f['remain_by_visit_each_arm'],f['complete_by_visit_each_arm'],
                                   f['new_dead_by_visit_each_arm'],f['new_withdraw_by_visit_each_arm'])):
    assert [old-death-withdraw for old,death,withdraw in zip(previous,c,d)]==a
    ratio=100*sum(b)/sum(a)
    assert round(ratio,1)==f['published_completion_percent_of_remaining'][i]
    flows.append({'month':f['followup_months'][i],'remaining':sum(a),'complete':sum(b),
                  'percent_of_remaining':ratio,'percent_of_2176':100*sum(b)/2176,
                  'new_deaths':sum(c),'new_withdrawals':sum(d)})
    previous=a
assert list(map(sum,zip(*f['new_dead_by_visit_each_arm'])))==f['ever_mortality_by_arm']

rows=[r for outcome in t['secondary'].values() for r in outcome['effect_lower_upper']]
labels=[{'measure':k,'comparison':q} for k in t['secondary'] for q in t['contrast_order']]
printed=[p for outcome in t['secondary'].values() for p in outcome['printed_Hochberg']]
p0=[raw_p(abs(e),(u-l)/2) for e,l,u in rows]
# Conservative outer ranges; allow separate rounding of estimate and both CI limits.
pmin=[raw_p(abs(e)+.005,(u-l-.01)/2) for e,l,u in rows]
pmax=[raw_p(max(0.,abs(e)-.005),(u-l+.01)/2) for e,l,u in rows]
adj9=hochberg(p0); lo9=hochberg(pmin); hi9=hochberg(pmax)
adj3=hochberg(p0[6:]); lo3=hochberg(pmin[6:]); hi3=hochberg(pmax[6:])
out=[]
for k,(a,b,c,raw,q,lo,hi) in enumerate(zip(labels,rows,printed,p0,adj9,lo9,hi9)):
    displaylo, displayhi=rounding(c,len(c.split('.')[-1]))
    compatible=max(displaylo,lo)<=min(displayhi,hi)
    out.append(dict(a,effect_CI=b,reported_adjusted_p=c,nominal_p_approx=raw,
                    approximate_Hochberg_nine=q,outer_normal_range_nine=[lo,hi],
                    compatible_by_printed_precision=compatible))
assert all(e['compatible_by_printed_precision'] for e in out)
index=7
p_bmn=rounding(t['cse_HSDC_vs_UC_prose_p'],3)
assert lo9[index]>p_bmn[1]
assert max(lo3[1],p_bmn[0])<=min(hi3[1],p_bmn[1])
simplied=[s['qol_ad_item_count']*a for a in s['qol_ad_item_bounds']]
assert simplied==s['standard_and_China_Yu_qol_ad_range']
assert simplied[0]-s['stated_DCARE_JAMAIM_and_registry_qol_ad_score_bounds'][0]==9

result={
    'flow':flows,
    'primary_models_N':{k:sum(v['n']) for k,v in t['primary'].items()},
    'estimated_CSE_treatment_versus_UC':{
      'HSDC_p_prose':t['cse_HSDC_vs_UC_prose_p'],'HSDC_p_registry_table':t['cse_HSDC_vs_UC_posted_p'],
      'nominal_p_reconstructed':p0[index],
      'p_three_test_family':adj3[1],'p_nine_test_family':adj9[index],
      'outer_3_test_range_due_to_display': [lo3[1],hi3[1]],'outer_9_test_range_due_to_display':[lo9[index],hi9[index]]
    },
    'secondary_p_full_reconstruction':out,
    'scales':{
      'standard_qol_ad_range':simplied,
      'described_dcare_qol_ad_range':s['stated_DCARE_JAMAIM_and_registry_qol_ad_score_bounds'],
      'qol_ad_model_N':sum(s['qol_ad_model_counts']),
      'moca_model_N':sum(s['moca_12point_model_counts']),
      'satisfaction_model_N':sum(s['caregiver_satisfaction_model_counts'])
    }
}
print(json.dumps(result,ensure_ascii=False,indent=2))
