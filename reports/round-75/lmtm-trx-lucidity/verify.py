#!/usr/bin/env python3
"""Reproduce the LMTM audit from clear public numbers. No third-party modules."""
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import json

d=json.loads(Path(__file__).with_name('inputs.json').read_text(encoding='utf-8'))
w=d['wilcock']


def dec(x):
    return Decimal(str(x))


def pct(n,m):
    return dec(100*n)/dec(m)


def interval(point, ends):
    lo,hi=ends
    ordered=lo<=hi
    l,h=sorted(ends)
    gap=max(dec(l)-dec(point),dec(point)-dec(h),dec(0))
    return {
        'point':point,'printed_bounds':ends,'printed_in_reverse_order':not ordered,
        'point_outside_either_order':bool(gap),'gap_to_sorted_interval':float(gap)
    }


mad=[]
for c in ('A','C'):
    v=w['table2'][c]['MADRS']
    mad.append([v['reference_delta'],*v['reference_ci'],v['difference'],*v['difference_ci'],v['p_print']])
assert mad[0] == mad[1] == [0.19,-0.35,0.73,-0.38,0.14,2.60,'0.5880']
assert [w['table2'][c]['MADRS']['baseline'] for c in ('A','C')]==[4.90,5.46]
checks=[]
changes={}
for c,measures in w['table2'].items():
    changes[c]={}
    for name,x in measures.items():
        ci=interval(x['difference'],x['difference_ci'])
        checks.append(dict(comparison=c,scale=name,**ci))
        if name in ('ADAS-cog','ADCS-ADL'):
            changes[c][name]=float(dec(x['reference_delta'])+dec(x['difference']))
assert changes == {'A':{'ADAS-cog':3.16,'ADCS-ADL':-4.72},'B':{'ADAS-cog':2.91,'ADCS-ADL':-4.32},
                   'C':{'ADAS-cog':3.16,'ADCS-ADL':-4.72}}
flags=[c for c in checks if c['point_outside_either_order'] or c['printed_in_reverse_order']]
assert len(checks)==21 and len(flags)==6
x=w['table4b_LVV']
lv=interval(x['reference_delta'],x['reference_ci'])
assert lv['printed_in_reverse_order'] and lv['point_outside_either_order']

sensitivity = {}
for comp, rows in w['table3'].items():
    over=lambda threshold:[x for x in rows if not x['p_print'].startswith('<')
                           and dec(x['p_print'])>=dec(threshold)]
    sensitivity[comp]={'n':len(rows),'at_or_above_0.025':over('.025'),'at_or_above_0.05':over('.05')}
assert [len(sensitivity[k]['at_or_above_0.025']) for k in 'ABC']==[6,0,0]
assert [len(sensitivity[k]['at_or_above_0.05']) for k in 'ABC']==[1,0,0]

roles=w['body_groups']
mitt=[roles['low_add']+roles['low_mono'],roles['high_add']+roles['high_mono']]
assert mitt==[388,373]
assert sum(w['randomized_fig1_lo_hi'])==795
eu=w['EU_registry_source_manual']
assert eu['initial_randomized']-eu['excluded_after_randomization']==eu['ITT_total']==sum(w['randomized_fig1_lo_hi'])
assert eu['ITT_started_low_high']==w['randomized_fig1_lo_hi']
assert eu['noncompletion_low_high']==[91,178]
assert eu['week78_as_randomized']['ADAS-cog11']['p']==.8584
assert eu['week78_as_randomized']['ADCS-ADL23']['p']==.4433
wp=w['withdrawal_pairs_printed']
withdrawal = {
    'quoted_percent': [p for n,m,p in wp],
    'fractions_recomputed_percent':[float(pct(n,m)) for n,m,p in wp],
    'integer_rounding_recomputes':[
        int(pct(n,m).quantize(Decimal('1'),rounding=ROUND_HALF_UP)) for n,m,p in wp],
    'randomized_minus_final_mITT_visits':[r-e for r,e in zip(w['randomized_fig1_lo_hi'],w['final_visits_mitt_lo_hi'])],
    'using_randomized_low_denominator_percent':float(pct(wp[0][0],w['randomized_fig1_lo_hi'][0])),
    'all_integer_denominators_rounding_to_25_percent':[m for m in range(94,801)
        if pct(94,m).quantize(Decimal('1'),rounding=ROUND_HALF_UP)==25],
}
assert withdrawal['integer_rounding_recomputes']==[32,46]
assert withdrawal['randomized_minus_final_mITT_visits']==[94,182]
assert withdrawal['all_integer_denominators_rounding_to_25_percent']==list(range(369,384))

ga=d['gauthier']
ga_effects = ga['interaction_cognition_reference_then_diffs']
assert ga_effects == [5.98,-6.25,-5.79]
ga_inter=[float(dec(ga_effects[0])+dec(x)) for x in ga_effects[1:]]
assert ga_inter == [-.27,.19]
glv=ga['table2_mono_LVV_effect_lower_upper_p']
gli=interval(glv[0],glv[1:3])
assert gli['gap_to_sorted_interval']==.03
assert ga['abstract_control']==ga['safety_control']
assert sum(ga['main_arms_control_75_125'])==855

luc=d['lucidity']
reg=d['registry'][luc['trial']]
assert reg['first_year_started']==[266,80,252] and sum(reg['first_year_started'])==598
assert sum(reg['first_year_completed'])==470
assert luc['table2_caption_cognitive_version']=='ADAS-cog13'
assert luc['table2_row_cognitive_version']=='ADAS-cog11'
assert luc['quoted_52_week_clinical_main_effect']['ADAS-cog11']==[-.421,-1.84,1,.5601]
assert luc['quoted_52_week_clinical_main_effect']['ADCS-ADL23']==[.36,-1.81,2.53,.7431]

out={
  'wilcock_madrs_comparison_A_and_C_identical_fields':mad[0],
  'wilcock_pairwise_difference_intervals':{'total':len(checks),'printed_order_and_containment_flags':flags,
      'other_contrast_intervals_contain_estimate_and_ordered':len(checks)-len(flags),'additional_MRI_control_change':lv},
  'wilcock_thresholds': sensitivity,
  'wilcock_mITT_totals':mitt,'wilcock_original_randomized_results':eu,'withdrawal':withdrawal,
  'wilcock_implied_treated_change':changes,
  'gauthier_table_4_interaction_implied_treated_change':ga_inter,
  'gauthier_table_2_mono_LVV':gli,
  'gauthier_control_abstract_safety_mITT':[ga['abstract_control'],ga['safety_control'],ga['mITT_control']],
  'lucidity':luc,
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
