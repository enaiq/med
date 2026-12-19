#!/usr/bin/env python3
"""复算公开汇总字段、估计单位及舍入约束。"""
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import json
from math import erfc, sqrt, log, exp

x=json.loads(Path(__file__).with_name('inputs.json').read_text(encoding='utf-8'))
def pct(n,d,places=1):
    return float((Decimal(n)/Decimal(d)*100).quantize(Decimal(1).scaleb(-places),rounding=ROUND_HALF_UP))

p=x['PDD_report']; keys=('relapse','censored','completed_without_relapse','prematurely_discontinued','ongoing')
cells={k:[{'count':n,'denom':d,'reported':rp,'recomputed':pct(n,d),'agrees':pct(n,d)==rp}
         for (n,rp),d in zip(p[k],p['n'])] for k in keys}
for i,(n,_) in enumerate(p['censored']):
    assert sum(p[k][i][0] for k in keys[2:])==n
    assert n+p['relapse'][i][0]==p['n'][i]
assert sum(not c['agrees'] for v in cells.values() for c in v)==1
amps=(Decimal("42.55"),Decimal("42.65"))
# For 6/d*100 to round to 42.6, d is between the following finite bounds.
dn=(Decimal(600)/amps[1],Decimal(600)/amps[0])
assert int(dn[0])==int(dn[1]) and not any(pct(6,n)==42.6 for n in range(6,101))

h=x['HARMONY']
v=h['primary']
z=-log(v['HR'])/v['SE_log_HR']; p1=erfc(z/sqrt(2))/2
hs={'open_label_to_admin_excluded':h['open_label']-h['admin_open_label'],
    'randomized':sum(h['double_blind_randomized']),'efficacy_at_interim':sum(h['interim']),
    'late_randomized':[a-b for a,b in zip(h['double_blind_randomized'],h['interim'])],
    'randomized_as_share_of_eligible':pct(sum(h['double_blind_randomized']),h['open_label']-h['admin_open_label'],3),
    'randomized_as_share_of_open_label':pct(sum(h['double_blind_randomized']),h['open_label'],3),
    'interim_events':sum(h['interim_relapse']),
    'interim_event_pct':[pct(a,b,3) for a,b in zip(h['interim_relapse'],h['interim'])],
    'crude_event_risk_ratio':round((12/95)/(28/99),6),'cox_hazard_ratio':v['HR'],
    'hazard_percent_lower':round(100*(1-v['HR']),3),
    'reciprocal_HR':round(1/v['HR'],5),'approx_wald_one_sided_P':round(p1,8),
    'approx_wald_two_sided_P':round(2*p1,8),
    'reported_one_sided_P_less_than_boundary':v['P_one_sided']<v['boundary_one_sided']}
assert hs['interim_events']==40 and hs['randomized']==217 and hs['efficacy_at_interim']==194
assert round(p1,4)==v['P_one_sided']
def ci_point_round_compatible(point,interval):
    mid=(Decimal(str(interval[0]))+Decimal(str(interval[1])))/2
    return abs(mid-Decimal(str(point)))<=Decimal("0.01")
b=x['Ballard_019']
m=b['mild6']
q=x['Cummings_020']
assert Decimal(str(m['d_review']))/Decimal(str(m['d_original']))==10
s={'PDD_table2':cells,'PDD_integer_denom_bounds_for_6_printed_42p6':[round(v,9) for v in dn],
 'HARMONY':hs,'Ballard_019':{
 'mild_row_abs_effect_multiplier':abs(m['d_review']/m['d_original']),
 'source_mild_effect_smaller_than_severe':abs(m['d_original'])<abs(b['severe']['d']),
 'review_mild_effect_larger_than_severe':abs(m['d_review'])>abs(b['severe']['d']),
 'all6_and_all12_p_change':[b['all6']['p'],b['all12']['p']],
 'CI_centers_compatible':[ci_point_round_compatible(b[k]['contrast'],b[k]['ci']) for k in ('mild6','all6','all12')],
 'FAS':sum(b['full_analysis'])},
 'Cummings_020':{'FAS':sum(q['full_analysis']),
  'percentage_point_contrast':q['separate_percent_change_analysis'][0]-q['separate_percent_change_analysis'][1]}}
print(json.dumps(s,ensure_ascii=False,indent=2,default=str))
