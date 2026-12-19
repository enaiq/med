#!/usr/bin/env python3
"""用十进制印刷区间和公开汇总复核，不反演个体数据。"""
import json
from decimal import Decimal as D
from pathlib import Path

x = json.loads(Path(__file__).with_name('inputs.json').read_text(encoding='utf-8'))

def bounds(s):
    v = D(s)
    digit = D(1).scaleb(v.as_tuple().exponent)
    return (v-digit/2, v+digit/2)

def status(a,b):
    gap = max(a[0],b[0])-min(a[1],b[1])
    return ('gap' if gap>0 else 'boundary' if gap==0 else 'overlap', max(gap,D(0)))

def strings(values):
    return [str(z) for z in values]

def check(row):
    name,pbo,tx,point,low,high,p = row
    pbo_bounds,tx_bounds,point_bounds,low_bounds,high_bounds,p_bounds = map(bounds,row[1:])
    group_diff=(tx_bounds[0]-pbo_bounds[1],tx_bounds[1]-pbo_bounds[0])
    midpoint=tuple((a+b)/2 for a,b in zip(low_bounds,high_bounds))
    compat, gap=status(point_bounds,midpoint)
    contradiction=(low_bounds[1]<0<high_bounds[0] and p_bounds[1]<D('0.05')) or ((low_bounds[0]>0 or high_bounds[1]<0) and p_bounds[0]>D('0.05'))
    return dict(outcome=name,point_bounds=strings(point_bounds), midpoint_bounds=strings(midpoint),
        group_difference_bounds=strings(group_diff), group_arithmetic=status(point_bounds,group_diff)[0],
        interval_center=compat, center_gap=str(gap), p_bounds=strings(p_bounds),
        CI_and_P_forced_decision_conflict=contradiction,
        upper_bound_if_centered=strings((2*point_bounds[0]-low_bounds[1],2*point_bounds[1]-low_bounds[0])))

outs={k:[check(r) for r in v] for k,v in x.items() if k.startswith('doody_') and 'clinical' in k}
allrows=[r for v in outs.values() for r in v]
e3,ext,pro=x['e3'],x['extension'],x['pro']
outs['checks_summary']={k:sum(r['interval_center']==k for r in allrows) for k in ['gap','boundary','overlap']}
outs['checks_summary']['decision_conflicts']=sum(r['CI_and_P_forced_decision_conflict'] for r in allrows)
outs['checks_summary']['arm_arithmetic_gaps']=sum(r['group_arithmetic']=='gap' for r in allrows)
outs['expedition3']={k:sum(v) for k,v in e3.items() if k.endswith('placebo')}
outs['expedition3']['contrast']=check(e3['contrast_row'])
outs['expedition3']['active_group_change_relative_to_placebo_percent']=str(round(abs(D('-0.80')/D('7.44'))*100,3))
outs['expedition2_sponsor_contrasts']={}
for k,v in x['e2_sponsor_MMRM'].items():
    if k.endswith('placebo_p'):
        a,b,p=map(D,v)
        outs['expedition2_sponsor_contrasts'][k]={'solanezumab_minus_placebo':str(a-b),'p':str(p)}
outs['feeding_trials']={'arm_totals':[sum(values) for values in zip(*x['doody_randomized_active_placebo'])],
    'E2_total':[sum(values) for values in zip(*x['doody_e2_strata_active_placebo'])]}
outs['extension']={'n':sum(ext['prior_placebo_active']),'completed':sum(ext['completed']),
    'sae':sum(ext['sae']),'sae_percent_prior_placebo_active':[str(round(D(n)*100/D(d),3)) for n,d in zip(ext['sae'],ext['prior_placebo_active'])],
    'stop_reason_points_to_exp3':ext['primary_endpoint_in_stopping_reason']==e3['protocol'],
    'stop_reason_points_to_own_trial':ext['primary_endpoint_in_stopping_reason']==ext['protocol']}
outs['pro']={k:sum(pro[k]) for k in ('randomized','completed','month24_primary')}

pool=x['siemers_pooled_mild']
outs['pooled_mild']={'randomized':sum(pool['randomized_active_placebo']),
    'relative_reduction_percent':{name:str(round((D(pbo)-D(tx))*100/D(pbo),1))
        for name,pbo,tx,printed in pool['placebo_active_printed_percent']}}
assert all(outs['pooled_mild']['relative_reduction_percent'][r[0]]==r[3] for r in pool['placebo_active_printed_percent'])
assert outs['checks_summary']['gap']==1
assert outs['checks_summary']['decision_conflicts']==1
assert outs['checks_summary']['arm_arithmetic_gaps']==0
assert outs['expedition3']['primary_active_placebo']==2120 and outs['expedition3']['randomized_active_placebo']==2129
assert outs['feeding_trials']['E2_total']==x['doody_randomized_active_placebo'][1]
assert outs['extension']['stop_reason_points_to_exp3'] and not outs['extension']['stop_reason_points_to_own_trial']
assert outs['pro']=={'randomized':26,'completed':0,'month24_primary':0}
print(json.dumps(outs, ensure_ascii=False, indent=2))
