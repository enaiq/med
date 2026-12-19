#!/usr/bin/env python3
"""以公开汇总数据核验时间标签、分母、检验及区间。"""
import json
from pathlib import Path
from decimal import Decimal as D

x=json.loads(Path(__file__).with_name('inputs.json').read_text(encoding='utf-8'))

def rounded(s,places):
    d=D(str(s)); h=D(1).scaleb(-places)/2
    return (d-h,d+h)
def sig(row):
    a,l,u,p=map(lambda v:D(str(v)),row)
    return {'change_or_contrast':float(a),'ci_includes_0':l<=0<=u,'p_below_0.05':p<D('0.05')}

g=x['grossberg']; b=g['284']; j=x['japan']; f=x['fda_safety']; l=x['lee']; m=x['marinheiro']
labels=[]
for idx,((gm,gs),(base,sd),(w12,s12),adj,n) in enumerate(zip(
    b['registry_secondary_change_label_mean_SD'],b['FDA_baseline_mean_SD'],b['FDA_week12_observed_mean_SD'],
    b['FDA_week12_adjusted_within_arm_change'],b['efficacy_active_placebo'])):
    implied_min=rounded(gm,2)[0]+rounded(base,2)[0]
    labels.append(dict(arm=['active','placebo'][idx],eligible=n,registry_baseline_mean_SD_pair_matches_FDA=(gm,gs)==(base,sd),
         register_as_change_implied_week12_point=round(gm+base,2),
         register_as_change_implied_week12_lower_bound=str(implied_min),
         outside_1_7_maximum_if_same_raw_cohort=implied_min>D(7),
         reported_week12_raw=w12,reported_week12_adjusted_change=adj))
assert all(k['registry_baseline_mean_SD_pair_matches_FDA'] and k['outside_1_7_maximum_if_same_raw_cohort'] for k in labels)
fixed={k:sig(g['283'][k]) for k in ('fixed_2mg_cmai','fixed_2mg_cgi','fixed_1mg_cmai')}
flex={k:sig(b[k]) for k in ('overall_cmai','overall_cgi','posthoc_cmai','posthoc_cgi')}
assert fixed['fixed_2mg_cmai']['p_below_0.05'] and not fixed['fixed_2mg_cgi']['p_below_0.05']
assert not flex['overall_cmai']['p_below_0.05'] and flex['overall_cgi']['p_below_0.05']
assert flex['posthoc_cmai']['p_below_0.05'] and flex['posthoc_cgi']['p_below_0.05']
out={'CGI_S_284_registry_time_label':labels,'grossberg_283':fixed,'grossberg_284':flex,
  'lee':{'randomized':sum(l['randomized_active_placebo']),'received_drug_safety':sum(l['safety_active_placebo']),
      'efficacy':sum(l['efficacy_active_placebo']),'CMAI':sig(l['cmai']),'CGI_S':sig(l['cgi'])},
  'japan':{'randomized':j['randomized'],'efficacy':sum(j['efficacy1mg_2mg_placebo']),'TEAE_percent':[round(a/b*100,3) for a,b in j['TEAE_1mg_2mg_placebo']]},
  'huhn_fingerprint_matches_printed_counts': x['guideline']['claimed_rct_count']==x['huhn']['RCT'] and x['guideline']['claimed_drug_count']==x['huhn']['agents'],
  'marinheiro':{'TEAE_CI_contains_ratio_1':m['any_TEAE_RR'][1]<=1<=m['any_TEAE_RR'][2],'SAS_CI_contains_mean_difference_0':m['SAS'][1]<=0<=m['SAS'][2],
       'mortality_CI_contains_ratio_1':m['all_cause_mortality_RR'][1]<=1<=m['all_cause_mortality_RR'][2]},
  'FDA':{k:[round(a/b*100,3) for a,b in zip(f[k],f['safety_active_placebo'])] for k in ('sponsor_30d_since_last_dose','FDA_114d_since_randomization','all')}}
assert out['lee']['randomized']==345 and out['lee']['efficacy']==341
assert out['huhn_fingerprint_matches_printed_counts']
print(json.dumps(out,ensure_ascii=False,indent=2))
