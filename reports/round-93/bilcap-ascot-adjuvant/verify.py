#!/usr/bin/env python3
"""A source-anchored, aggregate-only cross-publication verification."""
import argparse
import hashlib
import json
import math
import re
import subprocess
import unicodedata
import xml.etree.ElementTree as ET
from html import unescape
from pathlib import Path

HERE = Path(__file__).resolve().parent
p = argparse.ArgumentParser()
p.add_argument('--raw-dir', type=Path)
a = p.parse_args()
v = json.loads((HERE / 'source-values.json').read_text())
b, bl = v['bilcap_2019'], v['bilcap_2022']
s, f = v['ascot_initial'], v['ascot_five_year']
c, g, e, q = (v[k] for k in ('chinese_2022','chinese_2025','pan_asian_esmo','chinese_medical_journal_control'))

def pp(n, d):
    return round(100 * n / d, 8)
def change(arr, other):
    return [round(i-j, 8) for i,j in zip(arr, other)]
def delta(arr):
    return round(arr[1]-arr[0], 8)
def km_order_bounds(n, at_risk, censored):
    """For identical boundaries, delay all censors for upper, advance all for lower."""
    events=n-at_risk-censored
    assert 0<=events<=n and censored<n
    return {'n':n,'risk':at_risk,'censored':censored,'events_implied':events,
            'percent_range':[pp(at_risk,n-censored),pp(n-events,n)]}
def possible(printed, interval):
    return printed+.05>=interval[0] and printed-.05<=interval[1]
def one(h, lower, upper):
    se = math.log(upper/lower) / (2*1.959963984540054)
    return math.erfc(abs(math.log(h)) / se / math.sqrt(2)) / 2
def wald(row, digits=3):
    h,l,u = row[:3]
    d=5*10**(-digits-1)
    p0=one(h,l,u)
    lo=one(h-d,l+d,u-d)
    hi=one(h+d,l-d,u+d)
    return {'ordinary_log_wald_one':p0,'ordinary_log_wald_two':2*p0,
            'one_conservative_rounding_range':[lo,hi],'two_conservative_rounding_range':[2*lo,2*hi]}

assert sum(b['randomized'])==447 and sum(b['pp'])==430
assert c['bilcap_p1278_n_medians_and_p']==[sum(b['randomized']), *b['itt_os_months'], b['pp_os_hr_ci_p'][-1]]
assert c['bilcap_p1286_medians_and_p']==[*b['itt_os_months'], b['itt_os_hr_ci_p'][-1]]
assert q['bilcap_itt_median_os_p']==c['bilcap_p1286_medians_and_p']
assert q['ascot_three_year_os_p_order_observation_s1']==[*s['os_at_three'],s['os_hr_ci_p'][-1]]
assert c['ascot_p1278_groups_order_observation_s1']['rfs']==c['ascot_p1286_groups_order_observation_s1']['rfs']==s['rfs_at_three']
assert c['ascot_p1278_groups_order_observation_s1']['called_both_significant']
assert s['os_hr_ci_p'][-1]<.05<s['rfs_hr_ci_p'][-1] and s['rfs_hr_ci_p'][1]<1<s['rfs_hr_ci_p'][2]
assert e['reported_rfs_at_three'][0]==s['rfs_at_three_ci'][0][1]
assert e['reported_rfs_at_three'][1]==s['rfs_at_three'][1]
assert e['reported_os_at_three']==s['os_at_three']
assert round(pp(sum(s['os_events']),sum(s['randomized'])))==e['reported_survival_event_percent']
assert g['reference_196']==e['reference_57'] and g['reference_196']!=c['reference_106']
assert g['ascot_os_at_five']==f['os_at_five'] and g['ascot_rfs_at_five']==f['rfs_at_five']
assert g['bilcap_median_os_months']==bl['itt_os_months']
assert sum(f['death_counts'])==f['total_deaths_2024_abstract'][0]
assert f['rfs_counts_2024_abstract']==[i+j for i,j in zip(f['recurrence_fig1'],f['death_without_recurrence_fig1'])]
assert sum(f['rfs_counts_2024_abstract'])==f['abstract_total_rfs'][0]
assert [round(pp(n,d),1) for n,d in zip(f['death_counts'],s['randomized'])]==f['abstract_arm_death_percentages']
assert round(pp(sum(f['rfs_counts_2024_abstract']),sum(s['randomized'])),1)==f['abstract_total_rfs'][1]
assert round(pp(sum(f['death_counts']),sum(s['randomized'])),1)!=f['total_deaths_2024_abstract'][1]
five=wald(f['jcog_os_hr_ci_p_labelled_one_sided'])
pj=f['jcog_os_hr_ci_p_labelled_one_sided'][-1]
assert pj>five['one_conservative_rounding_range'][1] and five['two_conservative_rounding_range'][0]<=pj<=five['two_conservative_rounding_range'][1]
assert round(five['ordinary_log_wald_one'],2)==f['jco2026_os_hr_ci_p_labelled_one_sided'][-1]
assert round(pj,3)==f['jco2024_os_p_labelled_one_sided']
rfs_f_unstrat=wald(f['rfs_unstratified_hr_ci'])
rfs_f_strat=wald(f['rfs_stratified_hr_ci'])
assert [round(t['ordinary_log_wald_two'],2) for t in [rfs_f_unstrat,rfs_f_strat]]==f['jco_2026_rfs_p_order_unstratified_stratified']

km3={outcome:[km_order_bounds(n,at,cens) for n,(at,cens) in zip(s['randomized'],v0)]
     for outcome,v0 in s['risk_table_at_three'].items()}
for outcome in ('os','rfs'):
    assert all(possible(printed,x['percent_range']) for printed,x in zip(s[f'{outcome}_at_three'],km3[outcome]))
assert not possible(c['ascot_p1278_groups_order_observation_s1']['os'][1],km3['os'][1]['percent_range'])
assert not any(possible(printed,x['percent_range']) for printed,x in zip(c['ascot_p1286_groups_order_observation_s1']['os'],km3['os']))
assert not possible(e['reported_rfs_at_three'][0],km3['rfs'][0]['percent_range'])
r={
 'bilcap':{
   'ITT_and_PP_n':[sum(b['randomized']),sum(b['pp'])],'difference_ITT_to_PP':change(b['randomized'],b['pp']),
   'main_CN_p1278_field_provenance':['ITT total','ITT treated median','ITT control median','PP test P'],
   'PP_over_ITT_p_ratio':b['pp_os_hr_ci_p'][-1]/b['itt_os_hr_ci_p'][-1],
   'ITT_wald_as_diagnostic': wald(b['itt_os_hr_ci_p'],2),
   'PP_wald_as_diagnostic': wald(b['pp_os_hr_ci_p'],2),
   'severe_distinct_from_toxicity': {
       'serious_AE_patients':b['serious_ae_people'],'serious_AE_events':b['serious_ae_event_counts'],
       'serious_AE_percent_randomized':[pp(n,d) for n,d in zip(b['serious_ae_people'],b['randomized'])],
       'treatment_toxicity_assessed_n':b['toxicity_capecitabine_safety_n']
   }
 },
 'ascot_initial':{
  'OS_RFS_technical_order':['overall survival: primary','relapse-free survival: secondary'],
  'three_year_true_OS_difference_S1_minus_observation_pp':delta(s['os_at_three']),
  'three_year_CN_p1278_OS_difference_pp':delta(c['ascot_p1278_groups_order_observation_s1']['os']),
  'three_year_CN_p1286_OS_difference_pp':delta(c['ascot_p1286_groups_order_observation_s1']['os']),
  'p1278_OS_shift_observation_and_S1_pp':change(c['ascot_p1278_groups_order_observation_s1']['os'],s['os_at_three']),
  'p1286_OS_shift_observation_and_S1_pp':change(c['ascot_p1286_groups_order_observation_s1']['os'],s['os_at_three']),
  'ESMO_observation_RFS_value_equals_original_CI_bound':e['reported_rfs_at_three'][0],
  'ESMO_RFS_difference_S1_minus_observation_pp':delta(e['reported_rfs_at_three']),
  'source_RFS_difference_S1_minus_observation_pp':delta(s['rfs_at_three']),
  'initial_OS_events_percentage':pp(sum(s['os_events']),sum(s['randomized'])),
  'JCOG_risk_table_same_boundary_order_only_KM_envelopes':km3,
  'OS_wald_as_diagnostic':wald(s['os_hr_ci_p']),'RFS_wald_as_diagnostic':wald(s['rfs_hr_ci_p'])
 },
 'ascot_final':{
  'matched_CN_2025_five_year_points':sum(z==w for k in ('os','rfs') for z,w in zip(g[f'ascot_{k}_at_five'],f[f'{k}_at_five'])),
  'five_year_OS_difference_pp':delta(f['os_at_five']),'five_year_RFS_difference_pp':delta(f['rfs_at_five']),
  'median_follow_up_months':f['follow_up_months'],
  'OS_wald_diagnostic_at_report_precision':five,
  'RFS_unstratified_wald_diagnostic':rfs_f_unstrat, 'RFS_stratified_wald_diagnostic':rfs_f_strat,
  'all_deaths':[sum(f['death_counts']),sum(s['randomized'])],
  'calculated_death_percentage':pp(sum(f['death_counts']),sum(s['randomized'])),
  'reported_death_percentage':f['total_deaths_2024_abstract'][1],
  'positive_RFS_events_consort':f['rfs_counts_2024_abstract'],
  'positive_RFS_total_percent':pp(sum(f['rfs_counts_2024_abstract']),sum(s['randomized'])),
  'trial_aggregate_perihilar_n':sum(f['perihilar']),
  'trial_aggregate_intrahepatic_n':sum(f['intrahepatic']),
  'trial_total':sum(s['randomized'])
 }
}
if a.raw_dir:
    work=a.raw_dir.resolve()
    src=json.loads((HERE/'sources.json').read_text())
    checks={}
    def normal(txt):
        txt=unicodedata.normalize('NFKC',unescape(txt)).casefold()
        for ch in '·–‑−—‐':
            txt=txt.replace(ch,'.' if ch=='·' else '-')
        return re.sub(r'\s+', '', txt)
    def parse(src, check, blob):
        kind=src['kind']
        if kind=='pdf':
            cmd=['pdftotext','-raw']
            if 'page' in check:
                pg=str(check['page'])
                cmd+=['-f',pg,'-l',pg]
            return subprocess.check_output([*cmd,str(work/src['file']),'-'],text=True)
        if kind=='crossref':
            j=json.loads(blob)['message']
            return j['DOI']+' '+re.sub('<[^>]+>',' ',j.get('abstract',''))
        if kind in ('pubmed','pmc'):
            j=ET.fromstring(blob)
            if 'pmid' in check:
                for n in j.findall('PubmedArticle'):
                    if n.findtext('./MedlineCitation/PMID')==str(check['pmid']):
                        j=n
                        break
                else: raise ValueError((src['file'],check['pmid']))
            return ' '.join(j.itertext())
        if kind=='nih':
            j=json.loads(blob)['protocolSection']
            return json.dumps([j['identificationModule']['nctId'],j['designModule']['enrollmentInfo'],j['statusModule']['lastUpdatePostDateStruct']],sort_keys=True)
        return re.sub('<[^>]+>',' ',blob.decode('utf8',errors='replace'))
    for k in src['downloaded']:
        blob=(work/k['file']).read_bytes()
        assert hashlib.sha256(blob).hexdigest()==k['sha256'],k['file']
        ct=0
        for chk in k['checks']:
            txt=normal(parse(k,chk,blob))
            missing=[anchor for anchor in chk['anchors'] if normal(anchor) not in txt]
            assert not missing,(k['file'],chk.get('page'),missing)
            ct+=len(chk['anchors'])
        checks[k['file']]=ct
    r['raw_checks']=checks
print(json.dumps(r,ensure_ascii=False,indent=2))
