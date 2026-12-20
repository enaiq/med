#!/usr/bin/env python3
"""Rebuild first-line ovarian PARP provenance and forest models using published aggregate values."""
import argparse
from html import unescape
import hashlib, json, re, subprocess, unicodedata
import xml.etree.ElementTree as ET
from math import erfc,exp,log,sqrt
from pathlib import Path
here=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('--raw-dir',type=Path)
raw=p.parse_args().raw_dir
v=json.loads((here/'source-values.json').read_text())
a,b,s,g,r,m=[v[k] for k in ('domestic_2022','domestic_2025','solo','prime','prima','meta')]

def pct(n,d):return 100*n/d
def x(h,l,u):return log(h), (log(u)-log(l))/3.92
def intervals(l,u):return (log(l)+log(u))/2,(log(u)-log(l))/3.92
def pack(b):return [round(k,9) for k in b]
def dl(a):
    w=[s**-2 for y,s in a]; W=sum(w); mu=sum(j*y for j,(y,s) in zip(w,a))/W
    q=sum(j*(y-mu)**2 for j,(y,s) in zip(w,a)); df=len(a)-1
    t=max(0,(q-df)/(W-sum(j*j for j in w)/W))
    w=[1/(s*s+t) for y,s in a]
    mu=sum(j*y for j,(y,s) in zip(w,a))/sum(w); se=sum(w)**-.5
    return dict(zip(('HR','ci_low','ci_high','P','Q','tau2','I2_pct'),pack((exp(mu),exp(mu-1.96*se),exp(mu+1.96*se),erfc(abs(mu/se)/sqrt(2)),q,t,100*max(0,(q-df)/q)))))
def ceilrounded(actual,targets):
    return tuple(round(t,1) for t in actual)==tuple(targets)
assert a['text_PAOLA']==a['text_SOLO_extension']!=a['table_PAOLA']
assert b['HR']==s['seven_year_os']['HR'] and b['P']==s['seven_year_os']['nominal_p']
assert b['P']/s['seven_year_os']['interim_boundary']==4
assert [x+y-z for x,y,z in zip(s['global_randomized'],s['china_randomized'],s['shared'])]==s['unique_registry']
assert sum(s['unique_registry'])==450
assert g['early_non_gBRCA_HRp_or_unknown_total']==sum(g['proficient'])+sum(g['HR_indeterminate'])
assert g['early_non_gBRCA_HRd_total']==sum(g['HRd'])-sum(g['gBRCA'])
assert b['displayed_final_HRp']==g['inside_later_HRp']
pe,os=[sum(g[k]) for k in ('pfs_events','death_events')]
share=[pct(n,pe) for n in g['pfs_events']]
assert round(share[0],1)==g['published_pfs_event_shares'][0] and round(share[1],1)==41.1!=g['published_pfs_event_shares'][1]
assert ceilrounded([pct(n,os) for n in g['death_events']],g['published_death_event_shares'])
assert g['rwe_cited_hr_ci'][1:]==g['arm_median_limits'][0] and g['rwe_cited_hr_ci'][1:]!=g['pfs_hr'][1:]
oldwide=intervals(*m['VELIA_2019_wide'][1:])
assert tuple(round(i,4) for i in oldwide)==tuple(m['PLOS_2E'][0])
wide_2c=(log(m['VELIA_2019_wide'][0]),(log(1.00)-log(.64))/3.92)
beta,se=m['PLOS_2C'][0]
assert round(wide_2c[0],4)==beta and [round(exp(beta-1.96*se),2),round(exp(beta+1.96*se),2)]==[.64,1.00]
os_finger=[intervals(*s['seven_year_os']['HR'][1:]),intervals(*m['PAOLA_final_OS'][1:])]
assert [list(round(i,4) for i in z) for z in os_finger]==m['PLOS_3A']
corr_dl_asco=dl([x(*m['VELIA_ASCO_2020_narrow'])]+m['PLOS_2E'][1:])
corr_dl_trial=dl([x(*m['VELIA_2022_narrow'])]+m['PLOS_2E'][1:])
repl=dl(m['PLOS_2E'])
assert [round(repl[k],2) for k in ('HR','ci_low','ci_high')]==[.58,.38,.89]
osmeta=dl(m['PLOS_3A'])
assert [round(osmeta[k],2) for k in ('HR','ci_low','ci_high')]==[.73,.44,1.20]
output={
  'paola_2022_citation':{'prose':a['text_PAOLA'],'correct_table':a['table_PAOLA'],'reference_25':'SOLO1 5-year'},
  'solo_7_year_OS':{
      'P_to_boundary_ratio':4.0,'KM_survival_absolute_difference_pp':round(s['seven_year_os']['percent_alive'][0]-s['seven_year_os']['percent_alive'][1],1),
      'death_maturity_pct':round(pct(s['seven_year_os']['death_events'],s['seven_year_os']['randomized']),4),
      'union_by_arm':s['unique_registry'],'union_total':sum(s['unique_registry']),
      'China_investigator_event_pct':round(pct(sum(s['china_INV_events']),sum(s['china_randomized'])),4),
      'China_BICR_event_pct':round(pct(sum(s['china_BICR_events']),sum(s['china_randomized'])),4)},
  'prime':{'pfs_event_shares':pack(share),'pfs_risks_by_arm_pct':pack([pct(x,y) for x,y in zip(g['pfs_events'],g['randomized'])]),
      'whole_pfs_event_pct':round(pct(pe,sum(g['randomized'])),4),
      'death_event_shares_control':pack([pct(n,os) for n in g['death_events']]),
      'original_HR_ci':g['pfs_hr'][1:],'rwe_HR_ci':g['rwe_cited_hr_ci'][1:],'treated_median_PFS_ci':g['arm_median_limits'][0],
      'HRp_early_vs_confirmed_vs_indeterminate':[sum(g['proficient'])+sum(g['HR_indeterminate']),sum(g['proficient']),sum(g['HR_indeterminate'])],
      'non_gBRCA_HRd_confirmed':sum(g['HRd'])-sum(g['gBRCA']),
      'rwe_thrombocytopenia_grade_3_4_of_104_pct':round(pct(4,104),5),
      'rwe_clear_cell_0_of_104_pct':0.0},
  'prima_control': {'randomized':sum(r['OS_random']),'HRd_median':r['HRd_OS_median'],'placebo_later_HRd_PARPi_pct':round(pct(61,126),4),'placebo_later_ITT_PARPi_pct':round(pct(93,246),4)},
  'meta':{
    'VELIA_wide_limited_precision_2C_log_and_se':pack(wide_2c),
    'VELIA_2C_ci_from_printed_log_and_se':pack([exp(beta-1.96*se),exp(beta+1.96*se)]),
    'VELIA_wide_published_ci_2E_log_and_se':pack(oldwide),
    'fig2E_replication':repl,
    'fig2E_change_using_2022_narrow':corr_dl_trial,
    'fig2E_change_using_ASCO_quoted_narrow':corr_dl_asco,
    'fig2E_with_2022_narrow_and_early_PRIME_n132':dl([x(*m['VELIA_2022_narrow'])]+m['PLOS_2E'][1:]+[x(*g['early_non_gBRCA_HRd'][2:])]),
    'fig2F_replication':dl(m['PLOS_2F']),
    'fig2F_sensitivity_add_final_strict_PRIME_n85':dl(m['PLOS_2F']+[x(*g['inside_later_HRp'][2:])]),
    'fig3A_inputs_match_full_reported_OS_CIs': [pack(z) for z in os_finger],
    'fig3A_replication':osmeta}
}
def norm(t):
    t=unicodedata.normalize('NFKC',unescape(t)).translate(str.maketrans({'–':'-','—':'-','−':'-','鄄':'-','摇':' ','ﬁ':'fi'}))
    return re.sub(r'\s+','',t).casefold()
def gettext(f,kind,page=None):
    if kind=='PDF':return subprocess.check_output(['pdftotext','-f',str(page),'-l',str(page),'-raw',str(f),'-']).decode()
    if kind=='XML':return ' '.join(ET.parse(f).getroot().itertext())
    if kind=='HTML':return re.sub('<[^>]+>',' ',f.read_text())
    if kind=='PNG':
        r=subprocess.check_output(['tesseract',str(f),'stdout','--psm','11'],stderr=subprocess.DEVNULL)
        return r.decode()
    return f.read_text()
if raw:
    anchors={}
    for c in json.loads((here/'sources.json').read_text())['sources']:
        f=raw/c['file']; z=f.read_bytes()
        assert (len(z),hashlib.sha256(z).hexdigest())==(c['bytes'],c['sha256']),f
        n=0
        for h in c['anchors']:
            data=norm(gettext(f,c['format'],h.get('page')))
            fail=[i for i in h['tokens'] if norm(i) not in data]
            assert not fail,(f.name,h.get('page'),fail)
            n+=len(h['tokens'])
        anchors[c['file']]=n
    data=json.loads((raw/'solo-reg.json').read_bytes())
    f=data['resultsSection']['participantFlowModule']
    txt=f['recruitmentDetails']
    assert all(t in txt for t in ('Global Cohort: 391','China Cohort: 64','450 patients', '5 included in global cohort'))
    for k,n in (('prime',384),('prima',733),('paola1',806),('solo',450)):
        j=json.loads((raw/(k+'-reg.json')).read_bytes())['protocolSection']
        assert j['designModule']['enrollmentInfo']['count']==n
    output['raw_verification']={'anchors':anchors,'registries_checked_independently':4}
print(json.dumps(output,ensure_ascii=False,indent=2))
