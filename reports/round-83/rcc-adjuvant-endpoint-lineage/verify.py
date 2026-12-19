#!/usr/bin/env python3
"""Reproduce the main endpoint and subgroup mappings using published aggregate sources."""
from argparse import ArgumentParser
from pathlib import Path
import hashlib,html,json,math,re,subprocess,unicodedata
import xml.etree.ElementTree as E

ROOT=Path(__file__).resolve().parent
def load(n):return json.loads((ROOT/n).read_text())
def norm(x):
    x=unicodedata.normalize('NFKC',html.unescape(x)).casefold()
    for c in '–−—~〜∼':x=x.replace(c,'-')
    return re.sub(r'\s+','',x)
def pp(a,b):return [round(x-y,7) for x,y in zip(a,b)]
def logcontrast(a,b):
    quant=1.959963984540054
    s=lambda x:math.log(x[2]/x[1])/(2*quant)
    se=math.hypot(s(a),s(b)); v=math.log(a[0]/b[0])
    rr=lambda x:round(x,8)
    return {'estimated_hr_ratio':rr(math.exp(v)),'approx_log_wald_se':rr(se),
            'approx_hr_ratio_interval':[rr(math.exp(v-quant*se)),rr(math.exp(v+quant*se))],
            'approx_two_sided_p':rr(math.erfc(abs(v)/se/math.sqrt(2)))}
def phase2(x):
    n=x['treated']; remain=x['figure3b_risk']; censor=x['figure3b_censored']
    events=[n-k-c for k,c in zip(remain,censor)]
    assert events==[0,0,2,3,3,3,4,4,4]
    before=remain[2]/n
    s=x['figure3b_reported_dfs_percent']
    candidates=[i for i in range(2,remain[2]+1) if s-.05<=100*before*(i-1)/i<s+.05]
    assert candidates==[17]
    return {'aggregate_cumulative_events_by_tick':events,'unique_integer_risk_set_for_step3':17,
            'recomputed_step3_S':round(before*16/17,9),'text_postop_pct':round(100*x['n_periop_any_text']/x['surgery'],7),
            'table_postop_highest_grade_combined_pct':round(100*sum(x['postop_grade_max_table'])/x['surgery'],7),
            'stay_table_minus_text_days_point_low_high':pp(x['length_of_stay_table'],x['length_of_stay_text'])}
def results(x):
    kn=x['kn564']; p=kn['primary_dfs_dec2020']; m=kn['mature_sep2023']; z=m['os_subgroups']; press=x['china_professional_press']
    assert m['os_at48']==press['ioncol']['shown_os'] and m['os_at24']!=press['ioncol']['shown_os']
    assert m['cutoff']==press['ioncol']['cutoff'] and m['os_events']==press['ioncol']['os_events']
    c=press['china_medical_tribune']['shown_CPS_negative_os']
    hits=[k for k,v in z.items() if v[1:]==c[1:]]
    assert hits==['sarcomatoid_present'] and z['CPS_negative'][0]==c[0]
    assert m['asco_fda_p_one_sided']<m['fda_os_boundary_one_sided']
    assert round(2*m['asco_fda_p_one_sided'],3)==m['nejm_p_printed']
    assert round(2*p['fda_p_one_sided'],3)==p['published_p_two_sided']
    return {'source_ids':{'KEYNOTE-564':kn['trial'],'PROSPER':x['prosper']['trial']},
            'ioncol_printed_minus_true_24m_pp':pp(press['ioncol']['shown_os'],m['os_at24']),
            'mature_24m_abs_arm_difference':pp(m['os_at24'][0:1],m['os_at24'][1:])[0],
            'mature_48m_abs_arm_difference':pp(m['os_at48'][0:1],m['os_at48'][1:])[0],
            'pembro_24m_estimates_by_distinct_cutoff':[p['os_at24'],kn['updated_jun2021']['os_at24'],m['os_at24']],
            'cps_interval_exact_donor_subgroup':hits,'formal_cps_negative':z['CPS_negative'],
            'mature_p_one_sided_two_sided':[m['asco_fda_p_one_sided'],2*m['asco_fda_p_one_sided'],m['nejm_p_printed']],
            'approx_descriptive_subgroup_contrasts':
                {'CPS_positive_vs_negative':logcontrast(z['CPS_positive'],z['CPS_negative']),
                 'sarc_present_vs_absent':logcontrast(z['sarcomatoid_present'],z['sarcomatoid_absent']),
                 'M1_NED_vs_M0':logcontrast(z['M1_NED'],z['M0'])},
            'renji_phase2':phase2(x['renji_phase2']),'prosper_randomized_vs_main_rfs':{'randomized':x['prosper']['randomized'],'rfs':x['prosper']['baseline_histology_rfs_population']}}
def ctr_check(raw,d):
    j=json.loads((raw/'kn564-reg.json').read_text())
    s=j['protocolSection']; o=j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
    assert s['identificationModule']['nctId']==d['kn564']['trial']
    assert s['statusModule']['overallStatus']=='COMPLETED'
    assert s['statusModule']['completionDateStruct']['date']=='2026-02-04'
    assert o[0]['type']=='PRIMARY' and o[0]['reportingStatus']=='POSTED'
    assert [int(x['value']) for x in o[0]['denoms'][0]['counts']]==d['kn564']['randomized']
    assert len(o)==11 and all(x['reportingStatus']=='NOT_POSTED' for x in o[1:])
    assert o[1]['title']=='Overall Survival (OS)'
    assert o[1]['anticipatedPostingDate'] not in ('',None)
    return {'planned_modified_date':s['statusModule']['lastUpdatePostDateStruct']['date'],
            'os_anticipated_posting_date_as_printed':o[1]['anticipatedPostingDate'],'numeric_outputs_present':1,'secondary_only_pending_fields':len(o)-1}

def verify_source_bytes(raw,d):
    checked={}
    for q in load('sources.json')['machine_sources']:
        p=raw/q['file']; b=p.read_bytes()
        assert len(b)==q['size'] and hashlib.sha256(b).hexdigest()==q['sha256'],p
        if q['format']=='pdf':
            t=subprocess.check_output(['pdftotext','-layout',str(p),'-']).decode('utf-8')
        elif q['format']=='xml':
            t=' '.join(E.fromstring(b).itertext())
        elif q['format']=='json': t=json.dumps(json.loads(b),ensure_ascii=False)
        else:t=b.decode('utf-8')
        s=norm(t)
        bad=[x for x in q['anchors'] if norm(x) not in s]
        assert not bad,(p.name,bad)
        checked[p.name]=len(q['anchors'])
    z=d['renji_phase2']
    p=raw/'renji24-oa.pdf'
    text=subprocess.check_output(['pdftotext','-layout','-f','6','-l','6',str(p),'-']).decode()
    for k,last in [('Subjects at risk','figure3b_risk'),('Subjects sensored','figure3b_censored')]:
        found=re.search(re.escape(k)+r'[^\n]*\n([^\n]+)',text)
        assert found and list(map(int,found[1].split()))==z[last]
    m=json.loads((raw/'renji-reg.json').read_text())['protocolSection']
    assert m['identificationModule']['nctId']==z['trial']
    outcome=m['outcomesModule']
    assert len(outcome['secondaryOutcomes'])==4
    assert not any('disease-free' in v['measure'].lower() for v in outcome['secondaryOutcomes'])
    return {'anchors':checked,'clinicaltrials_registry':ctr_check(raw,d),'phase2_registry_secondary_count':4,
            'phase2_risk_and_censor_ticks_from_pdf':len(z['figure3b_risk'])*2}
if __name__=='__main__':
    p=ArgumentParser();p.add_argument('--raw-dir',type=Path);a=p.parse_args()
    d=load('source-values.json');r=results(d)
    if a.raw_dir:r['raw_checks']=verify_source_bytes(a.raw_dir,d)
    print(json.dumps(r,ensure_ascii=False,indent=2))
