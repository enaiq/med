#!/usr/bin/env python3
"""Recompute melanoma aggregate evidence with optional exact published source checks."""
import argparse, hashlib, html, itertools, json, math, re, subprocess, unicodedata
from pathlib import Path
from xml.etree import ElementTree as ET

BASE=Path(__file__).resolve().parent
V=json.loads((BASE/'source-values.json').read_text(encoding='utf8'))
def display(x):
    return f'{x:.2f}'
def normal(s):
    s=unicodedata.normalize('NFKC',s)
    s=s.replace('\u2212','-').replace('\u2013','-').replace('\u2014','-')
    return re.sub(r'\s+',' ',s).strip().casefold()
def buch(a,b):
    hr=a[0]/b[0]
    spread=1.96*math.hypot(math.log(a[2]/a[1])/3.92,math.log(b[2]/b[1])/3.92)
    return [hr,hr*math.exp(-spread),hr*math.exp(spread)]
def extrema(a,b,offset=.005):
    all_corners=[buch(t[:3],t[3:])[1] for t in itertools.product(*[(x-offset,x+offset) for x in [*a,*b]])]
    return [min(all_corners),max(all_corners)]
def stagep(tr):
    step=[tr['stage_IIB'],tr['stage_IIC']]
    return {
       'published_arm_1_one_decimal':[round(100*q[0]/tr['randomized'][0],1) for q in step],
       'pooled_one_decimal':[round(100*sum(q)/sum(tr['randomized']),1) for q in step],
       'pooled_counts':[sum(q) for q in step],'trial_n':sum(tr['randomized'])}
def registry(dp, f, key):
    j=json.loads((dp/f).read_text())
    q=j['protocolSection']; tr=V[key]
    assert q['identificationModule']['nctId']==tr['registration']
    assert q['designModule']['enrollmentInfo']['count']==sum(tr['randomized'])
    f0=j['resultsSection']['participantFlowModule']['periods'][0]['milestones']
    def counts(a):return [int(x['numSubjects']) for x in a['achievements']]
    assert counts(f0[0])==tr['randomized'] and counts(f0[1])==tr['treated']
    o=q['outcomesModule']['primaryOutcomes'][0]['description']
    assert ('new primary melanoma' in o.casefold()) == (key=='CheckMate76K')
    return {'trial_id':tr['registration'],'randomized':counts(f0[0]),'treated':counts(f0[1]),
    'RFS_structural_key':o[:263],'official_public_update':q['statusModule']['lastUpdatePostDateStruct']['date']}
def sourcecheck(dp):
    m=json.loads((BASE/'sources.json').read_text())
    results={}; failures=[]
    for a in m['frozen']:
        p=dp/a['file']
        d=p.read_bytes()
        sha=hashlib.sha256(d).hexdigest()
        assert sha==a['sha256'],p
        form=a['format']; page=a.get('page')
        if form=='pdf':
            assert d.startswith(b'%PDF')
            c=['pdftotext','-raw']
            if page:c+=['-f',str(page),'-l',str(page)]
            s=subprocess.run(c+[str(p),'-'],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,check=True).stdout.decode()
        elif form=='html':
            s=html.unescape(re.sub(r'<[^>]*>',' ',d.decode('utf-8')))
        elif form=='jats':
            s=' '.join(''.join(k.itertext()) for k in ET.fromstring(d).iter() if k.tag in ('article-title','caption','p','td'))
        else:s=d.decode()
        s=normal(s)
        missed=[z for z in a['anchors'] if normal(z) not in s]
        missregex=[z for z in a.get('regex',[]) if not re.search(z,s)]
        if missed or missregex: failures.append((p.name,page,missed,missregex))
        results[a['file']+(f':p{page}' if page else '')]={'anchors':len(a['anchors'])+len(a.get('regex',[])),'sha256':sha}
    assert not failures,failures
    return {'artifacts':results,'registries':[registry(dp,'kn716.json','KEYNOTE716'),registry(dp,'cm76.json','CheckMate76K')]}
def run():
    p,k,c,t=[V[x] for x in ('PRADO','KEYNOTE716','CheckMate76K','ITC_2026_reported')]
    assert p['no_distant_metastasis_ILN']+p['distant_metastasis_ILN']==p['all_attempted_ILN']
    assert p['enrolled']-p['metastatic_at_week6']==sum(p[x] for x in ('no_distant_metastasis_ILN','direct_TLND_no_distant_metastasis','no_surgery_no_distant_metastasis'))
    assert sum(p['response_strata_sizes'])==p['enrolled']-p['metastatic_at_week6']-p['no_surgery_no_distant_metastasis']
    assert [p['published_Figure4'][x]['risk'][0] for x in p['published_Figure4'] if x[:2] in ('a_','c_','d_','f_')]==[92,99,92,99]
    assert p['mpr_RFS_events_by_24m']>p['mpr_feasibility_max_recurrence_fully_followed']
    s=[stagep(k),stagep(c)]
    assert s[0]['published_arm_1_one_decimal']+s[1]['published_arm_1_one_decimal']==t['arm_1_only_stage_pct']
    early=k['efficacy'][2]; first=k['efficacy'][0]; alt=c['efficacy'][1]; original=c['efficacy'][0]
    last1=k['efficacy'][3];last2=c['efficacy'][2]
    out={x:buch(a,b) for x,a,b in [
       ('early_RFS',early['RFS'],original['RFS']),('early_DMFS',early['DMFS'],original['DMFS']),
       ('latest_RFS',last1['RFS'],last2['RFS']),('latest_DMFS',last1['DMFS'],last2['DMFS']),
       ('recode_first_CM76_RFS',early['RFS'],alt['RFS']),
       ('use_first_KN_RFS',first['RFS'],original['RFS']),
       ('use_first_KN_and_recode_CM76',first['RFS'],alt['RFS'])]}
    for x in ('early_RFS','early_DMFS','latest_RFS','latest_DMFS'):
       assert [display(q) for q in out[x]]==[display(q) for q in t[x]],(x,out[x],t[x])
    m=p['response_strata_sizes'][0]; h=p['mpr_null_hazard_free_landmark']; threshold=p['mpr_feasibility_max_recurrence_fully_followed']
    return {'PRADO':{'attempts_ILN':p['all_attempted_ILN'],'first_success_pct_of_attempt':[p['all_marked_on_first_attempt'],p['all_attempted_ILN'],100*p['all_marked_on_first_attempt']/p['all_attempted_ILN']],
       'MPR_pct_all':100*m/p['enrolled'],'MPR_pct_if_use_90_incorrectly':100*m/p['no_distant_metastasis_ILN'],
       'Figure4':p['published_Figure4'],
       'fully_followed_binomial_threshold_check':{str(a):sum(math.comb(m,j)*(1-h)**j*h**(m-j) for j in range(a+1)) for a in [threshold,threshold+1,p['mpr_RFS_events_by_24m']]}},
       'KEYNOTE716_safety_regulator':{'randomized':k['randomized'],'treated':k['treated'],'all_safety':sum(k['treated'])},
       'ITC_published_table_stage_scope':dict(zip(('KEYNOTE716','CheckMate76K'),s)),
       'conditional_ITC_bucher':out,
       'conditions_primary_recode_lower_CI_rounding_envelope':extrema(early['RFS'],alt['RFS']),
       'CheckMate76K_first_RFS_categorization_counts_only':{
         'all_primary_events':c['first_RFS_total_events'],
         'new_primaries': [a+b for a,b in zip(c['first_RFS_new_primary_invasive'],c['first_RFS_new_primary_in_situ'])],
         'subtract_first_event_new_primaries_only':[n-a-b for n,a,b in zip(c['first_RFS_total_events'],c['first_RFS_new_primary_invasive'],c['first_RFS_new_primary_in_situ'])]}}
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--raw-dir',type=Path)
    a=p.parse_args()
    r=run()
    if a.raw_dir:r['raw_checks']=sourcecheck(a.raw_dir)
    print(json.dumps(r,ensure_ascii=False,indent=2))
