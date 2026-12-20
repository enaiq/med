#!/usr/bin/env python3
"""Reproduce publication-level evidence; optional source mode checks the public original bytes."""
from pathlib import Path
from fractions import Fraction
from html.parser import HTMLParser
from math import comb
import argparse, hashlib, json, re, subprocess, xml.etree.ElementTree as ET, zipfile

HERE=Path(__file__).resolve().parent
V=json.loads((HERE/"source-values.json").read_text())

def norm(s):
    s=s.replace('\xa0',' ').replace('\u202f',' ').replace('\u2009',' ').replace('\u2212','-')
    return re.sub(r'\s+', ' ', s).strip().casefold()

def percentages(n, hits):
    return [round(100*y/x,1) for x,y in zip(n,hits)]

def fisher(a,b,n,m):
    t=a+b
    q={x:Fraction(comb(t,x)*comb(n+m-t,n-x),comb(n+m,n))
       for x in range(max(0,t-m),min(t,n)+1)}
    return float(sum(g for g in q.values() if g<=q[a]))

def s1_table(doc):
    ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    with zipfile.ZipFile(doc) as zh:
        x=ET.fromstring(zh.read('word/document.xml'))
    for table in x.findall('.//w:tbl',ns):
        alltext=''.join(i.text or '' for i in table.findall('.//w:t',ns))
        if "Actual treatment duration, weeks" not in alltext:continue
        rows=[[''.join(i.text or '' for i in col.findall('.//w:t',ns)) for col in row.findall('w:tc',ns)] for row in table.findall('w:tr',ns)]
        assert sum("Actual treatment duration, weeks" in c for row in rows for c in row)==1
        return rows
    raise AssertionError("PACIFIC-5 supplement exposure table missing")

def assess_registries(directory):
    c={f:json.loads((directory/(f+'.json')).read_text()) for f in ['ctg-pac','ctg-pac5','ctg-pac6','ctg-poseidon','ctg-gem']}
    ids=['NCT02125461','NCT03706690','NCT03693300','NCT03164616','NCT03728556']
    assert [x['protocolSection']['identificationModule']['nctId'] for x in c.values()]==ids
    pac=[sum(V['PACIFIC']['randomized']), sum(V['PACIFIC5']['randomized']), V['PACIFIC6']['n']]
    assert [c[k]['protocolSection']['designModule']['enrollmentInfo']['count'] for k in list(c)[:3]]==pac
    q=c['ctg-pac5']['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
    outcomes=[q[0],q[1],q[2]]
    p5=V['PACIFIC5']
    obs=[(float(o['analyses'][0]['paramValue']),float(o['analyses'][0]['pValue'])) for o in outcomes]
    assert obs==[(p5['mitt_PFS']['hr'],p5['mitt_PFS']['p']),(p5['mitt_OS']['hr'],p5['mitt_OS']['p']),
                (p5['itt_PFS']['hr'],p5['itt_PFS']['nominal_p'])]
    q6=c['ctg-pac6']['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][0]
    assert 'up to 6 months' in norm(q6['timeFrame'])
    rates=[int(cl['categories'][0]['measurements'][0]['value']) for cl in q6['classes']]
    assert rates==[V['PACIFIC6']['entire_possible_related_34'],V['PACIFIC6']['primary_possible_related_34_before_six_months']]
    titles=[s['measure'] for s in c['ctg-poseidon']['protocolSection']['outcomesModule']['primaryOutcomes']]
    assert titles[0].startswith('Progression-Free Survival') and titles[1].startswith('Overall Survival')
    return {'ids':ids,'PACIFIC5_primary_and_nominal_fingerprint':obs,'PACIFIC6_grade34_possible_counts_all_and_6m':rates}

def audit_raw(directory):
    meta=json.loads((HERE/'sources.json').read_text())
    records={}
    class Text(HTMLParser):
        def __init__(self): super().__init__(); self.out=[]
        def handle_data(self,d): self.out.append(d)
    for row in meta['frozen']:
        f=directory/row['file']
        b=f.read_bytes()
        sha=hashlib.sha256(b).hexdigest(); assert sha==row['sha256'],f.name
        ft=row['format']; page=row.get('page')
        if ft=='pdf':
            assert b.startswith(b'%PDF')
            cmd=['pdftotext','-raw']
            if page: cmd+=['-f',str(page),'-l',str(page)]
            src=subprocess.run(cmd+[str(f),'-'],stdout=subprocess.PIPE,check=True).stdout.decode()
        elif ft=='html':
            x=Text(); x.feed(b.decode('utf-8')); src=' '.join(x.out)
        elif ft=='xml':
            src=' '.join(''.join(x.itertext()) for x in ET.fromstring(b).iter() if x.tag.rsplit('}',1)[-1] in {'p','article-title','AbstractText','caption'})
        elif ft=='docx':
            content=s1_table(f)
            src=' '.join(' | '.join(r) for r in content)
            assert "48.4 (4–276)" in content[5][1]
            assert "28.3 (4–251)" in content[5][2]
            assert "52.6 (4–280)" in content[4][1] and "30.2 (4–262)" in content[4][2]
        else: src=b.decode()
        missed=[a for a in row.get('anchors',[]) if norm(a) not in norm(src)]
        assert not missed, (f.name,page,missed)
        records[f.name+(f':p{page}' if page else '')]={'sha256':sha,'anchors':len(row.get('anchors',[]))}
    return {'by_artifact':records,'independent_trial_registry_cells':assess_registries(directory)}

def numerical():
    a=V['PACIFIC']; b=V['PACIFIC5']; c=V['PACIFIC6']; g=V['GEMSTONE301']
    nominal=.05
    exe=[sum(x) for x in zip(b['excluded_egfr'],b['excluded_alk'],b['excluded_unknown'])]
    assert [u-v for u,v in zip(b['randomized'],exe)]==b['mitt']
    assert a['PDL1_lt1_OS']['hr']>1 and a['PDL1_lt1_PFS']['hr']<1
    assert all(x['ci'][0]<1<x['ci'][1] for x in [a['PDL1_lt1_OS'],a['PDL1_lt1_PFS'],b['cCRT_PFS'],b['sCRT_PFS']])
    assert b['actual_duration_in_text_months']==b['actual_duration_S1_weeks']
    assert percentages(b['safety'],b['at_least_13_cycles'])==b['at_least_13_pct']
    assert percentages(b['safety'],b['at_least_26_cycles'])==b['at_least_26_pct']
    assert b['mitt_PFS']['p']<nominal<b['mitt_OS']['p'] and b['itt_PFS']['nominal_p']<nominal
    nn=b['safety']
    af=b['any_fatal_AE']
    tr=b['causally_related_fatal_AE']
    return {
      'PACIFIC': {'PDL1_lt1_n':sum(a['PDL1_lt1_OS']['n']),'OS_median_difference_mo':round(a['PDL1_lt1_OS']['median_months'][0]-a['PDL1_lt1_OS']['median_months'][1],5),
        'OS_5y_D_minus_placebo_pp':round(a['PDL1_lt1_OS']['five_year_pct'][0]-a['PDL1_lt1_OS']['five_year_pct'][1],4),'OS_and_PFS_point_HRs':[a['PDL1_lt1_OS']['hr'],a['PDL1_lt1_PFS']['hr']]},
      'PACIFIC5': {'actual_weeks_in_approx_calendar_months':[round(x*7/(365.25/12),5) for x in b['actual_duration_S1_weeks']],
        'printed_unit_scale_ratio':365.25/(7*12), 'ITT_to_mITT_exclusions_per_arm':exe, 'safety_n':sum(b['safety']), 'mITT_n':sum(b['mitt']),
        'at_least_13_and_26_cycles_percentage_recomputations':[percentages(nn,b['at_least_13_cycles']),percentages(nn,b['at_least_26_cycles'])],
        'fatal_AE_any_cause':{'counts':af,'rates':percentages(nn,af),'two_sided_unadjusted_Fisher_context_only':fisher(*af,*nn)},
        'fatal_AE_causally_related':{'counts':tr,'rates':percentages(nn,tr),'two_sided_unadjusted_Fisher_context_only':fisher(*tr,*nn)},
        'T3_to_S3_grade34_deltas':[k-j for k,j in zip(b['any_grade34_S3'],b['highest_grade34_T3'])],
        'hierarchy':{'mITT_PFS_passes_ordinary_005':True,'mITT_OS_interim_P_exceeds_005':True,'ITT_PFS_nominal_P_despite_hierarchy_stop':b['itt_PFS']['nominal_p']}},
      'PACIFIC6':{'primary_grade34_6m_pct':percentages([c['n']],[c['primary_possible_related_34_before_six_months']])[0],
        'whole_followup_grade34_pct':percentages([c['n']],[c['entire_possible_related_34']])[0],
        'linked_sCRT_aggregate':{'n':c['n'],'median_pfs_mo':c['median_pfs'],'os36_pct':c['os_36_pct']}},
      'POSEIDON':V['POSEIDON'],
      'GEMSTONE301':{'arm_n':g['randomized'],'median_PFS_three_sources': [g['original_interim_PFS_months'],g['WCLC_final_PFS_months'],g['EMA_updated_PFS_months']],
        'WCLC_36mo_OS_pair':g['WCLC_OS_36_percent'],'EMA_os_ci':g['EMA_OS_CI'],'EMA_OS_p':g['EMA_OS_p']}}
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--raw-dir',type=Path)
    a=p.parse_args()
    out=numerical()
    if a.raw_dir: out['raw_checks']=audit_raw(a.raw_dir)
    print(json.dumps(out,indent=2,ensure_ascii=False))
if __name__=='__main__': main()
