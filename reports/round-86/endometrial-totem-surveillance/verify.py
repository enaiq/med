#!/usr/bin/env python3
"""Recompute published aggregate contrasts and validate frozen source anchors."""
import argparse
import hashlib
import html
import json
import math
import re
import subprocess
import unicodedata
import xml.etree.ElementTree as ET
from html.parser import HTMLParser
from pathlib import Path

base = Path(__file__).resolve().parent
p = argparse.ArgumentParser()
p.add_argument('--raw-dir', type=Path)
args = p.parse_args()
d = json.loads((base/'source-values.json').read_text(encoding='utf-8'))
pub = d['public_labels']
f = pub['jco_2022']
q = pub['gynecol_oncol_2024']
a = pub['asco_2021']
n = f['available_for_analysis']
high = q['int_high'] + q['min_high']
low = q['int_low'] + q['min_low']
assert low + high == n == q['available_for_analysis'] == a['available_for_analysis']
assert pub['china_asco_2021']['attend_pct_all_int_min'] == a['attend_pct_all_int_min']
S = d['final_by_risk']
ct = {k:v['scheduled_ct_count_first_two_years'] for k,v in S.items()}
exact = {
    'risk_distribution': {'low':low,'high':high,'high_percent':100*high/n,'low_percent':100*low/n},
    'first_two_years_scheduled_ct': ct,
    'int_minus_min_scheduled_ct': {k:ct[k+'_int']-ct[k+'_min'] for k in ['low','high']},
    'complete_followup_clinical_visits': {k:v['visits_five_years'] for k,v in S.items()},
    'randomized_by_source': {k:v['randomized'] for k,v in pub.items() if 'randomized' in v},
    'randomized_minus_main_analysis': {k:v['randomized']-n for k,v in pub.items() if 'randomized' in v},
    'main_analysis_percent_using_each_reported_randomized_count': {str(m):100*n/m for m in sorted({v['randomized'] for v in pub.values() if 'randomized' in v})},
    'publication_randomized_range_people': max(v['randomized'] for v in pub.values() if 'randomized' in v)-min(v['randomized'] for v in pub.values() if 'randomized' in v),
    'analysis_percent_rounds_to_main_printed': round(n/f['randomized']*100,1)==f['analysis_percent_printed'],
    'outcome_waves': {'source_os_difference_int_minus_min_pp':round(f['os_pct_int_min'][0]-f['os_pct_int_min'][1],6),
                      'two_abstract_followup_medians_months': [a['followup_months'],f['followup_months']],
                      'conference_exams_mean_ratio_int_over_min': a['exams_mean_int_min'][0]/a['exams_mean_int_min'][1],
                      'conference_exams_mean_difference': round(a['exams_mean_int_min'][0]-a['exams_mean_int_min'][1],6),
                      'hrqol_actual_percent':100*q['actual_hrqol_any']/n,
                      'cost_actual_percent':100*q['actual_cost_any']/n,
                      'hrqol_and_cost_not_entering_actual_analysis':[n-q['actual_hrqol_any'],n-q['actual_cost_any']]},
    'recurrences':{'low_percent':100*d['recurrences']['low']/low,'high_percent':100*d['recurrences']['high']/high,'crude_total':sum(d['recurrences'].values())},
    'registry_date_and_time_labels':{k:d['registration'][k] for k in ('actual_enrollment','last_posted','outcome_structured','objective_text_primary_calendar_years','registered_ct_first_two_years')},
}
assert exact['int_minus_min_scheduled_ct']=={'low':2,'high':0}
assert exact['analysis_percent_rounds_to_main_printed']
assert pub['china_asco_2021']['followup_summary'] != a['followup_summary']
assert pub['jgo_review_2022']['mean_recorded_exams_as_percent']==a['exams_mean_int_min']

c = d['ceog_woscan']
g = c['group_sizes']
r = c['table3']
def f3(events):
    event_total = sum(events)
    denom = math.comb(sum(g),event_total)
    m = lambda xs: math.prod(math.comb(u,x) for u,x in zip(g,xs))
    obs=m(events)
    weights=[]
    for i in range(min(g[0],event_total)+1):
        for j in range(min(g[1],event_total-i)+1):
            k=event_total-i-j
            if 0<=k<=g[2]:
                weights.append(m([i,j,k]))
    assert sum(weights)==denom
    return sum(w for w in weights if w<=obs)/denom
tab = {k:{'events':v[0],'total':sum(v[0]),'printed_fisher_p':v[1],'reconstructed_fisher_p':f3(v[0])} for k,v in r.items()}
tab['p_matches_at_printed_precision']=sum(round(v['reconstructed_fisher_p'],2)==v['printed_fisher_p'] for v in tab.values())
m_ir=g[0]-c['ir_non_endometrioid_n']
one_decimal_counts=[i for i in range(m_ir+1) if round(100*i/m_ir,1)==c['ir_endometrioid_distant_printed_pct']]
assert one_decimal_counts==[7]
assert r['total_distant'][0][0]==sum(one_decimal_counts)+c['ir_non_endometrioid_distant']
exact['ceog_woscan']={'table3':tab,'ir_endometrioid_n':m_ir,'ir_endometrioid_confirmed_distant':one_decimal_counts[0],'results_reconstructed_ir_distant':sum(one_decimal_counts)+c['ir_non_endometrioid_distant'],'table3_ir_distant':r['total_distant'][0][0],'discussion_ir_distant':c['ir_discussion_denominator'],'table3_ir_distant_pct_unrounded':100*r['total_distant'][0][0]/g[0],'if_discussion_distant_pct':100*c['ir_discussion_denominator']/g[0]}

class RenderedText(HTMLParser):
    def __init__(self,s):
        super().__init__(convert_charrefs=True)
        self.out=[]
        self.feed(s)
    def handle_data(self,s):
        self.out.append(s)

def norm(x):
    return re.sub(r'[\s\u0007]+','',''.join(unicodedata.normalize('NFKC',html.unescape(x)).casefold()))

if args.raw_dir:
    checks={}
    for s in json.loads((base/'sources.json').read_text(encoding='utf-8'))['pinned']:
        name=s['file']
        path=args.raw_dir/name
        raw=path.read_bytes()
        assert hashlib.sha256(raw).hexdigest()==s['sha256'], name
        if s['type']=='pdf':
            cmd=['pdftotext','-layout']
            if s.get('pdf_page'):
                cmd+=['-f',str(s['pdf_page']),'-l',str(s['pdf_page'])]
            body=subprocess.check_output(cmd+[str(path),'-'],text=True)
        elif s['type']=='xml':
            root=ET.fromstring(raw)
            body=' '.join(root.itertext())
        elif s['type']=='html':
            body=' '.join(RenderedText(raw.decode('utf-8')).out)
        elif s['type']=='json':
            content=json.loads(raw)
            if name=='asco21.json':
                body=' '.join(RenderedText(content['message']['abstract']).out)
            else:
                section=content['protocolSection']
                assert section['identificationModule']['nctId']==d['registration']['id']
                assert section['designModule']['enrollmentInfo']=={'count':d['registration']['actual_enrollment'],'type':'ACTUAL'}
                assert section['statusModule']['lastUpdatePostDateStruct']['date']==d['registration']['last_posted']
                assert section['outcomesModule']['primaryOutcomes'][0]['timeFrame']==d['registration']['outcome_structured']
                inter=section['armsInterventionsModule']['interventions']
                for row,key in zip(inter,['low_int','high_int','low_min','high_min']):
                    onset=row['description'].split('\n\n')[0]
                    assert ('CT every 12 months' in onset)==(d['registration']['registered_interval_months'][key]==12)
                body=json.dumps(section,ensure_ascii=False)
        else:
            raise ValueError(s['type'])
        t=norm(body)
        miss=[b for b in s['anchors'] if norm(b) not in t]
        assert not miss,(name,miss)
        checks[name]=len(s['anchors'])
    exact['raw_checks']=checks
print(json.dumps(exact,indent=2,ensure_ascii=False,sort_keys=True))
