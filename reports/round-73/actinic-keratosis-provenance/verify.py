#!/usr/bin/env python3
"""Audit public aggregate figures. Python stdlib plus pdftotext for --raw-dir."""
import argparse
from functools import reduce
import hashlib
from html import unescape
from itertools import product
import json
from math import comb, erfc, sqrt
from pathlib import Path
import re
import subprocess
import unicodedata
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE=Path(__file__).resolve().parent

def norm(s):
    return re.sub(r'\s+', '', unicodedata.normalize('NFKC', s)).casefold()

def publish_html(s):
    s=re.sub(r'\\u([0-9a-fA-F]{4})',lambda m:chr(int(m[1],16)),s)
    s=s.replace(r'\"','"').replace(r'\n','\n')
    return unescape(re.sub(r'<[^>]+>', ' ',s))

def pdf(f):
    return subprocess.check_output(['pdftotext','-layout',str(f),'-'],text=True)

def xt(f):return ''.join(ET.parse(f).getroot().itertext())

def exact(t):
    n=[a+b for a,b in t]; x=sum(r[1] for r in t)
    den=comb(sum(n),x)
    def mass(b): return reduce(lambda u,v:u*v,(comb(i,j) for i,j in zip(n,b)),1)
    obs=mass([r[1] for r in t])
    allowed=(b for b in product(*(range(min(i,x)+1) for i in n)) if sum(b)==x)
    return sum(w for b in allowed if (w:=mass(b)) <=obs)/den

def pearson2(t):
    (a,b),(c,d)=t
    q=(a+b+c+d)*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
    return erfc(sqrt(q/2))

def pc(a,b):return 100*a/b

def main(obj):
    z=obj['zhu']; c=obj['cmj']; ah=obj['ahmady']; d=obj['dijkstra']
    w=[]
    for item,numbers in z['table2']:
        for grp,(point,pvalue,lo,hi) in zip(('all_failure','resistant_3m','recurrent_12m'),numbers):
            a,b=sqrt((lo-.005)*(hi-.005)),sqrt((lo+.005)*(hi+.005))
            p_lo,p_hi=point-.005,point+.005
            if not (max(a,p_lo)<min(b,p_hi)):
                w.append({'field':item,'population':grp,'point':point,'printed_p':pvalue,'ci':[lo,hi],
                          'log_wald_geometric_center_if_exact':sqrt(lo*hi),'possible_log_wald_center_rounding_range':[a,b],'printed_point_rounding_range':[p_lo,p_hi]})
    rel={'age':{'exact':exact(c['by_age'])}}
    for key,tab in [('gender',c['by_gender']),('number',c['by_number']),('location',c['by_lesion_location']),('size',c['by_lesion_size'])]:
        rel[key]={'exact':exact(tab),'pearson':pearson2(tab)}
    sh=[]
    for i in range(5):
        t=[[54-i,i],[42+i,4-i]]
        changes=abs(i-4)+abs(4-i-3)
        sh.append({'four_failures_hypothetical_size_table':t,'pearson':pearson2(t),'exact':exact(t),'min_classification_changes':changes})
    return {
     'zhu':{'flows':[z['enrolled']-z['resistant_3m'],z['initial_complete']-z['lost_after_initial'],z['completed_12m']-z['recurred']],
            'initial_responders_pct_of_enrolled':pc(33,38),
            'reported_sustained_pct_all_initial_responders':pc(29,33),
            'sustained_pct_among_initial_responders_observed_at_12m':pc(29,32),
            'sustained_pct_all_enrolled_loss_classed_as_failure':pc(29,38),
            'sustained_pct_all_enrolled_loss_classed_as_success':pc(30,38),
            'multisite_crude_OR':5*26/(3*3),'multisite_crude_Fisher':exact([[5,3],[3,26]]),
            'male_has_zero_observed_failure':'For male only, log likelihood is sum -log(1+exp(eta+beta_male)); its derivative is strictly negative as long as any male row remains and each of them has outcome zero. There is no finite unconstrained maximum for beta_male holding other coefficients fixed.',
            'log_wald_incompatible_even_after_rounding_rows':w,'log_wald_checked_cells':21},
     'cmj':{'tables_p':rel,'total_location_size_responses':[[96,4],[96,4],[93,7]],
            'visits':c['seen_6m'], 'last_visit':c['seen_12m'],
            'supp_lesion_total':sum((i+1)*v for i,v in enumerate(c['supp_baseline_number_of_lesions_per_patient'])),
            'same_positions_min_changed':abs(93-96),
            'hypothetical_four_failure_tables':sh},
     'ahmady':{'matched_randomized_n':sum(ah['randomized_arms']),
             'all_event_count':sum(ah['all_cancers_per_arm']),
             'field_location_event_total':sum(ah['site_counts_preexisting_grade3_grade2_nonpreexisting_unresolved']),
             'four_year_risk_ratio_grade3_vs_grade1or2':20.9/2.4,'four_year_risk_ratio_grade3_vs_all':20.9/3.7,
             'four_year_risk_grade3_minus_grade1or2_percentage_points':20.9-2.4,
             'crude_any_followup_risk_pct':[pc(9,49),pc(17,575)]},
     'dijkstra':{'AK_lesion_complete_pct':pc(d['ak_complete'],d['ak_lesions']),
                 'AK_lesion_partial_pct':pc(d['ak_partial'],d['ak_lesions']),
                 'mismatch_to_Zhu_pct_points':d['zhu_cited_ak_complete_pct']-pc(d['ak_complete'],d['ak_lesions'])}
    }

def originals(raw):
    specs={
      'huashan24.pdf':(pdf,['ChiCTR1800019213','Olsen 3级','采用单','因素、多因素逻辑回归','Male n (%)','6 (15.79)','0 (0.00)','6 (20.69)',
        'Gender','0.32','0.12','0.20-2.74','0.92','0.94','0.02-29.49','28.43','508.73','97.54','5787.09',
        '32 patients completed 4 follow-ups','29/33','33/38','20.9%','5倍','仅50%获得完全缓解']),
      'trial-who.html':(lambda p:publish_html(p.read_text()),['Last refreshed on: 22 July 2019','Main ID: ChiCTR1800019213',
        'Target sample size','Case series:300','Study type: Observational study','Study design: Single arm','AKs were classified as grade I~II']),
      'multicenter-original.pdf':(pdf,['84 patients with actinic keratosis','50 (92.6)','43 (93.5)','0.8626','96 (96.0)','4 (4.0)','0.0813']),
      'multicenter.xml':(xt,['ChiCTR1800019213','seven study centers','84 AK patients with 100 AK lesions','Statistical analyses were performed using the SAS 9.4','chi-squared test','63 and 68 patients']),
      'ahmady.pdf':(pdf,['Olsen grade IIIa','49','20.9 (10.8-38.1)','7.11 (3.16-15.99)','6.72 (2.94-15.34)','Olsen grades I-II','575','2.4 (1.4-4.2)',
        'a diagnosed cSCC had arisen at the site of a former AK lesion','For 5 cSCCs','16. Jansen MHE','33.5 (18.2-56.3)']),
      'jansen-orig.pdf':(pdf,['NCT02281682','A total of 624 patients','reduction of 75%','74.7%', '53.9%', '37.7%', '28.9%']),
      'dijkstra.xml':(xt,['50% of the nodular BCCs','one of the four solar keratosis lesions','partial remission in the other three']),
      'criscione.xml':(xt,['169 participants','7784','0.60% at 1 year and 2.57% at 4 years','Approximately 65% of all primary SCCs','previously were diagnosed clinically as AKs']),
      'biomarker26.html':(lambda p:publish_html(p.read_text()),['60%的cSCC患者有AK病史','10.1002/cncr.24284','0.025% ~ 16%'])}
    out={}
    for name,(reader,strings) in specs.items():
        path=raw/name
        s=norm(reader(path))
        if bad:=[v for v in strings if norm(v) not in s]:raise AssertionError((name,bad))
        out[name]={'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'anchors':len(strings)}
    docpath=raw/'multicenter-supp.docx'
    with ZipFile(docpath) as zipf:
        doc=ET.fromstring(zipf.read('word/document.xml'))
        ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
        table=doc.find('.//w:tbl',ns)
        rr=[[''.join(q.text or '' for q in td.findall('.//w:t',ns)) for td in tr.findall('w:tc',ns)] for tr in table.findall('w:tr',ns)]
        for a,b in [('≤1, n (%)','54 (54.0)'),('>1, n (%)','46 (46.0)'),('Head, face and neck','98 (98.0)'),('Trunk and limbs','2 (2.0)'),('1','73 (86.9)'),('2','7 (8.3)'),('3','3 (3.6)'),('4','1 (1.2)')]:
            assert any(row[-2:]==[a,b] for row in rr),(a,b)
        out['multicenter-supp.docx']={'sha256':hashlib.sha256(docpath.read_bytes()).hexdigest(),'anchors':8}
    check=json.loads((raw/'jansen-reg.json').read_text())['protocolSection']
    assert check['identificationModule']['nctId']=='NCT02281682'
    out['jansen-reg.json']={'anchors':1,'sha256':hashlib.sha256((raw/'jansen-reg.json').read_bytes()).hexdigest()}
    return out

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--raw-dir',type=Path)
    p=a.parse_args()
    result=main(json.loads((HERE/'source-values.json').read_text()))
    if p.raw_dir: result['raw_checks']=originals(p.raw_dir)
    print(json.dumps(result,indent=2,sort_keys=True,ensure_ascii=False))
