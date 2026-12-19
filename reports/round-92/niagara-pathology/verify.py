#!/usr/bin/env python3
"""Reconstruct public aggregate effect/denominator fingerprints; verify source snapshots on demand."""
import argparse
from decimal import Decimal, ROUND_HALF_UP
import hashlib
from html import unescape
import json
import math
from pathlib import Path
import re
from statistics import NormalDist
import subprocess
import unicodedata
from xml.etree import ElementTree as E

HERE=Path(__file__).resolve().parent
def disp(x,d=1):
    return float(Decimal(str(x)).quantize(Decimal('1e-'+str(d)), rounding=ROUND_HALF_UP))

def norm(s):
    s=unicodedata.normalize('NFKC',s)
    s=s.translate(str.maketrans({'·':'.','–':'-','−':'-','～':'~','—':'-','‑':'-','\u00ad':'','\u200b':''}))
    return re.sub(r'\s+','',s).casefold()

def texts(root):
    return ' '.join(''.join(x.itertext()) for x in root.iter() if x.tag in {'AbstractText','p','title','caption','td','th','ArticleTitle','ArticleId','ELocationID','article-id','Year','Month','Day'})

def source(path,kind):
    if kind=='pdf':
        return subprocess.check_output(['pdftotext','-layout',str(path),'-'],text=True)
    if kind=='jats':
        return texts(E.parse(path).getroot())
    elif kind=='html':
        s=path.read_text(encoding='utf-8',errors='replace')
        s=re.sub(r'<(script|style)\b[^>]*>.*?</\1>',' ',s,flags=re.S|re.I)
        return unescape(re.sub(r'<[^>]*>',' ',s))
    elif kind=='yiigle':
        s=path.read_text(encoding='utf-8',errors='replace')
        s=re.sub(r'\\u([0-9a-fA-F]{4})',lambda m:chr(int(m.group(1),16)),s)
        return unescape(re.sub(r'<[^>]*>',' ',s))
    return path.read_text(encoding='utf-8',errors='replace')

def check_sources(raw,v):
    m=json.loads((HERE/'sources.json').read_text(encoding='utf-8'))
    by={}
    for orig in m['original_bytes']:
        p=raw/orig['file']
        assert hashlib.sha256(p.read_bytes()).hexdigest()==orig['sha256'],p.name
        txt=norm(source(p,orig['kind']))
        missed=[q for q in orig['anchors'] if norm(q) not in txt]
        assert not missed,(p.name,missed)
        by[p.name]=len(orig['anchors'])
    reg=json.loads((raw/'niag.json').read_text())
    p,e,e24,rc,os=reg['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][:5]
    aa=v['registry']
    assert reg['protocolSection']['statusModule']['lastUpdatePostDateStruct']['date']==aa['last_update']
    for tab,vals in [(p,v['pcr']['exploratory']['k']),(rc,v['trials']['NIAGARA']['radical_cystectomy'])]:
        assert [int(q['value']) for q in tab['classes'][0]['categories'][0]['measurements']]==vals
        assert [int(q['value']) for q in tab['denoms'][0]['counts']]==v['trials']['NIAGARA']['randomized']
    y=p['analyses'][0]; assert p['type']==aa['pcr_measure_type'] and y['paramType']==aa['pcr_param_name']
    assert [float(y[k]) for k in ('paramValue','ciLowerLimit','ciUpperLimit')]==v['pcr']['exploratory']['adjusted_or_ci'] and float(y['pValue'])==v['pcr']['exploratory']['p']
    y=e['analyses'][0]; assert [y['ciLowerLimit'],y['ciUpperLimit']]==aa['efs_ci_adjusted_lexical']
    assert float(y['ciPctValue'])==aa['efs_ci_confidence_percent'] and [float(q) for q in re.findall(r'0\.\d+',y['otherAnalysisDescription'])]==aa['efs_ci_unadjusted']
    oo=os['analyses'][0]; assert [float(oo['ciLowerLimit']),float(oo['ciUpperLimit'])]==aa['os_ci_adjusted'] and float(oo['ciPctValue'])==aa['os_ci_confidence_percent']
    assert [float(q['value']) for q in e24['classes'][0]['categories'][0]['measurements']]==v['trials']['NIAGARA']['efs24_pct']
    attr=json.loads((raw/'amb.json').read_text())['protocolSection']
    assert attr['identificationModule']['nctId']==v['trials']['AMBASSADOR']['registration'] and any('(observation)' in g['label'].lower() for g in attr['armsInterventionsModule']['armGroups'])
    er=E.parse(raw/'fda-summary.xml').getroot()
    fs=er.find(".//table-wrap[@id='T3']")
    row=next(x for x in fs.findall('.//tr') if 'Risk and Risk Management' in ''.join(list(x)[0].itertext()))
    assert v['fda_article']['table3_risks_body_drug'].casefold() in ''.join(list(row)[1].itertext()).casefold()
    assert v['fda_article']['table3_risks_conclusion_drug'].casefold() in ''.join(list(row)[2].itertext()).casefold()
    ema=raw/'ema.pdf'
    def page(n):
        return subprocess.check_output(['pdftotext','-layout','-f',str(n),'-l',str(n),str(ema),'-'],text=True)
    p82=page(82); p158=page(158)
    assert len(re.findall(r'D\+C\+G\s+vs\.\s+D\+G',p82))==3
    assert re.search(r'Odds ratio\s+HR 1\.49',p82) and re.search(r'246 \(46\.4%\)',p82)
    assert re.search(r'(?m)^\s*pCR\s+Pathological[^\n]*37\.3%\s+27\.5%\s+HR 1\.49',p158)
    assert re.search(r'(?m)^\s*EFS\s+Event free[^\n]*35\.1%\s+46\.6%',p158)
    pp85,p86=page(85),page(86)
    assert norm('72.3% (383/533)') in norm(pp85)
    assert norm('88.2% versus 84.2%') in norm(p86)
    ne=raw/'niag-meeks-2.pdf'
    for page_number, strings in [(6,['180/533','137/530','199/533','146/530','P=0.004']), (7,['469 (88.0%)','441 (83.2%)','424 of 470','399 of 446','72.3% of the patients who received at least one'])]:
        pag=norm(subprocess.check_output(['pdftotext','-layout','-f',str(page_number),'-l',str(page_number),str(ne),'-'],text=True))
        assert all(norm(w) in pag for w in strings)
    return {'nejm_fig1_and_surgery_pdf':True,'source_count':len(by),'text_anchors':sum(by.values()),'source_anchor_counts':by,'ema_page_82_comparator_occurrences':3,'registry_structured_groups_and_cis':True,'fda_table3_cell_target':True}

def odds(k,n):
    return k/(n-k)
def mul(a,b):
    return [round(x-y,7) for x,y in zip(a,b)]
def rec(v):
    info=v['trials']['NIAGARA']; a=v['trials']['AMBASSADOR']; dom=v['domestic']; ee=v['ema']; rr=v['registry']
    rows={}
    for k in ['formal','exploratory']:
        p=v['pcr'][k]
        rates=[100*i/n for i,n in zip(p['k'],p['n'])]
        assert [disp(x) for x in rates]==p['percent']
        rows[k]={'rate_percent':rates,'difference_in_percentage_points':rates[0]-rates[1],'raw_odds_ratio':odds(p['k'][0],p['n'][0])/odds(p['k'][1],p['n'][1]),'raw_risk_ratio':rates[0]/rates[1]}
    inc=mul(v['pcr']['exploratory']['k'],v['pcr']['formal']['k'])
    assert sum(inc)==v['pcr']['pcr_cases_added']==28
    assert v['pcr']['formal']['p']>v['pcr']['formal']['alpha'] and v['pcr']['exploratory']['p']<v['pcr']['formal']['alpha']
    d=dom['caca_2024_vol_online_2025_07_25']
    pre=dom['earlier_public_version_2025_01_31']
    sl=['dfs_months','dfs_hr_ci_p','pcr_percent','os_hr_ci']
    assert all(d[k]==pre[k] for k in sl)
    assert d['dfs_months']==a['published_dfs_months'] and d['dfs_hr_ci_p']==a['published_dfs_hr_ci_p']
    assert d['os_hr_ci'][::2]==a['os_hr_ci'][::2]
    h,L,U=d['os_hr_ci']
    implied=[((h-.005)**2)/(U+.005),((h+.005)**2)/(U-.005)]
    assert implied[0]>L+.005 and implied[0]<a['os_hr_ci'][1]<implied[1]
    bad_pcr_count_candidates=[i for i in range(info['randomized'][1]+1) if disp(100*i/info['randomized'][1])==d['pcr_percent'][1]]
    pcr_ema_form=v['pcr']['formal']['adjusted_or_ci']; pcr_ema_exp=v['pcr']['exploratory']['adjusted_or_ci']
    assert ee['table97_page158_pcr_percent']==v['pcr']['exploratory']['percent']
    assert ee['table97_page158_pcr_ci']==pcr_ema_form and pcr_ema_form!=pcr_ema_exp
    cfs=[100*k/n for k,n in zip(info['primary_efs_events'],info['randomized'])]
    assert disp(cfs[1])==ee['page82_efs_control_percent'] and disp(cfs[1])!=ee['table97_page158_efs_control_percent']
    x,y=rr['efs_ci_unadjusted']
    z=NormalDist().inv_cdf(.975)
    zp=NormalDist().inv_cdf((1+rr['efs_ci_confidence_percent']/100)/2)
    logse=(math.log(y)-math.log(x))/(2*z)
    mid=(math.log(x)+math.log(y))/2
    predicted=[math.exp(mid-zp*logse),math.exp(mid+zp*logse)]
    assert abs(predicted[1]-rr['pmda_efs_ci_adjusted'][1])<.001
    radical=[100*k/n for k,n in zip(info['radical_cystectomy'],info['randomized'])]
    cyst=[100*k/n for k,n in zip(info['primary_plus_partial_cystectomy'],info['randomized'])]
    assert [disp(q) for q in cyst]==ee['p85_86_reported_radical_cystectomy_pct']
    assert [disp(q) for q in radical]!=ee['p85_86_reported_radical_cystectomy_pct']
    a_num,a_den,a_pct=ee['p85_reported_adjuvant_started']
    assert a_num==info['adjuvant_started'] and a_den==info['randomized'][0]
    phase=[100*a_num/a_den,100*a_num/info['durvalumab_as_treated']]
    assert disp(phase[0])!=a_pct and disp(phase[1])==a_pct
    assert rr['pcr_reported_counts']==v['pcr']['exploratory']['k']
    return {
      'randomized_totals':{t:sum(q['randomized']) for t,q in v['trials'].items()},
      'caca_against_ambassador_exact_rows':sl[:2],
      'caca_OS_under_print_rounding_implied_lower_ci_if_log_symmetric':implied,
      'caca_27_4_denominator_530_candidates':bad_pcr_count_candidates,
      'pcr_reconstructed':rows,
      'pcr_reincluded_cases_and_increment_by_arm':{'eligible_review_records':v['pcr']['assessable_cases_returned'],'total_responders':sum(inc),'responders_by_arm':inc},
      'same_threshold_formal_p_div_alpha':v['pcr']['formal']['p']/v['pcr']['formal']['alpha'],
      'niagara_efs_fractions_pct':cfs,
      'niagara_radical_cystectomy_pct':radical,
      'niagara_radical_or_partial_cystectomy_pct':cyst,
      'niagara_adjuvant_started_itt_and_as_treated_percent':phase,
      'niagara_os_events_fraction_pct':[100*k/n for k,n in zip(info['os_events'],info['randomized'])],
      'niagara_os_testing_p_less_than_allocated_alpha':info['os_hr_ci_p'][3]<info['os_test_alpha'],
      'registry_efs_adjusted_ci_reconstructed_approx_from_ordinary_ci':predicted,
      'ema_pcr_cross_lock':{'printed_points_version':'exploratory','printed_interval_version':'formal','printed_measure_name':ee['table97_page158_pcr_measure_name']}
    }

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--raw-dir',type=Path);args=p.parse_args()
    vals=json.loads((HERE/'source-values.json').read_text(encoding='utf-8'))
    out=rec(vals)
    if args.raw_dir:out['raw_checks']=check_sources(args.raw_dir,vals)
    print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
