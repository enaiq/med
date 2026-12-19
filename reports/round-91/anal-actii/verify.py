#!/usr/bin/env python3
"""Reconstruct ACT II public aggregate counts and verify the fixed primary-source snapshots."""
import argparse
import hashlib
import json
import math
import re
import subprocess
import unicodedata
from html import unescape
from pathlib import Path
from statistics import NormalDist
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
Z = NormalDist().inv_cdf(.975)

def display(n, digits=0):
    return math.floor(n*10**digits+.5)/10**digits

def pearson(x,a,y,b):
    p=(x+y)/(a+b)
    return math.erfc(abs(x/a-y/b)/math.sqrt(2*p*(1-p)*(1/a+1/b)))

def binom_cdf(k,n,p):
    if p==0: return 1.0
    if p==1: return float(k>=n)
    lp,lq=math.log(p),math.log1p(-p)
    return math.fsum(math.exp(math.lgamma(n+1)-math.lgamma(j+1)-math.lgamma(n-j+1)+j*lp+(n-j)*lq) for j in range(k+1))

def bisect_cdf(k,n,target):
    lo,hi=0.,1.
    for _ in range(46):
        mid=(lo+hi)/2
        if binom_cdf(k,n,mid)>target: lo=mid
        else: hi=mid
    return (lo+hi)/2

def intervals(k,n):
    p=k/n
    e=Z*math.sqrt(p*(1-p)/n)
    c=(p+Z*Z/(2*n))/(1+Z*Z/n)
    d=Z*math.sqrt(p*(1-p)/n+Z*Z/(4*n*n))/(1+Z*Z/n)
    return {
        'Wald':[100*(p-e),100*(p+e)],
        'Wilson':[100*(c-d),100*(c+d)],
        'Clopper_Pearson':[100*bisect_cdf(k-1,n,.975),100*bisect_cdf(k,n,.025)]
    }

def norm(s):
    s=unicodedata.normalize('NFKC',s)
    s=re.sub(r'\b[cf]lig\b','',s)
    s=s.translate(str.maketrans({'·':'.','–':'-','−':'-','—':'-','‑':'-','Ⅱ':'II','\u00ad':'','\u200b':''}))
    return ' '.join(s.split())

def flat(s):
    return re.sub(r'\s+', '', norm(s)).lower()

def xmltext(root):
    return ' '.join(''.join(x.itertext()) for x in root.iter() if x.tag in ('p','AbstractText','article-title','ArticleTitle','td','th','article-id','ArticleId','ELocationID','RefSource','Source','Citation','ref-list','title','lpage','fpage','Volume'))

def readsource(p,mode):
    if mode=='pdf':
        return subprocess.check_output(['pdftotext','-layout',str(p),'-'],text=True)
    if mode=='xml':
        return xmltext(ET.parse(p).getroot())
    r=p.read_text(encoding='utf-8',errors='replace')
    if mode=='html':
        r=re.sub(r'<(script|style)\b[^>]*>.*?</\1>',' ',r,flags=re.S|re.I)
        return unescape(re.sub(r'<[^>]*>', ' ',r))
    return r

def table_rows(r,tid):
    table=r.find(f".//table-wrap[@id='{tid}']")
    return [[norm(''.join(td.itertext())) for td in tr] for tr in table.findall('.//tr')]

def raw_checks(path,v):
    m=json.loads((HERE/'sources.json').read_text(encoding='utf-8'))
    passed={}
    for f in m['original_bytes']:
        p=path/f['file']
        assert hashlib.sha256(p.read_bytes()).hexdigest()==f['sha256'],p.name
        content=flat(readsource(p,f['kind']))
        missed=[q for q in f['anchors'] if flat(q) not in content]
        assert not missed,(p.name,missed)
        passed[p.name]=len(f['anchors'])
    a=ET.parse(path/'act17.xml').getroot()
    t1=table_rows(a,'tbl1')
    assert [int(re.search(r'n=(\d+)', t1[0][i]).group(1)) for i in (1,2,3,5,6)]==v['table_1']['n']
    for i,row in enumerate(t1[1:]):
        for j,c in enumerate((1,2,3,5,6)):
            found=list(map(int,re.findall(r'\d+',row[c])))
            expected=[v['table_1']['responders'][i][j],v['table_1']['point_percent'][i][j],*v['table_1']['interval_percent'][i][j]]
            assert found==expected,(i,j,found,expected)
        assert [float(re.search(r'=([\d.]+)',row[c]).group(1)) for c in (4,7)]==v['table_1']['pearson_p'][i]
    for t,tid in [('table_2','tbl2'),('table_3','tbl3')]:
        assert [[int(re.search(r'\d+',s).group()) for s in row[1:]] for row in table_rows(a,tid)[1:]]==v[t]
    b=ET.parse(path/'acti.xml').getroot()
    assert [list(map(float,r[1:])) for r in table_rows(b,'tbla1') if r[0]=='12 years'][:2]==[v['act_i']['locoregional_relapse'][:2],v['act_i']['rfs'][:2]]
    supp=subprocess.check_output(['pdftotext','-layout','-f','2','-l','3',str(path/'act17-supp.pdf'),'-'],text=True)
    pages=[x for x in supp.split(chr(12)) if x.strip()]
    assert len(pages)==2
    for page,(k,ww) in zip(pages,v['supplement_baseline_nodal'].items()):
        groups=re.search(r'Nodal status\s+(.*?)\nGFR',page,re.S).group(1).splitlines()
        assert [int(x) for x in re.findall(r'N=(\d+)',page)][:4]==ww['n']
        assert [[int(re.match(r'\d+', x).group()) for x in re.split(r' {2,}',row.strip())[1:]] for row in groups[:4]]==[ww['negative'],ww['positive'],[w[0] for w in ww['nx']],ww['not_reported']]
        assert [int(x) for x in re.findall(r'\((\d+)\)',groups[2])]==[w[1] for w in ww['nx']]
    return {'supplement_nx_numeric_fields':48,'source_count':len(passed),'text_anchors':sum(passed.values()),'source_anchor_counts':passed,'table_1_numeric_fields':3*5*4+6,'table_2_3_numeric_fields':3*3+3*4,'reactualized_act_i_12yr_endpoints':4}

def reconstruct(v):
    t=v['table_1']; n=t['n']
    intervals_all=[]
    pearson_all=[]
    for i,row in enumerate(t['responders']):
        assert row[1]+row[2]==row[0]
        assert [display(100*k/m) for k,m in zip(row,n)]==t['point_percent'][i]
        pp=[pearson(row[1],n[1],row[2],n[2]),pearson(row[3],n[3],row[4],n[4])]
        assert [display(x,2) for x in pp]==t['pearson_p'][i]
        pearson_all.append(pp)
        intervals_all.append([intervals(k,m) for k,m in zip(row,n)])
    assert [sum(row) for row in v['table_2']]==[691]*3
    assert [sum(row) for row in v['table_3']]==[940]*3
    d=[k for k in range(n[0]-v['table_2'][1][2],n[0]+1) if display(100*556/k)==81]
    any_upper=[max(x[1] for x in intervals(556,m).values()) for m in range(n[0]-29,n[0]+1)]
    upper_81=max(max(x[1] for x in intervals(556,m).values()) for m in d)
    assert max(any_upper)<87.5 and upper_81<87.5
    assert all(display(x[1])<88 for x in intervals_all[1][0].values())
    assert v['act_i']['nci'][3]>v['act_i']['nci'][4]
    assert v['act_i']['nci'][:3]==v['act_i']['rfs'][:3]
    assert v['act_ii_pfs']['chemo_original_hr_ci_p'][:3]==v['act_ii_pfs']['chemo_nci_hr_ci_p'][:3]
    assert v['rtog_98_11']['nci_5y_os'][2]==v['rtog_98_11']['original_5y_colostomy_failure'][2]
    assert [100-x for x in v['rtog_98_11']['original_2008_cumulative_colostomy'][:2]]==v['rtog_98_11']['nci_2008_colostomy_free_survival'][:2]
    all_n,miss,save,sub,notrand,maint=v['sample_flow']
    assert all_n-miss-save==sub and sub-notrand==maint
    late,early,late_noprog=v['delayed_response']
    nod=v['supplement_baseline_nodal']
    assert nod['included']['nx']==nod['excluded']['nx']
    nodal={}
    for name,x in nod.items():
        other=[sum(z) for z in zip(x['negative'],x['positive'],x['not_reported'])]
        printed=[o+y[0] for o,y in zip(other,x['nx'])]
        nodal[name]={'n':x['n'],'sum_with_printed_NX':printed,'sum_without_printed_NX':other,'NX_percent_using_own_denominator':[100*y[0]/nn for y,nn in zip(x['nx'],x['n'])]}
    assert nodal['included']['sum_with_printed_NX']==nod['included']['n']
    assert nodal['excluded']['sum_without_printed_NX']==nod['excluded']['n']
    w=v['response_week26_2017_comparison']
    assert [a[0]-b[0] for a,b in zip(w['main_table'],w['primary_and_nodal_results'])]==v['supplement_week26_nx_interpolation']
    return {
        'supplement_baseline_nodal_reconstruction':nodal,
        'assessment_weeks_from_start':v['weeks'],
        'day_clock_start_end_offset_in_weeks':{str(x):x/7 for x in sorted(set(v['crt_days']))},
        'per_fraction_fig1_vs_methods_implied_gy':{k:50.4/m for k,m in v['fractions_at_50_4_gy'].items()},
        'table1_point_percent':[[(100*k/m) for k,m in zip(r,n)] for r in t['responders']],
        'table1_pearson_p':pearson_all,
        'table1_ci_by_three_methods_percent':intervals_all,
        'week18_81_percent_denominator_candidates_removing_at_most_29':d,
        'week18_max_95ci_upper_with_any_of_29_unknowns_removed_percent':max(any_upper),
        'week18_max_95ci_upper_conditioned_on_displaying_81_percent':upper_81,
        'week26_paper_counts_by_separate_endpoint':{k:{'k':sum(a for a,b in rows),'n':sum(b for a,b in rows)} for k,rows in v['response_week26_2017_comparison'].items()},
        'week26_published_counts_other_cohorts':{'2013_primary_only_eligible':{'k':777,'n':863},'2017_all_entrants':{'k':730,'n':940}},
        'late_cCR_of_early_nonresponders_percent':100*late/early,
        'disease_free_among_late_responders_percent':100*late_noprog/late,
        'act_i_wrong_to_primary':v['act_i'],
        'act_ii_wrong_to_primary':v['act_ii_pfs'],
        'rtog_wrong_to_primary':v['rtog_98_11']
    }

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--raw-dir',type=Path)
    args=ap.parse_args()
    values=json.loads((HERE/'source-values.json').read_text(encoding='utf-8'))
    out=reconstruct(values)
    if args.raw_dir: out['raw_checks']=raw_checks(args.raw_dir,values)
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
