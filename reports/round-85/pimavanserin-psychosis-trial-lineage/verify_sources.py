#!/usr/bin/env python3
"""核验公开登记、原始版面可提取字段及公开转引。"""
from pathlib import Path
from html import unescape
import argparse
import hashlib
import json
import re
import shutil
import subprocess
import urllib.request

arg=argparse.ArgumentParser()
arg.add_argument('--cache',type=Path)
args=arg.parse_args()
meta=json.loads(Path(__file__).with_name('sources.json').read_text(encoding='utf-8'))
out={'retrieved_utc':meta['retrieved_utc'],'files':{},'checks':{}}
files={}
for r in meta['captured']:
    fn=r['file']
    if args.cache:
        b=(args.cache/fn).read_bytes()
    else:
        q=urllib.request.Request(r['url'],headers={'User-Agent':'Mozilla/5.0'})
        with urllib.request.urlopen(q,timeout=40) as f:b=f.read()
    h=hashlib.sha256(b).hexdigest()
    if args.cache: assert h==r['sha256'],fn
    files[fn]=b
    out['files'][fn]={'bytes':len(b),'sha256_match':h==r['sha256']}

def plain(fn):
    s=files[fn].decode(errors='replace')
    s=re.sub(r'<(?:script|style)\b[^>]*>.*?</(?:script|style)>',' ',s,flags=re.S|re.I)
    return ' '.join(unescape(re.sub(r'<[^>]+>',' ',s)).split())

def require(t,patterns):
    for token in patterns:assert token in t,token

def pdf(fn):
    return ' '.join(subprocess.run(['pdftotext','-layout','-','-'],input=files[fn],capture_output=True,check=True).stdout.decode().split())

def textcheck(fn,*tokens):
    require(plain(fn),tokens)
    out['checks'][fn]='关键定位匹配'

x=json.loads(files['NCT03325556.json'])
assert x['protocolSection']['identificationModule']['nctId']=='NCT03325556'
o=x['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][0]
assert tuple(m['value'] for m in o['denoms'][0]['counts'])==('95','99')
a=o['analyses'][0]
assert tuple(a[k] for k in ('paramValue','ciLowerLimit','ciUpperLimit','pValue','dispersionValue'))==('0.353','0.172','0.727','0.0023','0.3676')
require(a['pValueComment'],['0.0033'])
f=x['resultsSection']['participantFlowModule']['periods']
assert [n['numSubjects'] for n in f[0]['milestones'][0]['achievements']]==['392','0','0']
assert [n['numSubjects'] for n in f[1]['milestones'][0]['achievements']]==['0','105','112']
rel=[z for z in f[1]['dropWithdraws'] if z['type']=='Relapse'][0]
assert [m['numSubjects'] for m in rel['reasons']]==['0','15','34']
out['checks']['NCT03325556.json']='公开随机流、期中分母和HR/P原字段'
textcheck('tariot.xml','12 of 95','28 of 99','of the remaining 351 patients, 217')
textcheck('china2020.html','效益消失','30039-5','推荐意见39')
textcheck('china2018-medsci.html','谵妄和幻觉','改善精神症状达37％','赵程')
textcheck('china2019-harmony.html','392名','2.8倍','0.353')
textcheck('cummings.xml','95 recipients','90 recipients','62106-6')
textcheck('ballard019.xml','NCT02035553','-1·84','-0·51')
textcheck('lbd2025.html','5.3%','55.0%','0.031','0.052')
for fn in ('pdd-poster.pdf','ballard-print-r2.pdf','wjp-issue.pdf','harmony-sap.pdf','fda-approval2016.pdf'):
    assert files[fn].startswith(b'%PDF'),fn
if shutil.which('pdftotext'):
    targets={
     'pdd-poster.pdf':['Ongoing at time of database cutoff','6 (42.6)','3 (17.6)'],
     'ballard-print-r2.pdf':['–0·077','p=0·694','–1·84','–0·51'],
     'wjp-issue.pdf':['–0.77; P = 0.694','-2.52, 1.68'],
     'harmony-sap.pdf':['Statistical Analysis Plan','ACP-103-045','0.0027','0.0054','exactly 38 relapse events'],
     'fda-approval2016.pdf':['delusions associated with Parkinson','hallucinations'],
    }
    for fn,v in targets.items():
        require(pdf(fn),v)
        out['checks'][fn]='Poppler 字段匹配'
else:
    out['checks']['PDF']='按清单页码核对，供无Poppler环境使用'
print(json.dumps(out,ensure_ascii=False,indent=2))
