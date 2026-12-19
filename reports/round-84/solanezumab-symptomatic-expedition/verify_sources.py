#!/usr/bin/env python3
"""核对当前的公开登记字段；原刊早发表截图通过像素版面人工复读。"""
import argparse
import hashlib
from html import unescape
import json
from pathlib import Path
import re
import shutil
import subprocess
import urllib.request

p=argparse.ArgumentParser()
p.add_argument('--cache',type=Path)
args=p.parse_args()
meta=json.loads(Path(__file__).with_name('sources.json').read_text(encoding='utf-8'))
out={'retrieved_utc':meta['retrieved_utc'],'files':{},'checks':{}}
files={}
for m in meta['captured']:
    name=m['file']
    if args.cache:
        b=(args.cache/name).read_bytes()
    else:
        req=urllib.request.Request(m['url'],headers={'User-Agent':'Mozilla/5.0'})
        with urllib.request.urlopen(req,timeout=35) as f:b=f.read()
    h=hashlib.sha256(b).hexdigest()
    out['files'][name]={'bytes':len(b),'sha256':h,'reference_hash_match':h==m['sha256']}
    if args.cache:assert h==m['sha256'],name
    files[name]=b

def plain(name):
    s=files[name].decode(errors='replace')
    s=re.sub(r'<(?:script|style)\b[^>]*>.*?</(?:script|style)>',' ',s,flags=re.S|re.I)
    return ' '.join(unescape(re.sub(r'<[^>]+>',' ',s)).split())

def tokens(name,*seq):
    t=plain(name)
    for s in seq:assert s in t,(name,s)
    out['checks'][name]='字段匹配'

def trial(n):
    d=json.loads(files[n+'.json'])
    i=d['protocolSection']['identificationModule']
    assert i['nctId']==n
    return d,i

def protocol_id(info):return info['secondaryIdInfos'][0]['id']

def counts(o):return [int(z['value']) for z in o['denoms'][0]['counts']]
def registered_primary(d):
    return [o for o in d['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'] if o['type']=='PRIMARY'][0]
def flow(d,period,milestone):
    p=d['resultsSection']['participantFlowModule']['periods'][period]
    return [int(a['numSubjects']) for m in p['milestones'] if m['type']==milestone for a in m['achievements']]

e1,i1=trial('NCT00905372'); e2,i2=trial('NCT00904683'); e3,i3=trial('NCT01900665')
ext,iext=trial('NCT01127633');pro,ipro=trial('NCT02760602')
assert i1['acronym']=='EXPEDITION' and i2['acronym']=='EXPEDITION2'
assert e2['protocolSection']['designModule']['enrollmentInfo']=={'count':1040,'type':'ACTUAL'}
assert '14-Item Scale' in e2['protocolSection']['outcomesModule']['primaryOutcomes'][0]['measure']
assert protocol_id(iext)=='H8A-MC-LZAO' and protocol_id(i3)=='H8A-MC-LZAX'
assert protocol_id(i3) in ext['protocolSection']['statusModule']['whyStopped']
assert protocol_id(iext) not in ext['protocolSection']['statusModule']['whyStopped']
o=registered_primary(ext)
assert counts(o)==[723,734] and [int(m['value']) for m in o['classes'][0]['categories'][0]['measurements']]==[308,299]
assert [int(m['value']) for m in o['classes'][1]['categories'][0]['measurements']]==[485,514]
assert flow(ext,0,'COMPLETED')==[70,61]
out['checks']['EXT: stop reason and event denominators']=[protocol_id(iext),protocol_id(i3),counts(o)]
o=registered_primary(e3)
a=o['analyses'][0]
assert [a[k] for k in ('paramValue','ciLowerLimit','ciUpperLimit','pValue')]==['-0.80','-1.73','0.14','0.095']
assert counts(o)==[1053,1067] and flow(e3,0,'STARTED')==[1057,1072]
assert flow(e3,0,'Received at Least 1 Dose of Study Drug')==[1054,1067]
assert flow(e3,0,'COMPLETED')==[914,908] and flow(e3,1,'STARTED')==[881,859] and flow(e3,1,'COMPLETED')==[0,0]
out['checks']['E3: primary and flow']='字段匹配'
o=registered_primary(pro)
assert counts(o)==[0,0] and flow(pro,0,'STARTED')==[13,13] and flow(pro,0,'COMPLETED')==[0,0]
out['checks']['PRO: primary and flow']='字段匹配'
tokens('neuro2022.html','EXPEDITION EXT','terminated as it did not meet the primary endpoint','ExpeditionPRO')
tokens('medsci.html','表3.EXPEDITION 2研究结果','10.1056/NEJMoa1312889','2014-02-08')
assert b'20140208154532901.jpg' in files['medsci.html']
tokens('med2016.html','中度AD亚组中有34%','18%行为能力下降')
tokens('doody-nlm.xml','-2.5 to 0.3; P=0.06','-1.3 points','1012 and 1040')
tokens('siemers.xml','mild AD population','n = 659','n = 663')
tokens('eu-exp2.html','LZAN Synopsis')
tokens('eu-ext.html','Was the trial ended prematurely? No','SAE 308 299 Other AE 485 514')
tokens('eu-pro.html','Zero participants were analyzed due to trial termination','0 [2] 0 [3]')
for fn in ('med-table2.jpg','med-table3.jpg','med-table4.jpg'):
    assert files[fn].startswith(b'\xff\xd8'),fn
for fn in ('doody-iss.pdf','eu-exp2-lzan.pdf','honig-ctad.pdf'):
    assert files[fn].startswith(b'%PDF'),fn
if shutil.which('pdftotext'):
    pd=lambda fn:' '.join(subprocess.run(['pdftotext','-layout','-','-'],input=files[fn],capture_output=True,check=True).stdout.decode().split())
    t=pd('eu-exp2-lzan.pdf')
    assert 'primary endpoint' in t and 'p=.120' in t and 'p=.075' in t and 'p=.060' in t
    assert '5.69' in t and '7.14' in t and '8.32' in t and '9.69' in t
    assert '7.44 ( 0.36)' in pd('honig-ctad.pdf') and '.095' in pd('honig-ctad.pdf')
    out['checks']['PDF parsed via Poppler']='LZAN 与 EXPEDITION3'
else:
    out['checks']['PDF parsed via Poppler']='请按来源清单人工复核页码'
print(json.dumps(out,ensure_ascii=False,indent=2))
