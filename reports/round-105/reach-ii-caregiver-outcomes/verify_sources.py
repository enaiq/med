#!/usr/bin/env python3
"""Verify public aggregate fields from captured source text and the publisher supplement."""
import argparse
import hashlib
import json
import re
from pathlib import Path
from xml.etree import ElementTree as E
from zipfile import ZipFile

base=Path(__file__).resolve().parent
p=argparse.ArgumentParser(description=__doc__)
mode=p.add_mutually_exclusive_group(required=True)
mode.add_argument('--cache-dir',type=Path,
                  help='Public source text files and publisher DOCX; see sources.json for origins and filenames.')
mode.add_argument('--supplement',type=Path,help='Check only the Meng eTable 2 publisher DOCX.')
x=p.parse_args()
meta=json.loads((base/'sources.json').read_text())
b=json.loads((base/'inputs.json').read_text())['belle']

def norm(s):
    s=str(s).replace('\\','').replace('−','-').replace('–','-').replace('—','-').replace('⫽','=')
    return re.sub(r'\s+',' ',s).strip()

def text_sheet(path):
    n={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    with ZipFile(path) as z:
        doc=E.fromstring(z.read('word/document.xml'))
    b0=doc.find('w:body',n)
    get=lambda el:''.join(k.text or '' for k in el.findall('.//w:t',n)).strip()
    for table in b0.findall('w:tbl',n):
        rows=[[get(el) for el in tr.findall('w:tc',n)] for tr in table.findall('w:tr',n)]
        if rows and rows[0] and 'Outcomes: Instrument' in rows[0]:
            return rows
    raise ValueError('eTable 2 header missing')

rows=[]
for s in meta['sources']:
    id=s['id']
    if 'prepared_file' not in s or (x.supplement and id!='meng_supplement'):
        continue
    f=x.supplement if x.supplement else x.cache_dir/s['prepared_file']
    h=hashlib.sha256(f.read_bytes()).hexdigest()
    checks=[]
    if id=='meng_supplement':
        target=text_sheet(f)
        expected={'Belle':('N=642','CR behavior problems: RMBPC'),
                  'Berwig':('N=92','CR behavior problems, CG reaction: RMBPC'),
                  'Czaja':('N=93','CG reaction: RMBPC')}
        for name,(n0,o) in expected.items():
            line=next(row for row in target if row and row[0].startswith(name))
            assert line[1].startswith(n0) and line[8]==o,(name,line)
            checks.append(name+' eTable 2: '+o)
    else:
        text=norm(f.read_text())
        def has(pattern,label):
            assert re.search(pattern,text,re.I),(id,pattern)
            checks.append(label)
        if id=='belle':
            has(r'2\.0 more in white or Caucasian','prose white 2.0')
            has(r'0\.2 SD among white','discussion white 0.2 SD')
            has(r'Thirty-two of 82 participants.*?0 of 86 participants','prose Hispanic depression 32 and 0')
            has(r'Depression\s*\|43\s*\(52\.4\).*?11\s*\(13\.4\).*?24\s*\(27\.9\).*?24\s*\(27\.9\)','Table 3 counts')
            has(r'Care recipient randomization.*?319\s*\|323','Table 4 randomized group denominators')
            has(r'0\.0167','power-calculation alpha')
        elif id=='belle_appendix':
            has(r'White Control.*?0\.185 0\.037.*?0\.167 0\.032','White domain and common-effect P values')
            for v in [r'0\.1\s*\(3\.2\)',r'-1\.5\s*\(2\.8\)',r'-0\.1\s*\(2\.8\)',
                      r'-0\.6\s*\(2\.9\)',r'-0\.1\s*\(3\.0\)',r'0\.3\s*\(3\.1\)']:
                has(v,'printed change mean (SD) '+v.replace('\\s*',' ').replace('\\',''))
        elif id=='meng':
            has(r'Belle et al\., 2006\s*;\s*Berwig et al\., 2017\s*;\s*Czaja et al\., 2013','Results-relevant citations')
            has(r'SMD = -\s*0\.30','patient symptom immediate estimate')
            has(r'SMD = -\s*0\.37','caregiver reaction immediate estimate')
        elif id=='china_journal':
            has(r'\[32\]\s*\| Cho','Chinese journal Cho reference')
            has(r'\[37\]\s*\| Cheung','Chinese journal Cheung reference')
        elif id=='hong_kong':
            has(r'243个案例.*?201例','translation baseline and follow-up')
            has(r'(two-hundred and one|201).*?dementia family','primary abstract completers')
            has(r'(456|fifty-six).*?(374|seventy-four)','PAC eligibility and analyzed count')
        elif id=='who_332':
            has(r'量身定制的REACH.*?332','WHO text citation')
            has(r'332.*?The Coping with Caregiving.*?2010','WHO bibliography source identity')
    rows.append({'id':id,'sha256':h,
                 'same_capture_or_origin':h==s.get('capture_sha256',s.get('origin_sha256')),
                 'verification_layer':'publisher_docx_bytes' if id=='meng_supplement' else 'source_text_capture',
                 'checks':checks})
print(json.dumps({'verified':rows,'public_source_locators':True},ensure_ascii=False,indent=2))
