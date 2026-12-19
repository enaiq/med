#!/usr/bin/env python3
"""Verify downloads and key source anchors. Uses Python standard library and pdftotext."""
import argparse,hashlib,json,re,subprocess
from pathlib import Path

here=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument("--cache",type=Path,default=here.parent/'raw')
raw=p.parse_args().cache
manifest=json.loads((here/'sources.json').read_text())['cached']
a=json.loads((here/'inputs.json').read_text())
h={}
for x in manifest:
    b=(raw/x['file']).read_bytes()
    digest=hashlib.sha256(b).hexdigest()
    assert digest==x['sha256'] and len(b)==x['bytes'],x['file']
    h[x['file']]=digest

def pdf(f,a,b=None,method='-layout'):
    return subprocess.check_output(['pdftotext','-f',str(a),'-l',str(b or a),method,str(raw/f),'-']).decode()

def compact(s):
    return ''.join(s.split())

def cleanup(s):
    return ' '.join(s.replace('‐','-').replace('‑','-').replace('−','-').replace('ﬁ','fi').split())

def must(s,strings):
    for t in strings:assert t in s,(t,s[:440])

def passages(f):
    return json.loads((raw/f).read_text())[0]['documents'][0]['passages']

def biotext(f):
    return cleanup(' '.join(q.get('text','') for q in passages(f)))

def reread(page,begin,end,n):
    section=pdf('li2016.pdf',page).split(begin,1)[1].split(end,1)[0]
    data={}
    for line in section.splitlines():
        matches=list(re.finditer(r'(\d+\.\d+)±(\d+\.\d+)',line))
        if len(matches)!=n:continue
        k=line[:matches[0].start()].strip().replace('Appetite/Eating','Appetite/eating')
        data[k]=[list(z.groups()) for z in matches]
    return data

must(compact(pdf('china2026.pdf',16,method='-raw')),['推荐意见10','美金刚对语言功能有改善作用'])
must(compact(pdf('china2026.pdf',17,method='-raw')),['美金刚用于改善语言功能'])
must(compact(pdf('china2026.pdf',27)),['1533317513507375','2016.3284'])
must((raw/'china2026-toc.html').read_text(),['中华老年医学杂志：2026年第45卷第09期'])
must(compact(pdf('china2026.pdf',1,method='-raw')),['2026.09.002'])
must(cleanup(pdf('li2016.pdf',2,3)),['Aphasia','NPI Questionnaire','22 (21b)','42 (41b)'])
assert reread(4,'Table III.','Data are presented',2)==a['li_table_III_mean_SE']
assert reread(5,'Table IV.','Data are presented',4)==a['li_table_IV_mean_label_SD']
must(cleanup(pdf('li2016.pdf',4)),['0.403','0.392','18.10±1.080','16.43±1.03','12.02±1.030','10.33±1.08','30.79±1.680','35.07±1.96'])
must(cleanup(pdf('li2016.pdf',5)),['Moderate-to-severe (n=20)','Improved 5 12','No change 3 4','Worsened 12 4','7.131','0.028'])
must(cleanup(pdf('li2016.pdf',7,method='-raw')),['Reliability and validity of the Chinese version of the neuropsy-', 'chiatric inventory in mainland China'])
must(cleanup(pdf('lebert-rg.pdf',2,3)),['26 of the 31 patients completed the two treatment','Eighteen patients had a lower total NPI score',
    '55.9 48.4 34.6','55.7 30.4 39.1','Five patients withdrew from the study'])
must(cleanup(pdf('lebert-rg.pdf',4)),['Hills and Armitage','0.61 0.002'])
must((raw/'nardell-rg.html').read_text(),['10.1177/1533317513507375'])
must(cleanup(pdf('npiqformalt.pdf',3)),['3 = Severe'])
must(biotext('boxer2013.json'),['Boston Naming Test 2.2 0.7, 3.6 0.004','worse neuropsychological performance'])
must(biotext('johnson2010-bioc.json'),['18 PPA subjects','Nine subjects completed the entire trial','-2.13','-6.42'])
must(biotext('tsai2014bioc.json'),['Memantine in patients with frontotemporal lobar degeneration: a multicenter','both failed to demonstrate significant benefits on the NPI'])
must((raw/'neyland2023.html').read_text(),['023-01380-6','Memantine in patients with frontotemporal lobar degeneration'])
n=json.loads((raw/'nctboxer.json').read_text())['protocolSection']
assert n['identificationModule']['nctId']=='NCT00545974'
print(json.dumps({
   'cached_sha256':h,
   'key_checks':['Official 2026 issue and PDF recommendation and refs 167–172',
       'Li PDF NPI two aggregate tables re-read across all 13 rows, each with both times',
       'Li PDF ADL, counts, scale bibliography, Table V',
       'Lebert PDF sequence table body and all withdrawals',
       'Clinically authoritative NPI-Q item maximum',
       'Boxer and Johnson original secondary language values and Boxer registry'],
   'interactive_only':['Nardell original article results and summary/Table 2 cross-check',
      'Wang original validation article title and Kaufer scale range'],
   'Boxer_registry_n':n['designModule']['enrollmentInfo']['count']},indent=2,ensure_ascii=False))
