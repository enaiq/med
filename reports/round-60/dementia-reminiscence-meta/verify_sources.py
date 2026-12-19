#!/usr/bin/env python3
"""Check the official original materials already placed in --source-dir."""
import argparse
import hashlib
import html
import json
from pathlib import Path
import re
import subprocess
import tempfile
import unicodedata
import xml.etree.ElementTree as ET

here=Path(__file__).resolve().parent
sources=json.loads((here/'sources.json').read_text(encoding='utf-8'))
parser=argparse.ArgumentParser()
parser.add_argument('--source-dir',required=True,type=Path)
base=parser.parse_args().source_dir


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def compact(s):
    return re.sub(r'\s+','',unicodedata.normalize('NFKC',s))


def flat(n):
    return ' '.join(unicodedata.normalize('NFKC',' '.join(n.itertext())).split())


def pdfpage(f,i):
    return subprocess.check_output(['pdftotext','-f',str(i),'-l',str(i),'-layout',str(base/f),'-']).decode('utf-8')


def xmlfile(name):
    return ET.parse(base/name)


def webpage(name):
    return compact(html.unescape((base/name).read_text(encoding='utf-8-sig')))


out={}
out['snapshots']={}
for d in sources['documents']:
    if d['local'] is None:
        continue
    name=d['local']
    match=sha(base/name)==d['sha256']
    if not d['dynamic']:
        assert match,name
    out['snapshots'][name]=match

with tempfile.TemporaryDirectory() as td:
    td=Path(td)
    subprocess.run(['pdfimages','-png',str(base/'jilin.pdf'),str(td/'jilin-plot')],check=True)
    for f, digest in sources['figure_sha256'].items():
        assert sha(td/f)==digest,f
    out['jilin_pdf_embedded_keys']=list(sources['figure_sha256'])

jilin=webpage('jilin.html')
abstract=[
    'MD=4.48,95%CI(4.16,4.49),P=0.03',
    'MD=6.78,95%CI(5.11,8.45),P<0.003',
    'MD=-2.55,95%CI(-3.12,-1.99),P=0.43',
]
jilin=jilin.replace('−','-').replace('–','-')
assert '10.13845/j.cnki.issn1673-2995.2023.03.015' in jilin
for needle in abstract:
    assert needle in jilin,needle
out['jilin_abstract']=abstract

consensus_cite=compact(pdfpage('consensus2025.pdf',10))
for needle in ('共识意见13','怀旧疗法','及情绪,提高生活质量[93]','[94]','[95]'):
    assert needle in consensus_cite,needle
guiderefs=compact(pdfpage('consensus2025.pdf',16))
for needle in ('[93]Pérez-Sáez','[94]Saragih','[95]Hui'):
    assert needle in guiderefs,needle
out['consensus_13_cite_links']={'93':'Pérez-Sáez', '94':'Saragih','95':'Hui'}

down=webpage('downstream-cn.html')
assert '团体怀旧疗法改善其内隐症状[47,59]' in down
assert '10.13845/j.cnki.issn1673-2995.2023.03.015' in down
zhang=webpage('zhang.html')
assert '国内怀旧疗法对老年痴呆患者影响的Meta分析' in zhang and '各30例' in zhang
out['downstream']='Mathematical Medicine body [47,59] and bibliography; contemporary medicine trial abstract and bibliography'

p={art.findtext('.//PMID'):flat(art) for art in xmlfile('abstract-trials.xml').findall('.//PubmedArticle')}
x=p['33467972']
assert 'Non-protocolized analysis' in x and 'sample of 148 people' in x and '23 Portuguese' in x
assert len(re.findall(r'F\s*\(1,128\)\s*=\s*0\.181,\s*p\s*=\s*\.671',x))==2
assert all(term in p['33176394'] for term in ('251 people','mean difference 1.78','p = .130','p = .062'))
assert all(term in p['35348260'] for term in ('29 studies','3102 participants','quasi-experimental studies'))
out['cited_trial_abstracts']=['33467972 repeated F,p / post hoc 148', '33176394 251 / five clinical outcomes', '35348260 review type + design']

ht1=pdfpage('hta.pdf',101)
ht2=pdfpage('hta.pdf',49)
for needle in [r'Allocation\s+1,\s*4\.2\s+0\.48\s+0\.53',r'Allocation\s+1,\s*4\.2\s+1\.13\s+0\.35']:
    assert re.search(needle,ht1),needle
assert re.search(r'GHQ anxiety\s+Complete case\s+1,\s*4\.2\s+8\.28\s+0\.04',ht2)
assert 'ISRCTN42430123' in pdfpage('protocol.pdf',2)
p=xmlfile('plos.xml')
for tid,outcome,missing,diff,pval in [
    ('t003','QoL-AD (self)','46','0.07','0.53'),
    ('t004','GHQ28 (log transform)','31','0.09','0.35'),
]:
    tab=p.find(f".//table-wrap[@id='pone.0152843.{tid}']")
    data=[[flat(c) for c in row.findall('td')] for row in tab.findall('.//tr')]
    row=next(row for row in data if row and row[0]==outcome and row[1]=='Complete case')
    assert [row[i] for i in (2,5,7)]==[missing,diff,pval],row
out['remcare']='trial ID; NIHR Table 18, 57 and 58; PLOS complete-case endpoint data'
hui = next(item for item in sources['documents'] if item.get('local')=='hui.pdf')
h = pdfpage('hui.pdf',hui['page'])
assert 'The only RT study included in this review enhanced the QoL' in h
assert re.search(r"p < 0\.01.*?\(N = 135\)",h,re.DOTALL)
out['hui_review']=f"publisher PDF verified, p.{hui['page']}, section 3.5.4 (one standalone RT study, n=135, P<.01)"
print(json.dumps(out,ensure_ascii=False,indent=2))
