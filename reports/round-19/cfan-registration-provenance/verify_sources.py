"""Validate accessible primary snapshots and official evidence markers.
Usage: python verify_sources.py /path/to/snapshots [--semantic-only]
Needs Python standard library and Poppler pdftotext.
"""
import argparse, hashlib, html, json, re, subprocess
import xml.etree.ElementTree as ET
from pathlib import Path
import csv
from extract_apoe import extract

b=Path(__file__).resolve().parent
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('source_dir',type=Path)
ap.add_argument('--semantic-only',action='store_true')
a=ap.parse_args()
d=a.source_dir
m=json.loads((b/'sources.json').read_text())
for e in m['local_source_snapshots']:
    f=d/e['file']
    if not a.semantic_only: assert hashlib.sha256(f.read_bytes()).hexdigest()==e['sha256'],f.name

def norm(s):
    return ' '.join(s.split())
def clean(s):
    s=re.sub(r'\\u([0-9a-fA-F]{4})',lambda x:chr(int(x[1],16)),s).replace(r'\"','"').replace('\\n',' ')
    return norm(html.unescape(re.sub(r'<[^>]+>',' ',s)))
def pdf(f,first,last,style='-layout'):
    return norm(subprocess.check_output(['pdftotext',style,'-f',str(first),'-l',str(last),str(d/f),'-'],text=True))
def has(thing,phrases):
    for p in phrases: assert p in thing,p

p=pdf('registry-protocol.pdf',5,5)
has(p,('3330 patients with AD or mild cognitive impairment in 514 pedigrees','13.12%','3.71%','83.17%','11missensemutations'))
ppi=pdf('registry-protocol.pdf',11,11)
has(ppi,('6.2 Inclusion criteria','Pedigrees carrying FAD pathogenic genes','3 out of 2 generations are patients'))
reg=json.loads((d/'registry.json').read_text())['protocolSection']
assert reg['statusModule']['studyFirstPostDateStruct']['date']=='2018-09-05'
assert reg['identificationModule']['nctId']=='NCT03657732'

cf=norm(' '.join(ET.parse(d/'cfannlm.xml').getroot().itertext()))
has(cf,('1330 patients','404 pedigrees','13.12%','3.71%','83.17%','44.31%','14.85%'))
print('CFAN original abstract, current registration, and public protocol snapshot verified.')

n=pdf('cn-2023.pdf',9,9)
has(n,('13.2%','3.71%','56.27%','26.19%','36.23%','19.54%'))
ref=pdf('cn-2023.pdf',17,17).replace(' ','').lower()
has(ref,('in404chinesepedigrees','theapoeepsilon4exertsdifferential'))
g=(d/'cn-guideline.html').read_text()
g=re.sub(r'\\u([0-9a-fA-F]{4})',lambda x:chr(int(x[1],16)),g).replace(r'\"','"').replace('\\n',' ')
p0=g.index('rid="#R144"')
has(clean(g[p0-1700:p0+180]),('75% ~ 80%','15% ~ 20%','< 5%','144'))
p1=g.index('id="R144"')
has(clean(g[p1:p1+2600]),('Monoacylglycerol lipase is a therapeutic target','2012'))
for f, markers in [('bj-2020.html',('50种','404个家系')),('ccmu-2020.html',('50种','404个家系')),('ccmu-2023.html',('53个中国人特有','404个AD家系')),('cimr-2023.html',('53个中国人特有','404个AD家系'))]:
    has(clean((d/f).read_text()).replace(" ",""),markers)
print('Both domestic journals and four institutional snapshots checked.')

two,three=extract(d/'apoe.xml')
for f,rs in [('apoe_table2.csv',two),('apoe_table3.csv',three)]:
    with (b/f).open() as o:
        actual=list(csv.reader(o))[1:]
    assert actual==[[str(v) for v in row] for row in rs],f
doc=ET.parse(d/'apoe.xml').getroot()
tab=doc.find(".//table-wrap[@id='alz12153-tbl-0001']")
alltext=norm(' '.join(tab.itertext()))
has(alltext,('148 (44.44)','n = 311'))
print('APOE Tables 1–3 checked against NLM JATS (all 25 finite OR/CI/P entries).')
