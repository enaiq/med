#!/usr/bin/env python3
"""Check cached Chinese publisher HTML; optional checks on the three complete rendered PDFs."""
import argparse
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess
import unicodedata
from urllib.request import Request,urlopen

root=Path(__file__).resolve().parent
src=json.loads((root/'sources.json').read_text())['sources']
S={x['id']:x for x in src}

P=argparse.ArgumentParser()
P.add_argument('cache',type=Path)
P.add_argument('--download',action='store_true',help='download missing files from their published source links')
P.add_argument('--pdfs',action='store_true',help='independently check the four optional PDF source files using Poppler')
a=P.parse_args()

def grab(name,pdf=False):
    x=S[name]
    f=a.cache/x['file_full' if pdf else 'file']
    if not f.is_file() and a.download:
        f.parent.mkdir(exist_ok=True,parents=True)
        url=x.get('download_full',x['alternate']) if pdf else x['primary']
        with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=30) as u:
            data=u.read()
        if pdf: assert data.startswith(b'%PDF'),name
        f.write_bytes(data)
    return f

class Visible(HTMLParser):
    def __init__(self):super().__init__();self.data=[]
    def handle_data(self,data):self.data.append(data)

def norm(s):
    return re.sub(r'\s+', '', unicodedata.normalize('NFKC',s).replace('−','-').replace('–','-').replace('\u200b','').replace('\u00ad','').replace('\xad',''))

def regex(text,checks):
    for pat in checks:
        assert re.search(pat,text),pat

def pdf(name,pages=None,opt='-layout'):
    f=grab(name,True)
    arg=['pdftotext',opt]
    if pages:arg+=['-f',str(pages[0]),'-l',str(pages[1])]
    return norm(subprocess.check_output(arg+[str(f),'-']).decode())

cn=grab('CN2020'); b=cn.read_bytes(); hh=hashlib.sha256(b).hexdigest()
assert hh==S['CN2020']['sha256'],hh
pa=Visible();pa.feed(b.decode(errors='replace'));t=norm(''.join(pa.data))
regex(t,[
    r'美金刚20mg/d加多奈哌齐10mg/d治疗重度AD痴呆12个月,认知和功能获益超过最小的临床重要差异值\(SMMSE=1\.4和BADL=-3\.5\)\[41\]',
    r'AS-Cog/SIB:SMD=-0\.27,P=0\.00001;n=1435,4项',
    r'CIBIC-Plus:SMD=-0\.20,P=0\.004;n=1315,3项',
    r'NPI:SMD=-0\.19,P=0\.002;n=1408,4项',
    r'ADL:SMD=-0\.08,P=0\.12;n=1441,4项',
    r'轻度AD痴呆\(MMSE:20~23\)24周.*?n=600,4项\)\[40\]',
    r'10\.1001/archneurol\.2011\.69',r'10\.1056/NEJMoa1106668',
])
r={'CN2020_SHA256':hh,'publisher_html_verified':['12-month MCID wording and [41]','4 meta-analytic efficacy rows','mild-AD estimate and [40]'],
 'structured_source_locator_index':{z['id']:z['locator'] for z in src}}
if a.pdfs:
    regex(pdf('DOMINO'),[r'[-−]0\.1to1\.6;P=0\.07',r'[-−]2\.2to1\.2;P=0\.57',r'of1\.4points',r'of3\.5points'])
    regex(pdf('CN2025'),[r'日本一项针对\s*2项随机',r'TariotPN',r'GauthierS',r'WilkinsonD',r'FarlowMR,GrahamSM',r'DantoineT'])
    regex(pdf('EAN'),[r'3\.57.*?P=0\.0004',r'[-−]0\.20\[[-−]0\.31,[-−]0\.09\]',r'0\.12\)',r'Z=3\.08'])
    nak=pdf('NAKAMURA',opt='-raw')
    assert len(re.findall(r'618;placebo,n=615',nak))==5
    regex(nak,[r'633patients\(318receivingmemantineand315placebo\)',r'33\.3%.*?10\.5%',r'28\.4%.*?19\.6%',r'3\.6patients.*?14\.0patients'])
    r['optional_PDF_bytes_sha256']={k:hashlib.sha256(grab(k,True).read_bytes()).hexdigest() for k in ['DOMINO','CN2025','EAN','NAKAMURA']}
print(json.dumps(r,ensure_ascii=False,indent=2))
