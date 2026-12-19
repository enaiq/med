#!/usr/bin/env python3
"""Check fingerprints and critical original fields in locally downloaded source copies."""
from hashlib import sha256
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess
import sys
from xml.etree import ElementTree as ET

HERE=Path(__file__).resolve().parent
C=Path(sys.argv[1]) if len(sys.argv)>1 else Path('..')
S=json.loads((HERE/'sources.json').read_text(encoding='utf-8'))
for item in S['fixed_files']:
    f=C/item['file']; assert sha256(f.read_bytes()).hexdigest()==item['sha256'],f
    print(f.name,'sha256 OK')

class Reader(HTMLParser):
    def __init__(self):
        super().__init__(); self.f=[]
    def handle_data(self,s): self.f.append(s)

def comp(s): return re.sub(r'\s+','',s).translate(str.maketrans('‐‑⁃–','----'))
def txt(e): return ''.join(e.itertext())
def pdf(f,p,layout='-raw'):
    return comp(subprocess.check_output(['pdftotext','-f',str(p),'-l',str(p),layout,str(C/f),'-'], encoding='utf-8'))

z=pdf('cn2021fixed.pdf',3,'-layout')
assert '1475' in z and '很可能的DLB诊断标准' in z and '可能的DLB诊断标准' in z
assert '仅出现一项DLB的核心临床特征,提示性生物标志物阳性' in z
assert '仅出现一项DLB核心临床特征,但伴有一项或一项以上的提示性生物标志物阳性' in z
z=pdf('mc2017.pdf',3,'-layout')
assert 'withnoindicativebiomarkerevidence' in z and 'butwithoneormoreindicativebiomarkers' in z
assert 'mixedormultiplepathologies' in z
z=pdf('cn2026.pdf',4,'-layout')
assert '797' in z and 'DAT-PET鉴别路' in z and '可能的路易体痴呆:1个核心特征' in z.replace('：',':')
assert '无提示性生' in z and '灵敏度约78%' in z
z=pdf('cn2026.pdf',5,'-layout')
assert '798' in z and 'DAT-SPECT区分路易体痴' in z and '灵敏度78%' in z and '特异度90%' in z
z=pdf('cn2026.pdf',11,'-layout')
assert '804' in z and 'SPECTindementiawithLewybodies:aphase' in z
reader=Reader();reader.feed((C/'cn2018-society.html').read_text(encoding='utf-8'))
z=comp(''.join(reader.f))
assert all(s in z for s in ('准确率提高2倍','有RBD的患者准确率可提高6倍','对地西泮','无论是在未明确诊断还是在拟诊为DLB','敏感度(100%)和特异度(92%)'))
root=ET.parse(C/'cn2020.xml').getroot(); epi=next(u for u in root.findall('.//sec') if u.findtext('title')=='Epidemiology')
assert all(x in txt(epi) for x in ('1.34','51.70%/48.30%','1.05%','10.10%'))
root=ET.parse(C/'chiu.xml').getroot(); matches=[txt(r) for r in root.findall('.//tr') if all(t in txt(r) for t in ('Yue','1.22','0.91','15.15','7.45','51.7%','48.3%'))]
assert len(matches)==1
root=ET.parse(C/'ferman-pubmed.xml').getroot(); indexed={a.findtext('./MedlineCitation/PMID'):comp(txt(a.find('.//Abstract'))) for a in root.findall('PubmedArticle')}
assert all(x in indexed['21849645'] for x in ('n=136','n=98','85%','73%','88%','90%','6-fold'))
assert all(x in indexed['17362834'] for x in ('SPECT','326','n=94','n=57','n=147','77.7%','90.4%'))
assert all(x in indexed['27264344'] for x in ('5542','1.05%','10.10%','60.34%','68.97%','63.79%'))
if (C/'cn2025.pdf').exists():
    assert '临床特征，提示性生物标志物阳性' in pdf('cn2025.pdf',2)
    assert '10.1212/WNL.0000000000004058' in pdf('cn2025.pdf',5)
    assert '2021.12.001' in pdf('cn2025.pdf',6)
    print('2025 original PDF pages OK')
else:
    print('2025 original was independently reviewed online: PDF p2/p5/p6; see sources.json.')
print('Clinical-rule source fields, citations and primary quantitative abstract inputs OK')
