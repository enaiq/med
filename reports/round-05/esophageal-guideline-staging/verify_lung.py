#!/usr/bin/env python3
"""Recheck boundaries, with optional primary local download/hash/field verification.
For documentary testing only, not a diagnostic algorithm. Requires pdftotext only with --verify.
"""
from pathlib import Path
from urllib.request import Request,urlopen
from zipfile import ZipFile
from decimal import Decimal as D
import argparse, concurrent.futures, hashlib, io, json, subprocess, unicodedata, xml.etree.ElementTree as ET
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--directory',type=Path)
p.add_argument('--verify',action='store_true')
o=p.parse_args()
d=json.loads(Path(__file__).with_name('lung-fields.json').read_text())
def get(pair):
    k,s=pair
    if o.directory:b=(o.directory/k).read_bytes()
    else:
        with urlopen(Request(s['url'],headers={'User-Agent':'medical-evidence-review/1.0'}),timeout=35) as f:b=f.read()
    assert hashlib.sha256(b).hexdigest()==s['sha256'],k
    return k,b
def norm(s): return ''.join(unicodedata.normalize('NFKC',s).casefold().split())
if o.verify:
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as e: raw=dict(e.map(get,d['sources'].items()))
    def page(n,i):return subprocess.run(['pdftotext','-f',str(i),'-l',str(i),'-layout','-','-'],input=raw[n],capture_output=True,check=True).stdout.decode()
    def check(s,fields):
        for v in fields: assert norm(v) in norm(s),v
    check(page('nhc-lung.pdf',22),['摄取降低≥30%，且绝对值','降低≥0.8'])
    check(page('nhc-lung.pdf',23),['摄取增加≥30%，且绝对值','增加≥0.8'])
    check(page('nhc-lung.pdf',33),['浸润间质最大径≤5mm'])
    check(page('nhc-lung.pdf',37),['隐匿性癌：TisN0M0'])
    check(page('LungCancer.pdf',12),['decreased more than 30% and the absolute value decreased more than 0.8','increased more than 30% and the absolute value increased more than 0.8'])
    check(page('LungCancer.pdf',16),['interstitial is less than 5 mm'])
    check(page('LungCancer.pdf',17),['≤5 mm invasion','Occult carcinoma: TXN0M0','Stage 0: TisN0M0'])
    with ZipFile(io.BytesIO(raw['lung-cn2018.docx'])) as z:
        tree=ET.fromstring(z.read('word/document.xml'))
    n={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    st=' '.join(''.join(t.text or '' for t in x.findall('.//w:t',n)) for x in tree.findall('.//w:p',n))
    check(st,['隐匿性癌：TisN0M0','浸润间质最大径≤5mm','降低≥30%，且绝对值降低≥0.8','增加≥30%，且绝对值增加≥0.8'])
def met(a,b):
    a,b=map(D,(a,b)); dif=abs(b-a); percent=dif/a*100
    return {'baseline':str(a),'followup':str(b),'SUL_abs_change':str(dif),'percent_abs_change':int(percent),
            'direction':'decline' if b<a else 'increase',
            'CN_threshold_pass':percent>=30 and dif>=D('.8'),'EN_threshold_pass':percent>30 and dif>D('.8')}
r={'criteria_document_versions':d['field_versions'],
   'metabolic_numeric_only_examples':[met(x,y) for x,y in [('4.0','2.8'),('2.0','1.2'),('4.0','5.2'),('2.0','2.8'),('4.0','2.7')]],
   'histology_width_numeric_comparison':[{'mm':x,'CN_max_pass':D(x)<=5,'EN_histology_max_pass':D(x)<5,'EN_T1mi_max_pass':D(x)<=5} for x in ('4.9','5','5.1')]}
if o.verify:r['source_check']='three versions hashed, eight primary page/document field checks passed'
print(json.dumps(r,ensure_ascii=False,indent=2))

