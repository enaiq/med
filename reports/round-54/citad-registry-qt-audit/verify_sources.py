#!/usr/bin/env python3
"""Recheck records and, optionally, reproduce image-derived aggregate moments."""
import argparse, hashlib, json, re, subprocess
from html.parser import HTMLParser
from pathlib import Path
from urllib.request import Request,urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

H=Path(__file__).resolve().parent
meta=json.loads((H/'sources.json').read_text())
X=json.loads((H/'inputs.json').read_text())
p=argparse.ArgumentParser()
p.add_argument('cache',type=Path)
p.add_argument('--download',action='store_true')
p.add_argument('--audit-figure',action='store_true',help='requires Pillow, NumPy, and SciPy; exports only grouped moments')
a=p.parse_args()
if a.download:a.cache.mkdir(parents=True, exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def norm(t):return ' '.join(t.replace('\u00ad','').replace('\u200b','').replace('\u2060','').split())
def flat(e):return norm(''.join(e.itertext()))
def cells(r,id):
    o=r.find(f".//table-wrap[@id='{id}']")
    return [[flat(c) for c in u] for u in o.findall('.//tr')]
def row(t,start):return next(q for q in t if q and q[0].startswith(start))
def pdf(f,sp=None,opt='-raw'):
    args=['pdftotext',opt]
    if sp:args+=['-f',str(sp[0]),'-l',str(sp[1])]
    return norm(subprocess.check_output(args+[str(f),'-']).decode())
class Visible(HTMLParser):
    def __init__(self):super().__init__();self.words=[]
    def handle_data(self,data):self.words.append(data)
def html(f):
    h=Visible();h.feed(f.read_text(errors='replace'))
    return norm(''.join(h.words))
def check(s,q):
    for k in q:assert re.search(k,s),k
def docx(f):
    with ZipFile(f) as z:w=ET.fromstring(z.read('word/document.xml'))
    return norm(' '.join(t.text or '' for t in w.findall('.//{*}t')))
F={};out={'source_hashes':{},'source_anchors':{}}
for s in meta['sources']:
    if 'sha256' not in s:continue
    f=a.cache/s['file']
    if a.download and not f.exists():
        with urlopen(Request(s['original'],headers={'User-Agent':'Mozilla/5.0'}),timeout=35) as u:f.write_bytes(u.read())
    hh=sha(f.read_bytes());assert hh==s['sha256'],(s['id'],hh)
    F[s['id']]=f;out['source_hashes'][s['id']]=hh
A=out['source_anchors']
rb=json.loads(F['registry'].read_text())
assert rb['protocolSection']['identificationModule']['nctId']=='NCT00898807' and rb['protocolSection']['designModule']['enrollmentInfo']['count']==186
o=rb['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']; j=ET.parse(F['jama_xml']).getroot()
tt=cells(j,'T1')
def post(i):
    return [[u['value'],u['spread']] for u in o[i]['classes'][0]['categories'][0]['measurements']]
def bas(prefix):return [v[:-1].split(' (') for v in row(tt,prefix)[2:]]
assert post(2)==bas('Cohen Mansfield Agitation Inventory')
assert post(3)==bas('Agitation subscore')
assert o[2]['timeFrame']==o[3]['timeFrame']=='9 weeks'
for i in 2,3:
    assert [int(x['value']) for x in o[i]['denoms'][0]['counts']]==[90,85]
    assert '169 of the 186 patients had week 9 data' in o[i]['populationDescription']
t=cells(j,'T2')
for val in ['23.81 (0.62)','26.19 (0.63)','3.90 (0.35)','4.68 (0.36)','4.33 (0.31)','5.26 (0.31)']:
    assert any(val in rr for rr in t),val
A['registry_and_JAMA_XML']={'9w_registry_CMAI_equals_printed_baseline':post(2),'9w_registry_NPI_equals_printed_baseline':post(3),'posted_counts':[90,85]}
p=ET.parse(F['placebo_xml']).getroot();v=cells(p,'T1')
for label,arr in [('Enrollment',['28.7','6.7','8.0','2.4']),('Week 9',['26.7','7.4','4.9','3.8'])]:
    z=row(v,label);assert z[5:7]+z[9:11]==arr,(label,z)
A['placebo_XML_T1']='Same-group raw baseline and week 9 means and SD.'
j=pdf(F['jama_pdf'],(1,1))
check(j,[r'18\.1 ms;\s*95% CI, 6\.1-30\.1; P\s*=\s*\.01'])
x=pdf(F['jama_pdf'],opt='-layout')
check(x,[r'than 475 ms for women at screening',r'initiated after 138',r'6\.1-30\.1; P\s*=\s*\.004'])
A['JAMA_publisher_format_PDF']='Printed abstract P=.01; methods 475 ms; Results N=138 and QTc P=.004.'
x=pdf(F['eligibility'],(2,2),'-layout')
check(x,[r'ms for men and greater than 470 ms for women are'])
y=pdf(F['protocol_final'])
check(y,[r'Added exclusion criterion.*?Prolonged QT interval',r'Version 2\.3 Official \(5 Oct 11\)'])
A['trial_protocol_and_ES_form']='Official protocol 2.3 adds prolonged QT exclusion; visit form cutoff women 470 ms.'

d=ET.parse(F['plos_xml']).getroot()
t=cells(d,'pone-0098426-t002')
assert row(t,'At least one prolonged QT interval')[-1]=='0.340'
assert row(t,'Number of participants with at least one follow-up ECG')[1:7]==['50','','24','','26','']
s=norm(' '.join(flat(x) for x in d.findall('.//body//p')))
check(s,[r'after 142 CitAD participants',r'p\s*=\s*0\.611',r'−0\.293.*?−0\.593, −0\.007',r'p\s*=\s*0\.055',r'p\s*=\s*0\.372'])
x=docx(F['plos_sensitivity'])
check(x,[r'20.7 ms',r'p\s*=\s*0.0005',r'0.009',r'0.110',r'-0.175',r'-0.480,\s*0.130'])
A['PLOS_XML_and_DOCX']='142, 0.611 versus Table 2 0.340, negative printed upper bound and Supplement S1 comparison estimates.'
x=pdf(F['leo16'],(4,4),'-layout')
check(x,[r'Hallucinations\s+11\s+13\s+13\s+16\s+1.53\s+0.50,\s*4.71\s+0.46',r'Sleep/nighttime behavior\s+21\s+24\s+30\s+36\s+0.56\s+0.27,\s*1.16\s+0.12'])
A['Leo16_T2']='Rates and severity for symptom domains.'
x=html(F['cn20'])
check(x,[r'西酞普兰\s*30\s*mg/d治疗AD痴呆9周',r'幻觉以及NPI总分',r'18\.1\s*ms',r'睡眠/夜间行为障碍',r'10\.1001/jama\.2014\.93'])
x=html(F['cn17'])
check(x,[r'西酞普兰可能有望用于痴呆激越症状',r'10\.1371/journal\.pone\.0098426'])
A['China_yiigle_publisher_HTML']='2020 guideline [46] and 2017 psychiatric consensus [18].'
if a.audit_figure:
    from PIL import Image
    import numpy as np
    from scipy.signal import fftconvolve
    png=Image.open(F['g3_png']).convert('L');tif=Image.open(F['g3_tif']).convert('L')
    assert png.size==tif.size==(2957,1835) and png.tobytes()==tif.tobytes()
    v=(np.array(png)==0).astype(float)
    def extract(kind):
        ref=v[209:230,2049:2070] if kind=='citalopram' else v[75:100,577:603]
        tm=ref-ref.mean()
        su=fftconvolve(v,np.ones(ref.shape),mode='valid')
        den=np.sqrt(np.maximum(1.e-8,su*(1-su/ref.size))*(tm**2).sum())
        reg=fftconvolve(v,tm[::-1,::-1],mode='valid')/den
        reg[:20,:]=0;reg[1308:,:]=0;reg[:,:350]=0;reg[:,2910:]=0
        reg[:160,2000:2250]=0
        hh,ww=ref.shape;ret=[]
        while True:
            sy,sx=np.unravel_index(np.argmax(reg),reg.shape)
            if reg[sy,sx]<.8:break
            x=sx+ww/2;y=sy+hh/2
            ret.append((round(360+(x-364)*90/(2899-364)),round(70-(y-33)*140/(1331-33))))
            reg[max(0,sy-15):sy+16,max(0,sx-15):sx+16]=0
        return ret
    c,p0=extract('citalopram'),extract('placebo')
    assert len(c)==len(p0)==22
    def moments(g):
        return [len(g),sum(x-417 for x,y in g),sum(y for x,y in g),sum((x-417)**2 for x,y in g),
          sum((x-417)*y for x,y in g),sum(y*y for x,y in g),sum(y>=30 for x,y in g),sum(y>30 for x,y in g)]
    outlier=tuple(X['fig3_digitization']['visible_placebo_point_rounded_baseline_and_change_ms'])
    assert p0.count(outlier)==1 and max(p0,key=lambda z:z[1])==outlier
    checks={'citalopram':moments(c),'placebo':moments(p0),'placebo_excluding_leftmost_high_change':moments([z for z in p0 if z!=outlier])}
    for k,v in checks.items():assert v==X['fig3_digitization'][k], (k,v,X['fig3_digitization'][k])
    A['Fig3_public_pixels']={'width_height':png.size,'pixel_sha256':sha(png.tobytes()),
                            'aggregate_moments':checks,'influential_marker_removed_by_author_label':'top-left, open circle',
                            'supplement_dimensions':Image.open(F['g_s1']).size}
print(json.dumps(out,indent=2,ensure_ascii=False))
