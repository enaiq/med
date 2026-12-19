#!/usr/bin/env python3
"""Verify figure labels, reference STR classification and denominators from public sources.
Python 3.11+, PyMuPDF, Pillow, openpyxl. No individual-genotype rows are written.
Usage: python verify.py --cache ./public-inputs > reproduced.json
"""
from pathlib import Path
from urllib.request import Request, urlopen
from concurrent.futures import ThreadPoolExecutor
import argparse, hashlib, io, json, re, zipfile
import xml.etree.ElementTree as ET
import fitz
from PIL import Image
import openpyxl
S3='https://pmc-oa-opendata.s3.amazonaws.com/'
IMG='https://media.springernature.com/full/springer-static/image/art%3A10.1038%2F'
L='s41392-022-01131-7'
B='s41422-018-0016-8'
P='PMC9468165.1/'
Q='PMC5951825.2/'
SOURCES={
 'PMC9468165.xml':S3+P+'PMC9468165.1.xml',
 'PMC5951825.xml':S3+Q+'PMC5951825.2.xml',
 'PMC3432677__PMC3432677.1.xml':S3+'PMC3432677.1/PMC3432677.1.xml',
 'l-nature-pdf.pdf':'https://www.nature.com/articles/'+L+'.pdf',
 'l-s3-pdf.pdf':S3+P+'PMC9468165.1.pdf',
 'PMC5951825__PMC5951825.2.pdf':S3+Q+'PMC5951825.2.pdf',
 'l-fig1.png':IMG+L+'/MediaObjects/41392_2022_1131_Fig1_HTML.png',
 'l-fig7.png':IMG+L+'/MediaObjects/41392_2022_1131_Fig7_HTML.png',
 'nf-pub-fig5.jpg':IMG+B+'/MediaObjects/41422_2018_16_Fig5_HTML.jpg',
 'nf-pub-fig6.jpg':IMG+B+'/MediaObjects/41422_2018_16_Fig6_HTML.jpg',
 'l-docx.docx':S3+P+'41392_2022_1131_MOESM1_ESM.docx',
 'PMC5951825__NIHMS75946-supplement-Figure_S7.pdf':S3+Q+'NIHMS75946-supplement-Figure_S7.pdf',
 'iclac_v13.xlsx':'https://iclac.org/wp-content/uploads/Cross-Contaminations_v13_distribution.xlsx',
}
for key,rrid in [('c13','0114'),('ov2008','0473'),('ho8910','6868'),('sw626','1725'),('skov3','0532')]:
    SOURCES[key+'-cellosaurus.txt']=f'https://www.cellosaurus.org/CVCL_{rrid}.txt'
p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=Path('public-inputs'));a=p.parse_args()
a.cache.mkdir(parents=True,exist_ok=True)
def read(name):
    f=a.cache/name
    if not f.is_file():
        for attempt in range(2):
            try:
                with urlopen(Request(SOURCES[name],headers={'User-Agent':'Mozilla/5.0'}),timeout=45) as r:
                    f.write_bytes(r.read())
                break
            except Exception:
                if attempt==1:raise
    return name,f.read_bytes()
with ThreadPoolExecutor(3) as q: data=dict(q.map(read, SOURCES))
digest=lambda b:hashlib.sha256(b).hexdigest()
def sw(e):return ' '.join(' '.join(e.itertext()).split())
def check(txt,*need):
    for s in need:
        assert s in txt, f'missing source marker: {s}'
def getfig(root,label):
    return next(v for v in root.findall('.//fig') if v.findtext('label')==label)
def sec(root,title):
    return next(v for v in root.findall('./body//sec') if sw(v.find('title'))==title)
li,bar,kor=(ET.fromstring(data[f]) for f in ('PMC9468165.xml','PMC5951825.xml','PMC3432677__PMC3432677.1.xml'))
check(sw(getfig(li,'Fig. 1')),'SW626','in ovarian cancer cells')
check(sw(getfig(li,'Fig. 7')),'with C13* cells','n = 5 in each group','OVCAR8 (taxane-resistant)','A2780 (PARPi-resistant)')
check(sw(sec(li,'Cell lines and cell culture')),'SW626, and UWB1.289','American Type Culture Collection','Ottawa Health Research Institute')
check(sw(sec(li,'Elaiophylin exploits MAPK activation as a vulnerability in drug-resistant ovarian cancer')),'OV2008','C13*','platinum-resistant C13* xenografts')
check(sw(getfig(bar,'Figure 5')),'xenograft tumors of HO8910 cells')
check(sw(getfig(bar,'Figure 6')),'with HO8910 cells','ovarian cancer')
check(sw(bar),'six mice for each group','from the First Affiliated Hospital of Sun Yat-sen University')
check(sw(sec(bar,'Experimental in vivo metastasis model')),'Eight 4-week-old Balb/c nude mice in each experimental group')
for f,c in [('c13','ICLAC-00522'),('ov2008','ICLAC-00466'),('ho8910','ICLAC-00606'),('sw626','Colon adenocarcinoma'),('skov3','Ovarian serous cystadenocarcinoma')]:
    check(data[f+'-cellosaurus.txt'].decode(),c)
with zipfile.ZipFile(io.BytesIO(data['l-docx.docx'])) as z:
    ns='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
    pars=[''.join(el.text or '' for el in t.iter(ns+'t')) for t in ET.fromstring(z.read('word/document.xml')).iter(ns+'p')]
for panel,phrase in [('S14','OV2008 and C13*'),('S16','C13* xenograft-bearing BALB/c mice'),('S17','C13* xenograft-bearing BALB/c mice'),('S18','C13* (platinum-resistant)')]:
    i=next(i for i,q in enumerate(pars) if q.startswith('Fig. '+panel+' '))
    check(' '.join(pars[i:i+11]),phrase)
w=openpyxl.load_workbook(io.BytesIO(data['iclac_v13.xlsx']),read_only=True,data_only=True)
s=w['Version 13 Table 1']
ids={'ICLAC-00522','ICLAC-00466','ICLAC-00606'}
rows={}
for ix,row in enumerate(s.values,1):
    if len(row)<12:continue
    for k in ids:
        if k in str(row[1]):
            check(str(row[11]),{'ICLAC-00522':'earliest stocks','ICLAC-00466':'authentic stock','ICLAC-00606':'original laboratory'}[k])
            rows[k]=dict(row=ix,name=row[0],stated_class=row[3],rrid=row[4],matched_line=row[5],reference_class=row[7],reference_rrid=row[8],evidence_publication=row[9])
assert set(rows)==ids
# Aggregate exact full-sets and overlap of compared loci from Korch Table 4.
# Amelogenin and the assay in the last column are excluded.
rows0=next(t for t in kor.findall('.//table-wrap') if t.findtext('label')=='Table 4').findall('.//tr')
strdata={re.sub(r'\s+','',sw(row[0])):[set(re.findall(r'\d+(?:\.\d+)?',sw(e))) for e in row[2:-1]] for row in rows0[1:] if len(row)==len(rows0[0])}
def compare(an,bn):
    pairs=[(x,y) for x,y in zip(strdata[an],strdata[bn],strict=True) if x and y]
    common=sum(len(x&y) for x,y in pairs); total=sum(len(x)+len(y) for x,y in pairs)
    return dict(comparable_loci=len(pairs),exact_sets=sum(x==y for x,y in pairs),loci_with_overlap=sum(bool(x&y) for x,y in pairs),allele_overlap_sorensen=round(2*common/total,6))
strout={f'{an} vs {bn}':compare(an,bn) for an,bn in [('C13','ME-180'),('OV2008','ME-180'),('A2008','OV2008'),('SKOV4','ME-180')]}
assert strout['C13 vs ME-180']['exact_sets']==13 and strout['C13 vs ME-180']['loci_with_overlap']==15
assert strout['OV2008 vs ME-180']['exact_sets']==15
# [left, top, right, bottom], on the publisher's complete figure; review regions, not measurements.
boxes={
 'l-fig1.png':{'1a SW626':[1550,0,1999,738]},
 'l-fig7.png':{'7e/f OV2008 and C13*':[730,390,1122,1105],'7g C13* xenografts':[0,1114,601,1514]},
 'nf-pub-fig5.jpg':{'5c/d HO8910 xenograft and IHC':[0,1442,1301,2702]},
 'nf-pub-fig6.jpg':{'6c-e HO8910 lung model':[0,431,1600,808],'6h-l HO8910 lung model':[0,1485,1805,2462]},
}
geometry={}
for name,regions in boxes.items():
    wh=Image.open(io.BytesIO(data[name])).size
    for v in regions.values():assert 0<=v[0]<v[2]<=wh[0] and 0<=v[1]<v[3]<=wh[1]
    geometry[name]={'size_px':wh,'region_xyxy':regions}
assert data['l-nature-pdf.pdf']==data['l-s3-pdf.pdf']
def pdf_obj(f,page,xref):
    d=fitz.open(stream=data[f],filetype='pdf'); assert any(x[0]==xref for x in d[page-1].get_images(full=True))
    im=d.extract_image(xref);return dict(page=page,xref=xref,size_px=[im['width'],im['height']],sha256=digest(im['image']))
pdf={
 'li_figure_1':pdf_obj('l-nature-pdf.pdf',3,98),
 'li_figure_7':pdf_obj('l-nature-pdf.pdf',11,377),
 'bar_figure_5':pdf_obj('PMC5951825__PMC5951825.2.pdf',27,535),
 'bar_figure_6':pdf_obj('PMC5951825__PMC5951825.2.pdf',29,555),
}
res=dict(sources={k:{'url':u,'bytes':len(data[k]),'sha256':digest(data[k])} for k,u in SOURCES.items()},iclac_v13_table_1=rows,korch_table_4=strout,figure_locations=geometry,pdf_native_objects=pdf,li_platinum_model={'models':[ 'C13*','OVCAR8 (taxane-resistant)','A2780 (PARPi-resistant)' ],'groups_platinum':4,'mice_per_platinum_group':5},barbier_fig6c_e_mice_per_group={'results':6,'metastasis_methods':8})
print(json.dumps(res,ensure_ascii=False,indent=2,sort_keys=True))
