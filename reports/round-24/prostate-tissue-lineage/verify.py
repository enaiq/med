#!/usr/bin/env python3
"""Verify provenance, sample counts, and structural design rank. Python 3.10+, openpyxl, pillow, pymupdf, numpy."""
import argparse
from collections import Counter
from fractions import Fraction
import hashlib
from io import BytesIO
import json
from pathlib import Path
import re
import unicodedata
import urllib.request
from xml.etree import ElementTree as E

import fitz
import numpy as np
from openpyxl import load_workbook
from PIL import Image

HERE = Path(__file__).resolve().parent

def sha(b):
    return hashlib.sha256(b).hexdigest()

def norm(s):
    return ' '.join(unicodedata.normalize('NFKC',s).split()).casefold()

def xmltext(x):
    return norm(''.join(x.itertext()))

def rank(a):
    z=[list(map(Fraction,r)) for r in a]
    k=0
    for j in range(len(z[0])):
        p=next((i for i in range(k,len(z)) if z[i][j]),None)
        if p is None: continue
        z[k],z[p]=z[p],z[k]
        d=z[k][j]
        z[k]=[x/d for x in z[k]]
        for i,row in enumerate(z):
            if i!=k and row[j]:
                z[i]=[x-row[j]*y for x,y in zip(row,z[k])]
        k+=1
    return k

def geofield(src,key):
    return re.findall(f'^!{key} = ([^\r\n]+)',src.decode('utf-8'),re.M)

def cellprov(content,pub):
    def record(id):
        j=json.loads(content(id+'.json'))
        x=j['Cellosaurus']['cell-line-list'][0]
        assert x['accession-list'][0]['value']==id
        return x
    def certain(x,phrase):
        assert phrase.casefold() in json.dumps(x,ensure_ascii=False).casefold(),phrase
    x=record('CVCL_1045')
    certain(x,'CVCL_3967'); certain(x,'UBERON_0002367')
    parent=record('CVCL_3967'); certain(parent,'UBERON_0002367')
    certain(record('CVCL_2235'),'UBERON_0002412')
    certain(record('CVCL_0035'),'UBERON_0002481')
    certain(record('CVCL_1379'),'UBERON_8480056')
    origins={'CVCL_1045':'Prostate via CWR22/CWR22R','CVCL_2235':'Vertebral bone metastasis',
             'CVCL_0035':'Bone metastasis','CVCL_1379':'Left supraclavicular lymph node'}
    base={}
    for pmid,anchor in [('11317522','vertebral metastatic lesion'),('10462204','xenograft, cwr22r'),
                        ('7525052','primary human prostatic carcinoma')]:
        root=E.fromstring(content(f'PMID-{pmid}.xml'))
        assert root.findtext('.//PMID')==pmid
        assert anchor in xmltext(root),anchor
    for model,tissue,rid in pub['S7_rows']:
        base[model]=dict(journal_sample_site=tissue,provenance=origins[rid],
          registry=rid,field_comparison=('different' if rid in {'CVCL_1045','CVCL_2235'} else 'agrees'))
    return base

def ding(content,pub):
    root=E.fromstring(content('Ding-efetch.xml'))
    assert root.findtext('.//article-id[@pub-id-type="doi"]')==pub['doi']
    a=xmltext(root.find('.//abstract'))
    assert all(s in a for s in ('10 untreated primary pca tissues','three normal prostate tissues',
          'two untreated primary pca tissues','six crpc tumors'))
    n=content('GSE117403-gsm.soft')
    registry_title=geofield(n,'Sample_title')
    tokens=[re.fullmatch(r'D(\d+)Pr(Pz|Tz)F_(.+)',t).groups() for t in registry_title]
    d=Counter(i for i,z,t in tokens)
    assert len(tokens)==pub['S2_normal_libraries']==16 and sorted(d.values())==[2,6,8]
    classes=Counter(z for _,z,_ in tokens)
    nviable=sum(t=='Via' for _,_,t in tokens)
    assert nviable==6
    assert len(geofield(content('GSE137829-self.soft'),'Series_sample_id'))==6
    assert len(geofield(content('GSE157703-self.soft'),'Series_sample_id'))==2
    design=[]
    for src,state,n,_ in pub['design']:
        z=[1,int(src=='D2'),int(src=='D3'),int(src=='D4'),int(state=='untreated'),int(state=='normal')]
        design.extend([z]*n)
    assert len(design)==21 and all(r[1]+r[2]==r[4] and r[3]==r[5] for r in design)
    blind=[r.copy() for r in design]
    blind[8][4]=0 # explicit synthetic within-source crossover; keep every other row
    tumors=[[r[i] for i in (0,1,2,4)] for r in design if not r[5]]
    assert len(tumors)==18 and rank(tumors)==3
    assert rank(design)==4 and rank(blind)==5
    total=pub['S5_postQC_total']
    largest_three=pub['S5_largest_three_total']
    assert total==57802 and largest_three==37065
    assert pub['S5_doublets_total']==4104
    anchor=geofield(content('GSE70768-self.soft'),'Series_overall_design')[0]
    assert all(x in anchor for x in ('13 CRPC samples','113 tumour samples','73 matched benign'))
    check6811=geofield(content('GSE6811-self.soft'),'Series_overall_design')[0]
    assert '25 clinical HRPC tissues' in check6811 and '18 HRPC patients' in check6811
    return dict(external_bulk_comparators=dict(GSE70768_CRPC=13,GSE70768_primary=113,GSE70768_benign=73,
            GSE6811_HRPC_tissues=25,GSE6811_HRPC_donors=18),D4=dict(libraries=len(tokens),donors=len(d),libraries_per_donor=sorted(d.values()),
        viable_mixed_cell_libraries=nviable,target_enriched_libraries=len(tokens)-nviable,
        region_library_counts=dict(classes)),design=dict(rows=len(design),columns=6,rank=rank(design),
        rank_if_one_synthetic_within_source_crossover=rank(blind),
        tumor_only_rows=len(tumors),tumor_only_columns=4,tumor_only_rank=rank(tumors),
        aliases=['untreated = D2 + D3','normal = D4']),
        local_QC=dict(total=total,doublets=4104,largest_three_cells=largest_three,largest_three_fraction=largest_three/total))

def li(content,panel_dir=None):
    x=E.fromstring(content('Li.xml'))
    assert x.findtext('.//article-id[@pub-id-type="doi"]')=='10.1038/s41422-024-01025-z'
    a=next(xmltext(p) for p in x.findall('.//body//p') if 'nine specimens from six patients' in xmltext(p))
    assert 'via needle biopsy' in a and 'via radical prostatectomy' in a
    assert 'paired pre- and post-treatment specimens from two individuals' in a
    w=load_workbook(BytesIO(content('Li-S10.xlsx')),read_only=True,data_only=True).active
    assert w['Q2'].value=='Samples for scRNA-seq'
    pre,post=Counter(),Counter()
    X=[]
    for i in range(4,10):
        s=str(w[f'Q{i}'].value).strip().split(';')
        for label in s:
            label=label.strip()
            assert bool(re.search(r'_(?:pre|post)(?:_\d+)?$',label))
            flag=int('_post' in label)
            (post if flag else pre)[i]+=1
            X.append([int(j==i) for j in range(4,10)]+[flag,flag])
    assert len(pre)==4 and len(post)==4 and sum(post.values())==5 and len(X)==9
    assert max(post.values())==2 and rank(X)==7
    corr=E.fromstring(content('LiCorr.xml'))
    text=xmltext(corr)
    assert 'fig. 6b' in text and 'fig. 6j' in text and 'mistakenly reused' in text
    pdf=fitz.open(stream=content('Li.pdf'),filetype='pdf')
    im=Image.open(BytesIO(pdf.extract_image(192)['image'])).convert('RGB')
    assert tuple(im.size)==(1793,893)
    def pcc(a,b):
        x=np.asarray(a.convert('L'),dtype=float).ravel()
        y=np.asarray(b.convert('L'),dtype=float).ravel()
        r=float(np.corrcoef(x,y)[0,1])
        assert np.isfinite(r)
        return r
    boxes=dict(top=[834,45,952,150], lower=[834,326,952,431], other=[975,45,1093,150])
    views={n:im.crop(tuple(b)) for n,b in boxes.items()}
    if panel_dir:
        panel_dir.mkdir(parents=True,exist_ok=True)
        for k,v in views.items():v.save(panel_dir/(k+'.png'))
    return dict(worksheet='Sheet1!Q4:Q9',patients=6,pretreatment_specimens=sum(pre.values()),posttreatment_specimens=sum(post.values()),
          paired_patients=2,largest_number_of_posttreatment_specimens_in_one_patient=2,
          clinical_design=dict(donor_effect_columns=6,time_and_collection_columns=2,rank=rank(X)),
          visual_controls=dict(page=4,image_xref=192,boxes_xyxy=boxes,
           merge_to_DAPI_same_field_luma_pcc=pcc(views['top'],views['lower']),
           cross_label_merge_fields_luma_pcc=pcc(views['top'],views['other'])))

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path,default=HERE/'source')
    p.add_argument('--output',type=Path,default=HERE/'results.json')
    p.add_argument('--panel-dir',type=Path)
    p.add_argument('--offline',action='store_true')
    a=p.parse_args()
    a.cache.mkdir(parents=True,exist_ok=True)
    manifest=json.loads((HERE/'sources.json').read_text())['downloads']
    pub=json.loads((HERE/'published-tables.json').read_text())['Ding_CJCR']
    def content(n):
        f=a.cache/n; r=manifest[n]
        if not f.exists():
            if a.offline:raise SystemExit(f'missing source {f}')
            req=urllib.request.Request(r['url'],headers={'User-Agent':'Mozilla/5.0 (public evidence audit)'})
            with urllib.request.urlopen(req,timeout=75) as dl: b=dl.read()
            if sha(b)!=r['sha256']:raise SystemExit(f'authoritative source changed: {n}')
            f.write_bytes(b)
        b=f.read_bytes()
        assert sha(b)==r['sha256'] and len(b)==r['bytes'],n
        return b
    out=dict(cell_line_material_sources=cellprov(content,pub),ding=ding(content,pub),li=li(content,a.panel_dir))
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    main()
