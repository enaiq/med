#!/usr/bin/env python3
"""R23. Public source and aggregate-label verification. Python ≥3.10; Pillow, xlrd, PyMuPDF."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import unicodedata
import urllib.request
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import fitz
from PIL import Image
import xlrd

HERE = Path(__file__).resolve().parent

def sha(data):
    return hashlib.sha256(data).hexdigest()

def norm(s):
    return ' '.join(unicodedata.normalize('NFKC',s).split()).casefold()

def xtext(x):
    return norm(''.join(x.itertext()))

def locate(st, snippet):
    exact = [x for x in st.findall('.//p') if norm(snippet) in xtext(x)]
    assert exact, snippet
    return xtext(exact[0])

def sttt_sources(content, figure_dir):
    tree = ET.fromstring(content('sttt.xml'))
    assert tree.find('.//article-id[@pub-id-type="doi"]').text == '10.1038/s41392-025-02265-0'
    r = locate(tree,'including 20 HD, and 15 primary_NM lesions')
    for anchor in ('26,786 cells from 22 HD tissue','43,928 cells from 17 primary_NM tissue',
        '26,281 cells from 6 primary tumor','35,120 cells from 6 hepatic metastasis',
        '2 healthy donor pancreatic tissues'):
        assert norm(anchor) in r, anchor
    m = locate(tree,'51 samples across 34 individuals')
    assert all(norm(s) in m for s in ('CRA001160','GSE205049','exclusively of immune cells'))
    m2 = locate(tree,'from non-malignant pancreatic tumor patients')
    assert 'the hd samples were collected' in m2 and 'pdac patients' in m2
    cap = xtext(tree.find('.//fig[@id="Fig1"]/caption'))
    assert 'biopsies of healthy donors (hd)' in cap
    with fitz.open(stream=content('sttt.pdf'),filetype='pdf') as d:
        refs={}
        for k,s in dict(results='including 20 hd, and 15',
                       methods_surgery='from non-malignant pancreatic tumor patients',
                       methods_total='51 samples across 34 individuals',
                       fig1_caption='shows the distinct cell types identified from biopsies of healthy donors').items():
            pages=[i+1 for i,p in enumerate(d) if s in norm(p.get_text())]
            assert len(pages)==1,(k,pages)
            refs[k]=pages[0]

    main=content('sttt-Fig1.jpg')
    with ZipFile(io.BytesIO(content('sttt-supp.docx'))) as z:
        doc=ET.fromstring(z.read('word/document.xml'))
        member='word/media/image1.jpeg'
        supp=z.read(member)
    names={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    caption=norm(' '.join(''.join(t.text or '' for t in p.findall('.//w:t',names))
                         for p in doc.findall('.//w:p',names)))
    assert 'differentiated by patient origin' in caption
    assert 'proportion of each cell subtype for each patient' in caption
    pub=Image.open(io.BytesIO(main))
    sup=Image.open(io.BytesIO(supp))
    assert tuple(pub.size)==(680,1000) and tuple(sup.size)==(1296,1978)
    crops=dict(fig1a_b=(pub,[0,0,680,302]),supp1e=(sup,[0,302,463,640]),
               supp1m=(sup,[0,1565,1296,1978]))
    if figure_dir:
        figure_dir.mkdir(parents=True,exist_ok=True)
        for name,(im,area) in crops.items():
            im.crop(tuple(area)).save(figure_dir/(name+'.png'))
    return dict(pdf_one_based_pages=refs,
                media_sizes=dict(main=pub.size,supp1=sup.size),supp1_docx_member=member,
                supp1_original_jpeg_sha256=sha(supp),
                crops_xyxy_top_left_native_px={k:v[1] for k,v in crops.items()},
                table_and_fig1_counts=dict(HD=[22,26786],Primary_NM=[17,43928],
                  Primary_HM=[6,26281],HM=[6,35120]))

def gse(content):
    raw=content('GSE205049-series.soft').decode('utf-8')
    assert 'mRNA profiles of 9 PDAC and paired adjacent tissues' in raw
    registered=set(re.findall(r'^!Series_sample_id = (GSM\d+)',raw,re.M))
    full=content('GSE205049-samples.soft').decode('utf-8')
    samples=re.split(r'^\^SAMPLE = (GSM\d+)\s*$',full,flags=re.M)
    pairs=defaultdict(set)
    roc=set()
    for i in range(1,len(samples),2):
        gsm,s=samples[i:i+2]
        match=re.search(r'^!Sample_title = Pati(?:net|ent)\s+(\d+)\s+(Adjacent Normal Tissue|PDAC)\s*$',s,re.M)
        assert match,gsm
        coded,role=match.groups()
        assert f'pathology: {role}' in s
        assert 'cell type: CD45+ Single cells from Pancreas' in s
        pairs[int(coded)].add(role)
        roc.add(gsm)
    assert registered==roc and len(roc)==18 and set(pairs)==set(range(1,10))
    assert all(x=={'Adjacent Normal Tissue','PDAC'} for x in pairs.values())
    pub=ET.fromstring(content('GSE205049-PubMed.xml'))
    assert pub.find('.//ArticleId[@IdType="doi"]').text=='10.1053/j.gastro.2023.05.036'
    return dict(series='GSE205049',paired_participants=len(pairs),libraries=len(roc),
                primary_PDAC=len(pairs),adjacent_normal=len(pairs),sorting_label='CD45+')

def peng(content):
    # Only original source XLS columns A/B and aggregate diagnosis suffixes are used.
    b=xlrd.open_workbook(file_contents=content('PengS1.xls'),on_demand=True)
    w=b.sheet_by_name('sheet1')
    assert w.cell_value(1,0)=='Number' and w.cell_value(1,1)=='pathologic diagnoses'
    rows={}; suffix=Counter(); roles=set()
    for i in range(2,w.nrows):
        code=str(w.cell_value(i,0)).strip()
        m=re.fullmatch(r'PUMCH-([NT])(\d+)',code)
        if not m: continue
        role,num=m.groups()
        assert (role,num) not in roles
        roles.add((role,num))
        rows.setdefault(role,[]).append(i+1)
        diagnosis=norm(w.cell_value(i,1))
        if role=='N':
            assert diagnosis.startswith('normal pancreas/')
            suffix[diagnosis.split('/',1)[1]]+=1
        else:
            assert 'pdac' in diagnosis
    assert rows=={'T':list(range(3,27)),'N':list(range(27,38))}
    extra={'small intestine papillary adenocarcinoma','duodenal intraepithelial neoplasia',
           'choledochal neuroendocrine tumors'}
    same={'solid pseudopapillary tumor','mucinous cystic neoplasia',
          'pancratic neuroendocrine tumor','serous cystic neoplasia'}
    assert set(suffix)==extra|same
    a,t=sum(suffix[x] for x in extra),sum(suffix[x] for x in same)
    assert (a,t)==(3,8)
    ref=ET.fromstring(content('Peng-followup.xml'))
    x=locate(ref,'Fresh specimens of control pancreases were harvested from 3 cases')
    assert '8 cases of non-malignant pancreatic tumor patients' in x and 'cra001160' in x
    return dict(source='CRA001160',source_published_PDAC=24,source_published_controls=11,
      excel_control_range='sheet1!A27:B37',excel_pdac_range='sheet1!A3:B26',
      other_organ_tumor_controls=a,nonmalignant_pancreatic_surgical_controls=t,
      corroboration_other_publication_doi='10.1038/s41467-025-56894-8')

def manual_projection(peng,gse):
    data=list(csv.DictReader((HERE/'panel-map.csv').open()))
    totals=Counter()
    unique=Counter()
    prev=0
    expected=[11,2,9,6,2,9,6,6]
    for d,ex in zip(data,expected,strict=True):
        l,h,s=int(d['panel_column_start']),int(d['panel_column_end']),int(d['source_unit_count'])
        assert l==prev+1 and s==h-l+1==ex
        totals[d['label']]+=s
        unique[(d['source'],d['label_prefix'])]=max(unique[(d['source'],d['label_prefix'])],s)
        prev=h
    assert prev==51 and dict(totals)=={'HD':22,'Primary_NM':17,'Primary_HM':6,'HM':6}
    assert sum(unique.values())==34
    assert expected[0]==peng['source_published_controls'] and expected[2]==gse['paired_participants']
    return dict(panel_columns=dict(totals),coded_origin_histogram=dict(
                CRA001160_controls=11,CRA001160_PDACS=6,GSE205049_paired=9,
                local_HD_and_Primary_NM_same_labels=2,local_Primary_HM_and_HM_paired=6),
                coded_units_after_grouping_identical_labels=sum(unique.values()),
                labelled_tissues=prev,repeated_labels_across_tissue_groups=17,
                count_if_the_two_local_HD_and_NM_labels_represent_distinct_donors=36,
                HD_provenance=dict(GSE205049_adjacent_PDAC=9,
                CRA001160_other_organ_tumor_tissue_controls=3,
                CRA001160_nonmalignant_pancreas_surgical_controls=8,
                local_nonmalignant_pancreas_surgical_by_methods=2))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--cache',type=Path,default=HERE/'source')
    ap.add_argument('--output',type=Path,default=HERE/'results.json')
    ap.add_argument('--figure-dir',type=Path)
    ap.add_argument('--offline',action='store_true')
    args=ap.parse_args()
    spec=json.loads((HERE/'sources.json').read_text())['files']
    args.cache.mkdir(parents=True,exist_ok=True)
    memo={}
    def content(n):
        if n in memo: return memo[n]
        p=args.cache/n
        meta=spec[n]
        if not p.exists():
            if args.offline: raise SystemExit(f'missing archived source: {p}')
            req=urllib.request.Request(meta['url'],headers={'User-Agent':'Mozilla/5.0 (public evidence audit)'})
            with urllib.request.urlopen(req,timeout=90) as f: data=f.read()
            if sha(data)!=meta['sha256']: raise SystemExit(f'upstream changed: {n}')
            p.write_bytes(data)
        data=p.read_bytes()
        assert sha(data)==meta['sha256'] and len(data)==meta['bytes'],n
        memo[n]=data
        return data
    s=sttt_sources(content,args.figure_dir)
    a=gse(content)
    b=peng(content)
    r=manual_projection(b,a)
    s['cells_in_fig1b_summed']=sum(x[1] for x in s['table_and_fig1_counts'].values())
    assert s['cells_in_fig1b_summed']==132115
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(dict(sttt=s,GSE205049=a,Peng=b,figure_S1m=r),indent=2,ensure_ascii=False)+'\n')

if __name__=='__main__':
    main()
