#!/usr/bin/env python3
"""Reproduce public aggregate checks for Cancer Communications cancomm.0020.
Dependencies: numpy, Pillow, PyMuPDF. No patient keys are emitted.
Hybrid: python verify.py --supplement-pdf /path/to/official-supplement.pdf
Offline: python verify.py --source-dir /path/to/frozen-files --supplement-pdf /path/to/official-supplement.pdf
Alternatively, --supplement-zip PATH reads only the named PDF member from a local, version-checked archive.
Offline GEO inputs are the official *.txt.gz archives, not exported case rows.
"""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
from gzip import GzipFile
from hashlib import sha256
from io import BytesIO
from itertools import combinations
import json
from math import erfc, sqrt
from pathlib import Path
import re
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import fitz
import numpy as np
from PIL import Image

A='https://pmc-oa-opendata.s3.amazonaws.com/PMC13058230.1/'
O={
    'xml':('PMC13058230.1.xml',166112,'10203335fec4ff5d66423a48ce4101270f3e9f35e9561a96af0d1984977825f4'),
    'fig1':('cancomm.0020.fig.001.jpg',283446,'154f486ccb9608735e0edc397689f03491113911c5d68e7113613dd963e3d79a'),
}
GEO_HEADERS={"1898":"c73c24c1d84fba75eb691dc214ce9d890fc9e5a904eda317275af10217ba1146","4024":"3e85de1c8121ef43d9f40c16fc6acb21a0f46a1cacd5b8dad0f355022b3ed93d","9843":"1be8a77f77cd896151d95de55539eccf0b346311b74be97cddc31d4620d18b28","16757":"c08ef6895d9e890a543ab33cad81f286b86469b2eac7fc6276dbe577587988c0","36376":"fc543716970c67774ac73d0736c5087ffd4e07597e6fd4bc1e9ce78f0c4c6d61","54236":"93e4cc8949637499c58df74e37626bf6e91239ed4ba5c5b2c06ea4003709f311","134568":"6fe54c25fa2e040d7e223d398a22102b4f100fc74662296412b3e84e7531eac5"}
SUPPDF='25-00163 Supplementary file - final.pdf'
SUPHASH='b74f7a003d1f8eb2ca9d078cee784f982e08b8341a5094bf42920647234464ee'
ZIPHASH='4f1d08ae865a4b486a367ac214c1d3941ff1206106d9a5cd7e630d1bf5e9ed9e'
IMAGEHASH='7a8293c4d7b3f50cc3bfb4a12c1f5fcb6cac74118f22e74ae6b47fed4bd022ac'


def ac(i):
    s=str(i)
    return f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{s[:-3]}nnn/GSE{i}/matrix/'


def retrieve(fn,url,p,reader):
    if p:
        with (p/fn).open('rb') as f:
            return reader(f)
    for run in range(3):
        try:
            with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=18) as r:
                return reader(r)
        except OSError:
            if run==2:
                raise


def geo(task,local):
    key,expected=task
    key=int(key)
    fn=f'GSE{key}_series_matrix.txt.gz'
    def scan(source):
        d={}
        digest=sha256()
        with GzipFile(fileobj=source) as gz:
            for b in gz:
                digest.update(b)
                if b.startswith(b'!series_matrix_table_begin'):
                    break
                row=next(csv.reader([b.decode('utf-8','replace').rstrip('\r\n')],delimiter='\t'))
                if len(row)>1:
                    d.setdefault(row[0],[]).append(row[1:])
        assert digest.hexdigest()==expected,fn
        return key,d
    return retrieve(fn,ac(key)+fn,local,scan)


def files(task,local):
    key,(fn,n,h)=task
    d=retrieve(fn,A+fn,local,lambda f:f.read())
    assert len(d)==n and sha256(d).hexdigest()==h,fn
    return key,d


def proof(xml):
    doc=ET.fromstring(xml)
    p=[' '.join(''.join(e.itertext()).split()) for e in doc.findall('.//p')]
    c=[' '.join(''.join(e.itertext()).split()) for e in doc.findall('.//fig/caption')]
    flags={
        'NCI_113_single_accession_GSE4024':any('National Cancer Institute (n = 113, GSE4024)' in x for x in p),
        'external_sources_stated_100_240_78_159':any(all(z in x for z in ['(n = 100, GSE16757)','(n = 240, GSE36376)','(n = 78, GSE54236)','(n = 159)','OEP000321']) for x in p),
        'explicit_subtype_subset_statement':any('the MES subtype was a subset of ZS-S3' in x for x in p),
        'Fig1D_690_and_Fig1E_pooled_validation':any('(n = 690)' in x and '(E)' in x and 'stratified by Zhongshan Hospital subtype compared with the MES subtype' in x for x in c),
        'methods_generic_logrank':any('Kaplan–Meier plots and the log-rank test' in x for x in p),
        'mRNA_MDACC_110_and_613_selection':any('(n = 110)' in x and '613 mRNAs were identified' in x for x in p),
        'GSE9843_in_general_data_availability':any('GSE4024, GSE9843, GSE16757, GSE36376, and GSE54236' in x for x in p),
    }
    assert all(flags.values()),flags
    return flags


def geo_checks(tables):
    keys={}
    out={}
    old=[]
    for k,m in tables.items():
        gs=m['!Sample_geo_accession'][0]
        keys[k]=set(gs)
        o={'public_array_columns':len(gs),'unique_GSM_within_accession':len(keys[k]),
           'platform_counts':dict(Counter(m['!Sample_platform_id'][0]))}
        assert len(gs)==len(keys[k])
        if k in (4024,1898):
            g=Counter()
            for title in m['!Sample_title'][0]:
                a=re.match(r'^(HCC\s*[0-9]+(?:-[0-9]+)?)[ _]+Cy([35])\b',title,re.I)
                assert a,title[:0]
                alias=re.sub(r'\s+','',a[1].upper())
                g[alias]+=1
            assert all(x==2 for x in g.values())
            colors={}
            for tl in m['!Sample_title'][0]:
                a=re.match(r'^(HCC\s*[0-9]+(?:-[0-9]+)?)[ _]+Cy([35])\b',tl,re.I)
                name=re.sub(r'\s+','',a[1].upper())
                colors.setdefault(name,set()).add(a[2])
            o['HCC_labels_with_both_Cy3_and_Cy5']=sum(x=={'3','5'} for x in colors.values())
            o['explicit_specimen_label_count']=len(g)
            o['stem_count_before_hyphen_suffix']=len({x.split('-')[0] for x in g})
            old.append(set(g))
        if k==36376:
            xs=next(x for x in m['!Sample_characteristics_ch1'] if x[0].startswith('tissue:'))
            o['published_tissue_labels']=dict(Counter(xs))
        if k==54236:
            o['published_tissue_labels']=dict(Counter(m['!Sample_source_name_ch1'][0]))
            r=[v.split(':',1)[-1].strip() for s in m['!Sample_characteristics_ch1']
               for v in s if v.lower().startswith('survival time')]
            o['survival_field_count']=len(r)
            o['positive_numeric_month_values']=sum(float(v)>0 for v in r)
        out[f'GSE{k}']=o
    assert out['GSE4024']['explicit_specimen_label_count']==49
    assert out['GSE1898']['explicit_specimen_label_count']==91
    assert out['GSE36376']['published_tissue_labels']=={'tissue: liver tumor':240,'tissue: adjacent non-tumor liver':193}
    assert out['GSE134568']['public_array_columns']==110
    assert out['GSE16757']['public_array_columns']==100
    pair={f'GSE{k}/GSE{z}':len(keys[k]&keys[z]) for k,z in combinations(sorted(keys),2)}
    assert len(pair)==21 and max(pair.values())==0
    return {'public_GEO':out, 'cross_accession_GSM_intersections':pair,
       'two_NCI_public_archives':{'exact_specimen_label_union':len(old[0]|old[1]),
          'exact_specimen_label_intersection':len(old[0]&old[1]),
          'combined_simple_base_stems_union':len({x.split('-')[0] for s in old for x in s})},
       'article_validation_total':sum([113,100,240,78,159]),
       'validation_if_GSE4024_alone_and_other_reported_counts_fixed':sum([49,100,240,78,159]),
       'source_gap_fixed_other_counts':113-49}


def image_arr(img):
    return np.asarray(Image.open(BytesIO(img)).convert('RGB')).astype('int32')


def curve(m,box,xs):
    d={}
    a,b=box
    for x in xs:
        v=np.where(m[a:b,x])[0]
        if len(v):
            d[x]=float(np.median(v+a))
    return d


def pixels(fig,s):
    r,g,b=np.moveaxis(image_arr(fig),-1,0)
    purp=(r>=165)&(b>=160)&(r-g>=45)&(b-g>=45)&(abs(r-b)<=100)
    blue=(b>=130)&(b-r>=55)&(b-g>=45)
    # Vertical difference of the printed bottom plot rules.
    g_dark=(np.maximum(np.maximum(r,g),b)<110)
    axes=[]
    for box in [(585,622),(935,972)]:
        a,z=box
        axes.append(a+int(np.argmax(g_dark[a:z,502:690].sum(axis=1))))
    assert axes==[606,956],axes
    dx=axes[1]-axes[0]
    track={}
    for tag,mask in [('MES_magenta',purp),('different_labels_blue_control',blue)]:
        D=curve(mask,(360,541),range(528,660))
        E=curve(mask,(710,891),range(528,660))
        ds=np.array([E[x]-D[x]-dx for x in sorted(D.keys()&E.keys())])
        track[tag]={'analysed_columns':int(len(ds)),'within_2_pixels':int(sum(abs(ds)<=2)),
          'mean_absolute_distance_pixels':float(np.mean(abs(ds))), 'max_absolute_distance_pixels':float(max(abs(ds)))}

    assert sha256(s).hexdigest()==SUPHASH
    q=fitz.open(stream=s,filetype='pdf')
    page=q[4]
    links=page.get_images(full=True)
    assert len(links)==1,links
    raw=q.extract_image(links[0][0])['image']
    assert sha256(raw).hexdigest()==IMAGEHASH
    txt=' '.join(page.get_text().split())
    assert 'Sankey diagram' in txt and '(n = 690)' in txt
    r,g,b=np.moveaxis(image_arr(raw),-1,0)
    pink=(r>=240)&(b>=240)&(r-g>=11)&(b-g>=11)&(abs(r-b)<=22)
    bx=range(115,199)
    ksum=pink[623:665,115:199].sum(axis=0)
    assert len(ksum)==len(bx) and min(ksum)>=25
    coords=np.argwhere(pink[623:665,115:199])
    controls={'figure1_pixel_dimensions':[int(g_dark.shape[1]),int(g_dark.shape[0])],
        'Fig1D_Fig1E_bottom_rule_rows':axes,'curve_comparison_abs_x_range_inclusive':[528,659],
        'matching_curve_control':track,
        'FigS2B_embedded_image_dimensions':[int(pink.shape[1]),int(pink.shape[0])],
        'MES_to_ZS_S3_ribbon_inner_crop_x_inclusive':[115,198],
        'pink_pixels_per_crop_column_minmax':[int(min(ksum)),int(max(ksum))],
        'pink_pixel_row_minmax':list(map(int,[min(coords[:,0])+623,max(coords[:,0])+623])),
        'Sankey_uses_common_pool_in_caption':True}
    assert track['MES_magenta']['within_2_pixels']==132
    assert track['different_labels_blue_control']['within_2_pixels']==0
    return controls


def logrank(a,c):
    at=[t for t,e in a]
    ct=[t for t,e in c]
    dr=sorted({t for t,e in a+c if e})
    u=v=0
    for t in dr:
        ya=sum(z>=t for z in at); yc=sum(z>=t for z in ct)
        da=sum(z==t and e for z,e in a); dc=sum(z==t and e for z,e in c)
        n=ya+yc; d=da+dc
        u+=da-d*ya/n
        if n>1:
            v+=ya*yc*d*(n-d)/(n*n*(n-1))
    return {'score':u,'variance':v,'nominal_two_sided_p':erfc(abs(u)/sqrt(2*v))}


def synthetic():
    # Fixed fabricated data. Split first, then compare the same A with A+C
    # as if its individuals were independent duplicates in two groups.
    A=[(2,1),(3,1),(4,1),(9,0)]
    C=[(5,1),(6,1),(7,1),(8,0),(9,0),(10,0)]
    dis=logrank(A,C); overlap=logrank(A,A+C)
    assert dis!=overlap
    return {'A_n':len(A),'B_n':len(A+C),'overlap_n':len(A),'B_minus_A_n':len(C),
          'disjoint_A_versus_B_minus_A':dis,
          'illustration_only_naive_A_versus_B_as_independent':overlap}


def main():
    a=argparse.ArgumentParser()
    a.add_argument('--source-dir',type=Path)
    g=a.add_mutually_exclusive_group(required=True)
    g.add_argument('--supplement-pdf',type=Path)
    g.add_argument('--supplement-zip',type=Path)
    args=a.parse_args()
    if args.supplement_pdf:
        supplement=args.supplement_pdf.read_bytes()
    else:
        blob=args.supplement_zip.read_bytes()
        assert sha256(blob).hexdigest()==ZIPHASH
        with ZipFile(BytesIO(blob)) as z:
            supplement=z.read(SUPPDF)
    assert sha256(supplement).hexdigest()==SUPHASH
    with ThreadPoolExecutor(max_workers=7) as ex:
        gs=dict(ex.map(lambda x:geo(x,args.source_dir),GEO_HEADERS.items()))
        fs=dict(ex.map(lambda x:files(x,args.source_dir),O.items()))
    d={'article_DOI':'10.34133/cancomm.0020','primary_text_checks':proof(fs['xml']),
       'validation_accession_provenance':geo_checks(gs),
       'published_figure_controls':pixels(fs['fig1'],supplement),
       'fixed_synthetic_condition_check':synthetic()}
    print(json.dumps(d,sort_keys=True,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
