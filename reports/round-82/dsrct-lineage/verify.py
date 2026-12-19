#!/usr/bin/env python3
"""Recompute aggregate numbers and screen source-embedded slides; archive bytes stay outside repository."""
import argparse
from collections import Counter
from fractions import Fraction as F
import hashlib
from itertools import combinations
import json
from pathlib import Path
import statistics
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET

import cv2 as cv
import fitz
import numpy as np


def norm(s):
    return ' '.join(''.join(s.itertext()).split())


def xml_table(doc, i):
    e = doc.find(f".//table-wrap[@id='Tab{i}']/table")
    headers = [norm(x) for x in e.findall('.//thead/tr/th')]
    rows = [[norm(c) for c in r.findall('td')] for r in e.findall('.//tbody/tr')]
    assert rows and all(len(row) == len(headers) for row in rows)
    return [dict(zip(headers, row)) for row in rows]


def decimal(v):
    return round(float(v), 10)


def survival(rows):
    data = [(F(r['Follow-up (Month)']), r['Survival Status']) for r in rows]
    assert Counter(status for _, status in data) == {'Live': 5, 'Dead': 3}
    ts = sorted(set(t for t, _ in data))
    s, previous, area, med = F(1), F(0), F(0), None
    steps = []
    for t in ts:
        area += (t - previous) * s
        n = sum(tt >= t for tt, _ in data)
        d = sum(tt == t and status == 'Dead' for tt, status in data)
        s *= 1 - F(d, n)
        if d:
            steps.append(dict(month=decimal(t), at_risk=n, deaths=d, KM_after=decimal(s)))
        if med is None and s <= F(1, 2):
            med = t
        previous = t
    assert med == F('28.5') and round(area, 1) == F('22.9')
    result = dict(n=len(rows), death=3, right_censored=5,
                  median_observed_month=decimal(statistics.median(t for t, _ in data)),
                  observed_range_month=list(map(decimal, (ts[0], ts[-1]))),
                  event_steps=steps, KM_median_month=decimal(med),
                  KM_mean_to_last_observed_month=decimal(area),
                  mean_area_fraction=str(area),
                  as_printed_median_month=22.9, as_printed_CI=[14.9,30.8])
    return result


def clinical(rows):
    asc = Counter(r['Ascites (ml)'] if not r['Ascites (ml)'].isdigit() else 'numeric'
                  for r in rows)
    volumes = [int(r['Ascites (ml)']) for r in rows if r['Ascites (ml)'].isdigit()]
    coords = [tuple(map(int, r['PCI/CC (Score)'].split('/'))) for r in rows]
    pp = [k[0] for k in coords]
    cnt = Counter(str(k[1]) if k[1] < 2 else '2–3' for k in coords)
    assert all(v > 0 for v in volumes) and asc == {'numeric': 5,'None': 2,'Unknown': 1}
    assert statistics.median(pp) == 30.5 and cnt == {'0': 1, '1': 2, '2–3': 5}
    pre = sum(r['Preoperative chemotherapy'] != 'None' for r in rows)
    post = sum(r['Postoperative chemotherapy'] not in ('None','Unknown') for r in rows)
    assert pre == post == 5
    return dict(ascites=dict(printed_mean_mL=900, positive_n=len(volumes),
                             table_cells=dict(asc), total_numeric_mL=sum(volumes),
                             range_positive_mL=[min(volumes),max(volumes)],
                             mean_positive_mL=statistics.mean(volumes),
                             sensitivity_add_one_zero_mL=sum(volumes)/(len(volumes)+1),
                             sensitivity_add_two_zeros_mL=round(sum(volumes)/(len(volumes)+2),6)),
                control_PCI_median=statistics.median(pp), control_CC_counts=dict(cnt),
                control_preoperative_systemic_treatment_count=pre,
                control_postoperative_systemic_treatment_count=post)


def pathology(doc):
    rows=xml_table(doc,4)
    per_marker={k:dict(Counter(r[k] for r in rows)) for k in ('S-100','CD117','CD34','Dog-1')}
    assert per_marker == {'S-100': {'-':6,'NA':2}, 'CD117': {'-':6,'NA':2},
                          'CD34': {'-':6,'NA':2}, 'Dog-1': {'-':8}}
    assert any(norm(p)=='NA, not applicable' for p in doc.findall(".//table-wrap[@id='Tab4']//p"))
    cfg=xml_table(doc,5)
    control=[F(int(r['1R1G1F'])+int(r['Other fusion']),2) == F(r['EWSR1-WT1 fusion percent (%)'])
             for r in cfg]
    assert len(cfg) == 8 and all(control)
    vals=[F(r['EWSR1-WT1 fusion percent (%)']) for r in cfg]
    return dict(table4=per_marker,
                control_table5_displayed_fusion_pct=dict(rows=len(cfg), exact_matches=sum(control),
                                                         min=decimal(min(vals)),max=decimal(max(vals))))


# x0,y0,x1,y1 in *decoded embedded image*, upper-left origin, right/lower bounds exclusive.
ROIS={
 'W21-4A':('wang21.pdf',7,311,(26,28,620,445)),
 'W21-4B':('wang21.pdf',7,311,(676,28,1263,445)),
 'W21-4C':('wang21.pdf',7,311,(1328,28,1919,445)),
 'W21-4D':('wang21.pdf',7,311,(26,533,620,948)),
 'W21-4E':('wang21.pdf',7,311,(676,533,1263,948)),
 'W21-4F':('wang21.pdf',7,311,(1328,533,1919,948)),
 'H22-1E':('huang22.pdf',8,96,(32,525,606,940)),
 'H22-2I':('huang22.pdf',8,98,(32,988,606,1413)),
 'Q23-4A':('qims23.pdf',4,37,(24,24,617,451)),
 'Q23-4B':('qims23.pdf',4,38,(24,24,611,451)),
}


def screen(pths):
    cv.setNumThreads(1); cv.setRNGSeed(0)
    sif=cv.SIFT_create(nfeatures=750)
    raw={}
    docs={k:fitz.open(pths[k]) for k in {a[0] for a in ROIS.values()}}
    for key,(src,p,xref,box) in ROIS.items():
        doc=docs[src]
        assert xref in {x[0] for x in doc[p-1].get_images(full=True)}
        a=cv.imdecode(np.frombuffer(doc.extract_image(xref)['image'],np.uint8),cv.IMREAD_GRAYSCALE)
        x0,y0,x1,y1=box
        assert x1 <= a.shape[1] and y1 <= a.shape[0]
        raw[key]=a[y0:y1,x0:x1]
    scr=raw['W21-4A'][35:-60,60:-90]
    ps=cv.flip(cv.resize(scr,None,fx=.77,fy=.77,interpolation=cv.INTER_AREA),1)
    raw['synthetic-same-field']=ps
    kp={(key,h):sif.detectAndCompute(cv.flip(im,1) if h else im,None)
        for key,im in raw.items() for h in (False,True)}
    matcher=cv.BFMatcher(cv.NORM_L2)
    def matching(fromkey,tokey,flip=False):
        ap,ad=kp[fromkey,False]
        bp,bd=kp[tokey,flip]
        fw={m.queryIdx:m.trainIdx for m,n in matcher.knnMatch(ad,bd,k=2)
            if m.distance < .72*n.distance}
        rev={m.queryIdx:m.trainIdx for m,n in matcher.knnMatch(bd,ad,k=2)
            if m.distance < .72*n.distance}
        pairs=[(i,j) for i,j in fw.items() if rev.get(j)==i]
        if len(pairs)<3:
            return (len(pairs),0)
        px=np.float32([ap[i].pt for i,j in pairs])
        py=np.float32([bp[j].pt for i,j in pairs])
        model,ok=cv.estimateAffinePartial2D(px,py,method=cv.RANSAC,ransacReprojThreshold=2,
                                            maxIters=3000,confidence=.995)
        return (len(pairs),int(ok.sum()) if model is not None else 0)
    def best(a,b):
        counts=max((matching(a,b,h) for h in (False,True)),key=lambda x:(x[1],x[0]))
        return dict(mutual_ratio_matches=counts[0],geometric_inliers=counts[1])
    pairs=[dict(panels=[a,b],**best(a,b),
                cohort=('publication-cross' if a[:3]!=b[:3] else 'publication-within'))
           for a,b in combinations(ROIS,2)]
    different_caption=[p for p in pairs if p['panels'][0] in ('W21-4A','W21-4B')
                       and p['panels'][1] in ('W21-4C','W21-4D','W21-4E','W21-4F')]
    pos=best('W21-4A','synthetic-same-field')
    assert pos['geometric_inliers']>50
    result=dict(native_H_and_E_ROIs=len(ROIS),all_pairs=len(pairs),
                cross_publication_pairs=sum(p['cohort']=='publication-cross' for p in pairs),
                W21_different_caption_case_pairs=len(different_caption),
                W21_different_caption_case_max_inliers=max(p['geometric_inliers'] for p in different_caption),
                visual_screen_trigger=12, synthetic_positive=pos,
                pair_counts=pairs)
    for ds in docs.values():
        ds.close()
    return result


def main():
    cli=argparse.ArgumentParser()
    cli.add_argument('--cache',type=Path,required=True)
    cli.add_argument('--offline',action='store_true')
    cli.add_argument('--out',type=Path,required=True)
    opt=cli.parse_args()
    opt.cache.mkdir(parents=True,exist_ok=True)
    cat=json.loads(Path(__file__).with_name('sources.json').read_text())
    pths={}
    for item in cat['download_files']:
        p=opt.cache/item['file']
        if not p.exists() and not opt.offline:
            with urlopen(Request(item['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=45) as r:
                p.write_bytes(r.read())
        b=p.read_bytes()
        assert len(b)==item['bytes'] and hashlib.sha256(b).hexdigest()==item['sha256'],p
        pths[item['file']]=p
    arch=pths['ccmu.html'].read_text(encoding='utf-8')
    assert '促结缔组织增生性小圆细胞肿瘤的临床病理特征分析.中国肿瘤临床.2020.47(02).72-76.' in arch
    doc=ET.parse(pths['wang21.xml'])
    txt=' '.join(norm(p) for p in doc.findall('.//p'))
    for piece in ('The median overall survival time was 22.9 months',
                  'with average volume of 900 ml (range 100–2200 ml)',
                  'S100, CD117, CD34, and Dog-1 were negative',
                  '8 DSRCT patients (7 inpatients and 1 outpatient)',
                  'was among 32 to 50% in all patients',
                  'January 2012 and November 2019'):
        assert piece in txt,piece
    qdoc=ET.parse(pths['qims23.xml'])
    assert 'involvement of nerve bundles' in norm(qdoc.find(".//fig[@id='f4']/caption"))
    wp=fitz.open(pths['wang21.pdf'])
    pdftexts=[p.get_text() for p in wp]
    wp.close()
    header=lambda s:[i+1 for i,p in enumerate(pdftexts) if s in p]
    hp=fitz.open(pths['huang22.pdf'])
    assert '2020.02.388' in hp[9].get_text()
    hp.close()
    q26=ET.parse(pths['fonc26.xml'])
    q25=ET.parse(pths['karger25.xml'])
    x26=q26.find(".//ref[@id='B34']")
    x25=q25.find(".//ref[@id='B14']")
    pid25, pid26=[{o.get('pub-id-type'):o.text for o in x.findall('.//pub-id')} for x in (x25,x26)]
    assert x26.findtext('.//year') == x25.findtext('.//year') == '2021'
    assert pid26['pmid']==pid25['pmid']=='34193155' and pid26['pmcid']==pid25['pmcid']=='PMC8247134'
    target=doc.findtext(".//article-meta/article-id[@pub-id-type='doi']")
    assert pid26['doi']=='10.1186/s12957-021-02293-w' and pid25['doi']==target
    cite=dict(A2025_ref14_DOI=pid25['doi'], B2026_ref34_DOI=pid26['doi'],
              both_reference_pmid=pid25['pmid'], original_DOI=target)
    fp=fitz.open(pths['fonc26.pdf'])
    assert '02293-w' in fp[7].get_text()
    fp.close()
    cpp=xml_table(doc,2)
    out={'article_doi':'10.1186/s12957-021-02310-6',
         'wang21_pdf_page_locator':{'median_OS':header('22.9'),'ascites_mean':header('average volume of 900'),
              'Table_2':header('Table 2 Clinical data'),'Table_4':header('Table 4 Immunohistochemical features'),
              'Table_5':header('Table 5 The')},
         'survival':survival(cpp),'clinical':clinical(cpp),'pathology':pathology(doc),
         'native_images':screen(pths),'reference_lineage':cite}
    opt.out.write_text(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2)+'\n')


if __name__=='__main__':
    main()
