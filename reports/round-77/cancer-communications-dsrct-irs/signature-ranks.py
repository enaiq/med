#!/usr/bin/env python3
"""Source count / rank-grid checks; no individual-level or assay protocol output."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
from itertools import combinations,product
from io import BytesIO
from zipfile import ZipFile
from pathlib import Path
from hashlib import sha256
from math import comb,erfc,sqrt
from json import dumps
import re
from lxml import etree as ET
from openpyxl import load_workbook
from verify import fetch

def comps(n):
    if not n:
        yield ()
    for k in range(1,n+1):
        for t in comps(n-k):
            yield (k,)+t

def tie_grid():
    """Enumerate all tied rank orders of six observations and all 3/3 allocations."""
    variants={'exact_with_or_without_ties':set(),'normal_variance_tie_corrected':set(),
              'normal_variance_tie_corrected_with_half_continuity':set(),
              'normal_without_ties_without_continuity':set()}
    for widths in comps(6):
        if len(widths)==1:
            continue
        ranks=[]
        p=1
        for w in widths:
            ranks.extend([2*p+w-1]*w) # twice the average tied rank
            p+=w
        u2=[sum(ranks[i] for i in idx)-12 for idx in combinations(range(6),3)]
        variance=9/12*(7-sum(x**3-x for x in widths)/(6*5))
        for u in u2:
            delta=abs(u/2-4.5)
            exact=sum(abs(r/2-4.5)>=delta for r in u2)/20
            variants['exact_with_or_without_ties'].add(round(exact,9))
            variants['normal_variance_tie_corrected'].add(round(erfc(delta/sqrt(2*variance)),9))
            variants['normal_variance_tie_corrected_with_half_continuity'].add(round(erfc(max(0,delta-.5)/sqrt(2*variance)),9))
            if len(widths)==6:
                variants['normal_without_ties_without_continuity'].add(round(erfc(delta/sqrt(2*variance)),9))
    return {k:{'min_p':min(v),'distinct_p_values':len(v),
               'overlap_with_printed_after_rounding':[f'{x:.3f}' for x in (.052,.029) if any(f'{p:.3f}'==f'{x:.3f}' for p in v)]}
             for k,v in variants.items()}

def exact_from_visible(grey,blue):
    observed=sum(a<b for a,b in product(grey,blue))
    a=grey+blue
    n,m=len(grey),len(blue)
    center=n*m/2
    perm=[]
    for h in combinations(range(n+m),n):
        seen=set(h)
        perm.append(sum(a[i]<a[j] for i in seen for j in range(n+m) if j not in seen))
    assert len(set(a))==len(a)
    p=sum(abs(u-center)>=abs(observed-center) for u in perm)/len(perm)
    return {'native_point_center_rows_observational':{'grey':grey,'blue':blue},
            'visible_n':[n,m],'rank_U_high_grey':observed,
            'visible_rank_two_sided_exact_p':round(p,9)}

def summary(raw):
    w=load_workbook(BytesIO(raw['tables']),read_only=True,data_only=True)
    def rows(i):
        return [(k,r[0],float(r[1]),float(r[2])) for k,r in enumerate(w['Supplementary Table S'+str(i)].values,1)
                if isinstance(r[1],(int,float)) and isinstance(r[2],(int,float))]
    s3,s4=rows(3),rows(4)
    top=sorted(s3,key=lambda r:-r[3])[:100]
    s4_lookup={r[1:] for r in s4}
    omitted=[(rank,r[0],r[2],r[3]) for rank,r in enumerate(top,1) if r[1:] not in s4_lookup]
    assert len(s4)==99 and omitted[0][:2]==(100,104) and len(omitted)==1
    assert s4_lookup=={r[1:] for r in top[:99]}
    assert len({r[1] for r in top})==100
    z=ZipFile(BytesIO(raw['methods']))
    doc=ET.fromstring(z.read('word/document.xml'))
    ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    pp=[' '.join(''.join(p.xpath('.//w:t/text()',namespaces=ns)).split()) for p in doc.xpath('//w:body/w:p',namespaces=ns)]
    selection=next(p for p in pp if p.startswith('Correlation analysis using microarray gene expression data from 32 DSRCT'))
    assert '(n = 100)' in selection
    c=next(p for p in pp if p.startswith('(C) Bar plot showing relative mRNA expression') and ' in the BER DSRCT cell line ' in p)
    assert re.search(r'\bn\s*(?:=\s*)?3\s+biologically independent experiments\b',c)
    image2_sha=sha256(z.read('word/media/image2.png')).hexdigest()
    return {'source_sha256':{k:sha256(v).hexdigest() for k,v in raw.items()},
            'bulk_signature':{'documented_count':100,'S4_exported_rows':len(s4),
                 'S4_excel_row_range':[min(v[0] for v in s4),max(v[0] for v in s4)],
                 'S4_equals_top_99_from_S3':True,'S4_perfect_correlation_rows':sum(abs(v[3])==1 for v in s4),
                 'top_100_have_distinct_gene_labels':True,
                 'omitted_S3_rank_row_p_r':omitted[0]},
            'figure_S2C':{'embedded_figure_sha256':image2_sha,
                 'legend_reported_biological_n':3,'digitized_printed_two_sided_p':[.052,.029],
                 'visible_marker_rank_check':[exact_from_visible([145,161,223],[219,278,281]),
                                              exact_from_visible([130,159,161,169],[227,274,277,286])],
                 'per_arm_n_3_allocation_count':comb(6,3),'per_arm_n_3_two_sided_grid':tie_grid()},
            'figure_control_extremes':{str(n):round(2/comb(2*n,n),9) for n in (3,4,5,6)}}

if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('--source-dir',type=Path)
    q=ap.parse_args()
    with ThreadPoolExecutor(max_workers=2) as p:
        data=dict(p.map(lambda k:fetch(k,q.source_dir),('methods','tables')))
    print(dumps(summary(data),ensure_ascii=False,sort_keys=True,indent=2))
