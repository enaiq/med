#!/usr/bin/env python3
"""Recompute only public aggregate evidence. Python >=3.10, openpyxl, pymupdf."""
import argparse
from collections import Counter
from fractions import Fraction
from io import BytesIO
from itertools import combinations, product
import hashlib
import json
import math
from pathlib import Path
import re
import unicodedata
import urllib.request
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import fitz
from openpyxl import load_workbook

HERE = Path(__file__).resolve().parent

def sha(b):
    return hashlib.sha256(b).hexdigest()

def text(x):
    return ' '.join(unicodedata.normalize('NFKC', x).split())

def xmltext(node):
    return text(''.join(node.itertext()))

def p_exact(values):
    counts = Counter(values)
    n = sum(counts.values())
    lo, hi = min(counts), max(counts)
    a, b = counts[lo], counts[hi]
    assert a == b
    return dict(assignments=n, extremal_assignments_each_tail=a,
                one_sided_min=a/n, two_sided_doubled_tail_min=min(1, 2*a/n))

def paired(n):
    return p_exact(sum(i*s for i, s in enumerate(a, 1))
                   for a in product((0, 1), repeat=n))

def independent(n, m):
    return p_exact(sum(a) - n*(n+1)//2
                   for a in combinations(range(1, n+m+1), n))

def approx_independent_3_by_3():
    # Full weak-order space for six labelled observations. Average ties;
    # variance tie-corrected as in standard large-sample Mann–Whitney,
    # explicitly without the conservative 0.5 continuity correction.
    max_z = 0.0
    orders = 0
    for a in product(range(1, 7), repeat=6):
        k = max(a)
        if set(a) != set(range(1, k+1)):
            continue
        orders += 1
        counts = Counter(a)
        pos = 0
        r = {}
        for i in range(1, k+1):
            t = counts[i]
            r[i] = pos + (t+1)/2
            pos += t
        v = 9/12 * (7-sum(t**3-t for t in counts.values())/(6*5))
        if v:
            u = sum(r[i] for i in a[:3]) - 6
            max_z = max(max_z, abs(u-4.5)/math.sqrt(v))
    assert orders == 4683 and math.isclose(max_z, math.sqrt(5))
    p = math.erfc(max_z/math.sqrt(2))
    return dict(weak_orders=orders, max_abs_z=max_z,
                two_sided_min=p, one_sided_min=p/2)

def measures(content, cache, panel_out):
    result = {}
    # PDF PDF-space coordinates use top-left origin and are in points.
    crop = [430, 49, 564, 175]
    native = None
    for name in ('HematoMap.pdf', 'HematoMap-GPB.pdf'):
        with fitz.open(stream=content(name), filetype='pdf') as d:
            assert len(d) >= 11
            p4, p6, p9, p11 = (text(d[i-1].get_text()) for i in (4, 6, 9, 11))
            assert '103,871' in p4 and 'same scDS3 donors at different time' in p4
            assert re.search(r'3 APL patients on Day 0 and after two days', p6)
            assert re.search(r'paired Mann[–-]Whitney U test', p6)
            assert re.search(r'AML \(bulkDS2.*?bulkDS4.*?BCP-ALL \(bulkDS5', p9)
            assert 'bulk RNA-seq data (bulkDS4)' in p11
            assert 'AML bulk RNA-seq cohort (bulkDS5)' in p11
            page = d[5]
            xref = max(page.get_images(), key=lambda im: im[2]*im[3])[0]
            full = fitz.Pixmap(d, xref)
            bounds = page.get_image_rects(xref)[0]
            result[name] = dict(page_6_image_xref=xref,
                                image_width=full.width, image_height=full.height,
                                image_pixels_sha256=sha(full.samples),
                                image_pdf_xyxy_points=[round(x,4) for x in bounds])
            if name == 'HematoMap.pdf':
                assert (full.width,full.height) == (4190,4051)
                native = xref
                if panel_out:
                    panel_out.parent.mkdir(parents=True, exist_ok=True)
                    page.get_pixmap(matrix=fitz.Matrix(4,4), clip=fitz.Rect(crop),
                                    alpha=False).save(panel_out)
    assert native == 31
    j = ET.fromstring(content('HematoMap.xml'))
    caption = xmltext(j.find('.//fig[@id="qzaf005-F3"]/caption'))
    assert re.search(r'11 for APL patients', caption) and 'n = 5' in caption, caption
    assert '3 APL patients on Day 0' in caption and 'paired Mann–Whitney U' in caption
    assert re.search(r'P\s*<\s*0\.01', caption)
    assert '25 healthy donors' in xmltext(j.find('.//abstract'))
    for num, doi in [(13,'10.1172/jci.insight.124928'),(20,'10.1073/pnas.2211429119'),
                     (21,'10.1073/pnas.1814397115'),(24,'10.1038/s41598-020-64929-x')]:
        assert j.find(f'.//ref[@id="qzaf005-B{num}"]//pub-id[@pub-id-type="doi"]').text == doi
    upstream = ET.fromstring(content('PMC10873341.xml'))
    capt = next(xmltext(x) for x in upstream.findall('.//fig/caption')
                if 'Day 0' in xmltext(x) and 'one-sided P-value' in xmltext(x))
    assert 'n = 3 samples' in capt and 'Student’s t-test' in capt, capt
    result['panel_locator_and_manual_read'] = dict(archived_pdf_page=6, crop_xyxy_points=crop,
        figure='3D', panel_order=['LMPP','CMP','GMP','GMP–Mono'], marks=['#','#','**','**'])
    return result

def workbooks(content):
    z = ZipFile(BytesIO(content('qzaf005_supplementary_data.zip')))
    inputs = {f'TableS{i}.xlsx':z.read(f'TableS{i}.xlsx') for i in (1,3,5)}
    w1,w3,w5 = [load_workbook(BytesIO(raw), read_only=True, data_only=True)
                for raw in inputs.values()]
    t1 = list(w1['Sheet1'].values)
    for i, expected, count, pmid in [(12,'bulkDS4',655,36442087),(13,'bulkDS5',1223,30487223)]:
        row = t1[i-1]
        assert (row[0],row[2],row[5]) == (expected,count,pmid), row
    assert (t1[7][0], t1[7][2], t1[7][5]) == ('scDS6',19,38365836)
    assert '16 Dx' in t1[7][3]
    t3 = list(w3['Sheet1'].values)
    header = list(t3[1])
    normal = t3[2:27]
    assert len(normal) == 25 and all(str(row[0]).startswith('DS') for row in normal)
    ref = set()
    groups = {}
    for row in normal:
        name, *vals = row
        ref.add(name)
        assert all(isinstance(x,(int,float)) and 0 <= x <= 1 for x in vals)
        denoms = [math.lcm(*(Fraction(v).limit_denominator(lim).denominator for v in vals))
                  for lim in (20000, 30000)]
        assert denoms[0] == denoms[1] and denoms[0] <= 20000
        n = denoms[0]
        assert max(abs(v-round(v*n)/n) for v in vals) < 1e-12
        g = groups.setdefault(name.split('_',1)[0],dict(rows=0,cells=0,ery_lineage=0,mature_ery=0))
        g['rows'] += 1
        g['cells'] += n
        g['ery_lineage'] += sum(round(row[header.index(k)]*n) for k in ('pro-Ery1','pro-Ery2','Ery'))
        g['mature_ery'] += round(row[header.index('Ery')]*n)
    for g in groups.values():
        g['ery_lineage_pct'] = 100*g['ery_lineage']/g['cells']
        g['mature_ery_pct'] = 100*g['mature_ery']/g['cells']
    total = sum(g['cells'] for g in groups.values())
    assert total == 103871 and [groups[x]['rows'] for x in ('DS1','DS2','DS3')] == [2,4,19]
    s5 = {}
    for sheet,lo,hi,doi,pmid in [
        ('bulkDS1(Normal)',4,10,'10.1172/jci.insight.124928',30518681),
        ('bulkDS4(AML)',4,658,'10.1073/pnas.2211429119',36442087),
        ('bulkDS5(BCP-ALL)',3,1225,'10.1073/pnas.1814397115',30487223)]:
        rows = list(w5[sheet].values)
        assert rows[lo-2][0] == 'Sample'
        names = {r[0] for r in rows[lo-1:hi] if r[0] is not None}
        assert len(names) == hi-lo+1
        assert all(r[0] is None for r in rows[hi:])
        s5[sheet] = dict(excel_range=f'A{lo}:A{hi}', unique_nonempty_rows=len(names),
                         source_doi=doi, source_pmid=pmid)
        if sheet.startswith('bulkDS1'):
            s5[sheet]['exact_label_overlap_with_S3_reference'] = len(names & ref)
            assert len(names & ref) == len(names) == 7
    return dict(member_sha256={k:sha(v) for k,v in inputs.items()},
                table_S5=s5, table_S3_reference_by_source=groups,
                reference_total_cells=total, reference_rows=len(ref))

def softlines(raw,key):
    return re.findall(r'^!'+key+r' = ([^\r\n]*)',raw.decode('utf8'),re.M)

def geos(content, wb):
    ds3 = content('GSE120221-series.soft')
    assert '20 healthy donors' in softlines(ds3,'Series_overall_design')[0]
    sc_geocount = len(softlines(ds3,'Series_sample_id'))
    t = softlines(content('GSE120221-gsm.soft'),'Sample_title')
    donors = Counter(re.fullmatch(r'Bone marrow ([A-Z])(?:k)?[12]?',x).group(1) for x in t)
    h = dict(sorted(Counter(donors.values()).items()))
    assert sc_geocount == len(t) == 25 and len(donors) == 20 and h == {1:18,3:1,4:1}
    ds2 = content('GSE130116-series.soft')
    assert 'Total CD45+ bone marrow cells were sequenced from healthy donors' in softlines(ds2,'Series_overall_design')[0]
    ds2_normal = sum(s.startswith('HEALTHY') and s.endswith('_CD45')
                     for s in softlines(content('GSE130116-gsm.soft'),'Sample_title'))
    assert ds2_normal == 4
    bulk = content('GSE120444-series.soft')
    bulk_count = len(softlines(bulk,'Series_sample_id'))
    assert bulk_count == 8
    return dict(GSE120221=dict(libraries=sc_geocount,source_donors=len(donors),
      libraries_per_donor_histogram=h,conditional_max_new_validation_donors=
      len(donors)-wb['table_S3_reference_by_source']['DS3']['rows']),
      GSE130116=dict(CD45_selected_healthy_libraries=ds2_normal),
      GSE120444=dict(source_libraries=bulk_count,paired_table_S5_reference=7))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--cache',type=Path,default=HERE/'source')
    ap.add_argument('--output',type=Path,default=HERE/'results.json')
    ap.add_argument('--panel-png',type=Path)
    ap.add_argument('--offline',action='store_true')
    args=ap.parse_args()
    spec=json.loads((HERE/'sources.json').read_text())
    args.cache.mkdir(parents=True,exist_ok=True)
    memo={}
    def content(name):
        if name in memo:
            return memo[name]
        p=args.cache/name
        meta=spec['files'][name]
        if not p.is_file():
            if args.offline:
                raise SystemExit(f'missing {p}')
            req=urllib.request.Request(meta['url'],headers={'User-Agent':'Mozilla/5.0 (public evidence audit)'})
            with urllib.request.urlopen(req,timeout=90) as f:
                raw=f.read()
            if sha(raw)!=meta['sha256']:
                raise SystemExit(f'checksum changed for {name}; save and document new version before reanalysis')
            p.write_bytes(raw)
        raw=p.read_bytes()
        assert sha(raw)==meta['sha256'], f'{name}: check original SHA-256 and version'
        memo[name]=raw
        return raw
    pdf=measures(content,args.cache,args.panel_png)
    wb=workbooks(content)
    g=geos(content,wb)
    signed_approx=math.erfc(math.sqrt(3)/math.sqrt(2))
    out=dict(main_doi='10.1093/gpbjnl/qzaf005',figure3=pdf,ranks=dict(
      paired_three=paired(3),independent_three_plus_three=independent(3,3),
      independent_11_plus_5_control=independent(11,5),
      paired_normal_approx_no_continuity=dict(max_abs_z=math.sqrt(3),
       two_sided_min=signed_approx,one_sided_min=signed_approx/2),
      independent_normal_approx_no_continuity=approx_independent_3_by_3()),
      supplements=wb,geo=g)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')

if __name__=='__main__':
    main()
