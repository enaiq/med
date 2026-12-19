#!/usr/bin/env python3
"""Aggregate audit of CystoDS release labels and published benchmark denominators."""
import argparse
from collections import Counter
import csv
from fractions import Fraction as F
from hashlib import sha256
from io import RawIOBase, StringIO
import json
from pathlib import Path
import re
import subprocess
from urllib.request import Request, urlopen
from zipfile import ZipFile

PUB = 'https://www.nature.com/articles/s41597-026-06887-z.pdf'
OSF = 'https://osf.io/download/n8cxz/'
GIT = 'https://raw.githubusercontent.com/liaolabsu/CystoDS/a5729c718f1477afcad74db1755697a8a6a59564/README.md'
ZIP = 'https://zenodo.org/api/records/7741476/files/baldder_tissue_classification.zip/content'
ZIPSIZE = 241162060
ZMEMBER = 'baldder_tissue_classification/annotations.csv'


def req(url, chunk=None):
    headers = {'User-Agent': 'Mozilla/5.0 open scientific verification'}
    if chunk:
        headers['Range'] = f'bytes={chunk[0]}-{chunk[1]}'
    return urlopen(Request(url, headers=headers), timeout=65)


class RemoteZip(RawIOBase):
    def __init__(self, url, size):
        self.url, self.size, self.pos = url, size, 0

    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.pos

    def seek(self, offset, whence=0):
        self.pos = (0, self.pos, self.size)[whence] + offset
        return self.pos

    def read(self, n=-1):
        n = min(self.size - self.pos, self.size if n < 0 else n)
        if n == 0: return b''
        assert 0 < n < 8_000_000, 'range too large'
        a, b = self.pos, self.pos + n - 1
        with req(self.url, (a, b)) as r:
            assert r.status == 206 and r.headers.get('Content-Range', '').startswith(f'bytes {a}-{b}/')
            raw = r.read(n + 1)
        assert len(raw) == n
        self.pos += n
        return raw


def get(cache, filename, url):
    path = cache / filename if cache else None
    if path and path.is_file():
        return path.read_bytes()
    if filename == 'lazo-source-annotations.csv':
        with ZipFile(RemoteZip(ZIP, ZIPSIZE)) as z:
            raw = z.read(ZMEMBER)
    else:
        with req(url) as r:
            raw = r.read(8_000_001)
    assert 0 < len(raw) <= 8_000_000
    if path: path.write_bytes(raw)
    return raw


def rows(blob):
    return list(csv.DictReader(StringIO(blob.decode('utf-8-sig'))))


def paper(pdf):
    tt = subprocess.run(['pdftotext','-layout','-','-'], input=pdf, text=False,
                        check=True, capture_output=True).stdout.decode()
    natural = re.sub(r'\s+', ' ', tt)
    assert '70:15:15 split' in natural
    alloc = re.search(r'training set of 1,772 images from 128 patients.*?validation set of 226 images from 15 patients.*?test set of 219 images from 17 patients', natural)
    # PDF pagination inserts headers inside this sentence; use the short local spans as a check.
    if not alloc:
        for fragment in ('training set of 1,772', 'images from 128 patients', '226 images from 15 patients', '219 images from 17 patients'):
            assert fragment in natural, fragment
    for check in ('malignant images (n = 994)', 'non-malignant images (n = 221)',
                  'anatomical landmarks (n = 421)', 'foreign bodies (n = 41)',
                  'normal mucosa (n = 540)'):
        assert check in natural, check
    rule = r'^\s*(ResNet|ResNeXt|HRNet|Swin-Transformer)\d+\s+(0\.\d{3}(?:\s+0\.\d{3}){4})\s*$'
    all_rows = re.findall(rule, tt, flags=re.M)
    assert len(all_rows) == 8, len(all_rows)
    return [{k: [round(float(v) * 1000) for v in row.split()] for k,row in all_rows[j:j+4]} for j in (0,4)]


def within(x, y, p):
    return y and (2*p-1)*y <= 2000*x <= (2*p+1)*y


def bounds(p, n):
    a = max(0, ((2*p-1)*n+1999)//2000)
    b = min(n, ((2*p+1)*n)//2000)
    return range(a, b+1)


def possible(npos, nneg, rates):
    se, sp, ac, pp, f1 = rates
    for tp in bounds(se, npos):
        for tn in bounds(sp, nneg):
            fn, fp = npos-tp, nneg-tn
            if within(tp+tn,npos+nneg,ac) and within(tp,tp+fp,pp) and within(2*tp,2*tp+fn+fp,f1):
                yield (tp, fn, tn, fp)


def maximum_under_origin(rates, high_p, high_n):
    se, sp, ac, pp, f1 = rates
    neg = [(n, tn) for n in range(1, high_n+1) for tn in bounds(sp,n)]
    best = 0
    min_total = high_n+high_p+1
    witnesses = []
    k = 0
    for p in range(1, high_p+1):
        for tp in bounds(se,p):
            for n,tn in neg:
                fp,fn = n-tn,p-tp
                if not within(tp+tn,p+n,ac) or not within(tp,tp+fp,pp) or not within(2*tp,2*tp+fn+fp,f1):
                    continue
                k+=1
                min_total = min(min_total,p+n)
                if p+n>best: best,witnesses=p+n,[]
                if p+n==best: witnesses.append([tp,fn,tn,fp])
    return {'consistent_integer_matrices':k, 'min_n': min_total if k else None,
            'max_n': best if k else None, 'largest_n_witnesses_TP_FN_TN_FP': witnesses}


def incidence(rr):
    se,sp,ac,pp,f1 = [[F(2*m-1,2000), F(2*m+1,2000)] for m in rr]
    def from_pp(s,c,p):return p*(1-c)/(s*(1-p)+p*(1-c))
    a,b = from_pp(se[1],sp[1],pp[0]),from_pp(se[0],sp[0],pp[1])
    def from_a(s,c,p):return (c-p)/(c-s)
    c,d = from_a(se[0],sp[0],ac[1]),from_a(se[1],sp[1],ac[0])
    return {'precision_constraint': [float(a),float(b)], 'accuracy_constraint': [float(c),float(d)],
            'intersection': [float(max(a,c)),float(min(b,d))]}


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--cache',type=Path)
    args=ap.parse_args()
    if args.cache: args.cache.mkdir(parents=True,exist_ok=True)
    uu={'cystods-pdf.pdf':PUB,'cystods.csv':OSF,'cystods-readme.md':GIT,'lazo-source-annotations.csv':ZIP}
    blobs={name:get(args.cache,name,url) for name,url in uu.items()}
    ii,ee=paper(blobs['cystods-pdf.pdf'])
    aa=rows(blobs['cystods.csv'])
    bb=rows(blobs['lazo-source-annotations.csv'])
    assert len({r['filename'] for r in aa})==len(aa)
    assert len({r['HLY'] for r in bb})==len(bb)
    lazo_main = Counter(r['tissue type'] for r in bb)
    lazo_by_role = {k: dict(Counter(r['tissue type'] for r in bb if r['sub_dataset']==k))
                    for k in ('train','val','test')}
    lazo_pos, lazo_neg = sum(lazo_main[k] for k in ('LGC','HGC','NTL')),lazo_main['NST']
    pp={}
    for k,r in ee.items():
        pp[k]={'published_rates_1000':r, 'estimated_ROI_prevalence':incidence(r),
               'full_Lazo_standard_ROI_matrices':list(possible(lazo_pos,lazo_neg,r)),
               'full_minus_one_NST_matrices':list(possible(lazo_pos,lazo_neg-1,r)),
               'integer_constraints_with_source_maximums':maximum_under_origin(r,lazo_pos,lazo_neg)}
    internal={k:{'pub_rates_1000':r,'matrices_at_219':[
                    m for p in range(1,219) for m in possible(p,219-p,r)]}
              for k,r in ii.items()}
    assert 'Code is not provided here' in blobs['cystods-readme.md'].decode()
    cc=Counter(r['class'] for r in aa)
    print(json.dumps({
        'sources':{k:{'url':url,'sha256':sha256(blobs[k]).hexdigest()} for k,url in uu.items()},
        'Lazo_archive_csv_member':ZMEMBER,
        'metadata':{
            'CystoDS':{'unique_images':len(aa),'unique_pid':len({r['pid'] for r in aa}),
                       'unique_pid_visit':len({(r['pid'],r['visit']) for r in aa}),
                       'segmented':sum(r['json']=='1' for r in aa), 'by_class':cc,
                       'air_bubbles_by_released_class':Counter(r['class'] for r in aa if r['subclass']=='AirBubble'),
                       'paper_benchmark_class_counts':{'Malignant':994,'Non-malignant':221,
                          'Anatomical landmarks':421,'Foreign bodies':41,'Normal mucosa':540},
                       'paper_quoted_split': [70,15,15], 'printed_images': [1772,226,219], 'printed_people': [128,15,17]},
            'Lazo':{'source_counts':lazo_main,'source_by_roles':lazo_by_role,
                    'standard_ROI_counts':[lazo_pos,lazo_neg]}},
        'internal_test':internal, 'external_test':pp},
        sort_keys=True,indent=2))
if __name__=='__main__': main()
