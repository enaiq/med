#!/usr/bin/env python3
"""Weighted confusion-matrix control from published aggregate metrics only."""
import argparse
from collections import Counter
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from statistics import median
from urllib.request import urlopen
from zipfile import ZipFile

from PIL import Image

URL='https://pmc-oa-opendata.s3.amazonaws.com/PMC13490496.1/41392_2026_2815_MOESM1_ESM.docx'
DOC_SHA='9062820c6a98d1ee5af7bea0c6195fdab4fb49298b8be8901b1338e6bd8663c2'
IMG_SHA='65c279936dad7e8a9a8cb692083c26044aa6ddd42fb526c81f369d02ecc6c44b'
PUBLISHED={'weighted_precision':.881,'weighted_recall':.869,'weighted_f1':.875,'specificity':.923}

def source(local):
    if local is None:
        with urlopen(URL,timeout=80) as stream:
            raw=stream.read()
    else:
        raw=local.read_bytes()
    if sha256(raw).hexdigest()!=DOC_SHA: raise ValueError('Unexpected source DOCX')
    with ZipFile(BytesIO(raw)) as z: png=z.read('word/media/image14.png')
    if sha256(png).hexdigest()!=IMG_SHA: raise ValueError('Unexpected source image')
    return Image.open(BytesIO(png)).convert('RGB')

def terminal(img):
    assert img.size==(2902,1442)
    p=img.load()
    gray=(229,230,229)
    orange=(219,158,99)
    def grid(ylo,yhi):
        c=Counter({y:sum(p[x,y]==gray for x in range(2100,2794)) for y in range(ylo,yhi)})
        return median(y for y,n in c.items() if n==max(c.values()))
    y0=grid(1298,1307)
    y1=grid(822,830)
    yr=sorted({y for x in range(2779,2787) for y in range(1250,1285) if p[x,y]==orange})
    return {'y_precision_0':y0,'y_precision_1':y1,'orange_terminal_solid_rows':yr,
            'terminal_precision_raster_approx':(y0-median(yr))/(y0-y1)}

def metrics(tp,fn,fp,tn):
    prevalence=(tp+fn)/(tp+fn+fp+tn)
    rp=tp/(tp+fn)
    rn=tn/(tn+fp)
    pp=tp/(tp+fp)
    pn=tn/(tn+fn)
    f1p=2*tp/(2*tp+fn+fp)
    f1n=2*tn/(2*tn+fn+fp)
    return {'effective_positive_share':prevalence,'positive_recall':rp,'positive_precision':pp,
            'weighted_precision':prevalence*pp+(1-prevalence)*pn,
            'weighted_recall':prevalence*rp+(1-prevalence)*rn,
            'weighted_f1':prevalence*f1p+(1-prevalence)*f1n,'specificity':rn,
            'binary_roc_lower_bound':rp*rn,'binary_pr_lower_bound':.5*rp*pp}

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--supplement',type=Path)
    a=p.parse_args()
    witness={'tp':3226,'fn':58774,'fp':72226,'tn':865774}
    m=metrics(**witness)
    assert {k:round(m[k],3) for k in PUBLISHED}==PUBLISHED
    q=terminal(source(a.supplement))
    print(json.dumps({'source_url':URL,'source_sha256':DOC_SHA,'source_s14_png_sha256':IMG_SHA,
        'printed_s14_grade_iii_iv':{**PUBLISHED,'auroc':.564,'auprc':.081},
        'hypothetical_effective_matrix_ppm':witness,'calculated':m,
        's14_orange_pr_raster':q},indent=2))

if __name__=='__main__': main()
