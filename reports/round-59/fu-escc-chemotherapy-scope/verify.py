#!/usr/bin/env python3
"""Feasible integer tables from printed aggregate recurrence figures."""
import argparse
from fractions import Fraction
from hashlib import file_digest, sha256
from pathlib import Path
import json
from urllib.request import urlopen
from zipfile import ZipFile
import xml.etree.ElementTree as ET

BASE='https://pmc-oa-opendata.s3.amazonaws.com/PMC12267757.1/'
HERE=Path(__file__).resolve().parent

def validate(a, cfg):
    a.cache.mkdir(parents=True,exist_ok=True)
    out={}
    for k,x in cfg['sources'].items():
        p=a.cache/x['file']
        if not p.exists():
            if a.offline:raise FileNotFoundError(p)
            tmp=p.with_suffix(p.suffix+'.part')
            with urlopen(BASE+x['file'],timeout=70) as src, tmp.open('wb') as dst:
                while buf:=src.read(1024*1024):dst.write(buf)
            tmp.replace(p)
        with p.open('rb') as f:
            if file_digest(f,'sha256').hexdigest()!=x['sha256']:raise ValueError(p)
        txt=''
        if x.get('image'):
            with ZipFile(p) as z:
                assert sha256(z.read(x['image'])).hexdigest()==x['image_sha256']
                root=ET.fromstring(z.read('word/document.xml'))
                txt=''.join(root.itertext())
        out[k]=txt
    assert 'Post-chemotherapy recurrence rates in patients (n=82)' in out['supplement']
    return out

def same_rnd(r,n,k):
    return (2*k-1)*n<=200*r<(2*k+1)*n

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path,default=HERE/'cache')
    p.add_argument('--offline',action='store_true')
    a=p.parse_args()
    cfg=json.loads((HERE/'sources.json').read_text())
    validate(a,cfg)
    nH,nL=cfg['transcription']['full_group_n_high_low']
    pH,pL=cfg['transcription']['full_group_recurrence_percentage_high_low']
    cH,cL=cfg['transcription']['chemotherapy_recurrence_percentage_high_low']
    nC=cfg['transcription']['chemotherapy_n']
    yH,=[x for x in range(nH+1) if same_rnd(x,nH,pH)]
    yL,=[x for x in range(nL+1) if same_rnd(x,nL,pL)]
    out=[]; inter=[]
    for c_nh in range(1,nC):
        c_nl=nC-c_nh
        u_nh,u_nl=nH-c_nh,nL-c_nl
        if min(u_nh,u_nl)<1:continue
        for c_h in range(min(c_nh,yH)+1):
            if not same_rnd(c_h,c_nh,cH):continue
            for c_l in range(min(c_nl,yL)+1):
                if not same_rnd(c_l,c_nl,cL):continue
                u_h,u_l=yH-c_h,yL-c_l
                if not (0<=u_h<=u_nh and 0<=u_l<=u_nl):continue
                fc_h,fc_l=Fraction(c_h,c_nh),Fraction(c_l,c_nl)
                fu_h,fu_l=Fraction(u_h,u_nh),Fraction(u_l,u_nl)
                i=100*((fc_h-fu_h)-(fc_l-fu_l))
                inter.append(i)
                out.append({'chemo_high_recur_total':[c_h,c_nh],'chemo_low_recur_total':[c_l,c_nl],
                            'no_chemo_high_recur_total':[u_h,u_nh],'no_chemo_low_recur_total':[u_l,u_nl],
                            'chemo_minus_no_chemo_RD_high_pp':float(100*(fc_h-fu_h)),
                            'chemo_minus_no_chemo_RD_low_pp':float(100*(fc_l-fu_l)),
                            'additive_interaction_pp':float(i),
                            'high_minus_low_in_no_chemo_pp':float(100*(fu_h-fu_l))})
    assert len(out)==8 and min(inter)<0<max(inter)
    assert all(r['high_minus_low_in_no_chemo_pp']<0 for r in out)
    print(json.dumps({'printed_inputs':cfg['transcription'],
                       'all_patients_high_low_events':[yH,yL],
                       'candidate_tables':len(out),'raw_additive_interaction_minmax_pp':[float(min(inter)),float(max(inter))],
                       'mutually_compatible_aggregate_tables':out},indent=2))

if __name__=='__main__':main()
