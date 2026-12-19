#!/usr/bin/env python3
"""Check stated official-fold denominators against the published ExpiScore Table 9."""
import argparse
import csv
from fractions import Fraction
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import sys
import urllib.request
import zipfile
sys.dont_write_bytecode=True
from importlib.util import module_from_spec,spec_from_file_location

s=spec_from_file_location('fold_checks',Path(__file__).with_name('verify-folds.py'))
fold_checks=module_from_spec(s);s.loader.exec_module(fold_checks)
ARTICLE='https://www.frontiersin.org/journals/imaging/articles/10.3389/fimag.2026.1846414/full'
MIRROR='https://api.kaggle.com/v1/datasets/download/ambarish/breakhis/Folds.csv'
KEYS=('accuracy','F1','AUC','sensitivity','specificity')
# Source: Table 9, printed decimals. Imperfect AUC recovery is not attempted from confusion counts.
TABLE=[
  ('0.8881','0.9184','0.9579','0.9647','0.7440'),
  ('0.8847','0.9164','0.9550','0.9041','0.8398'),
  ('0.9212','0.9434','0.9726','0.9405','0.8766'),
  ('0.8744','0.9045','0.9460','0.9109','0.8053'),
  ('0.9124','0.9332','0.9678','0.9374','0.8654')
]

def fetch(url,max_size):
    r=urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0'})
    with urllib.request.urlopen(r,timeout=80) as f:
        body=f.read(max_size+1)
    assert len(body)<=max_size
    return body

def pairs(s,n):
    target=Fraction(s)
    half=Fraction(1,20000)
    return [k for k in range(n+1) if abs(Fraction(k,n)-target)<=half]

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--source-dir',type=Path)
    p.add_argument('--official-comparison-mirror',type=Path,
                   help='optional local public copy of Kaggle Folds.csv; never printed at row level')
    p.add_argument('--fetch-mirror',action='store_true')
    args=p.parse_args()
    if args.source_dir:
        b=(args.source_dir/'mkfold-source.tar.gz').read_bytes()
    else:
        b=fetch(fold_checks.FOLD_URL,1<<20)
    src=fold_checks.raw_folds(b)
    out={'article':ARTICLE,'paper_snapshot_PDF_sha256':'8517a7b3e14bc951b655e2f72234691e8ca5ab10f6a62a42b69e25e14f521505','fold_archive':{
         'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'url':fold_checks.FOLD_URL}}
    if args.official_comparison_mirror or args.fetch_mirror:
        bm=(args.official_comparison_mirror.read_bytes() if args.official_comparison_mirror
            else fetch(MIRROR,10<<20))
        bm_original=bm
        if zipfile.is_zipfile(io.BytesIO(bm)):
            with zipfile.ZipFile(io.BytesIO(bm)) as z:
                name=next(x for x in z.namelist() if PurePosixPath(x).name=='Folds.csv')
                bm=z.read(name)
        cr=csv.DictReader(io.StringIO(bm.decode('utf-8-sig')))
        assert {'fold','mag','grp','filename'}<=set(cr.fieldnames)
        other={i:{} for i in range(1,6)}
        for r in cr:
            n=PurePosixPath(r['filename'].replace('\\','/')).name
            i=int(r['fold'])
            assert n not in other[i] and fold_checks.decode(n)[4]==int(r['mag'])
            other[i][n]=r['grp']
        out['Kaggle_Folds_csv']={'sha256':hashlib.sha256(bm).hexdigest(),'bytes':len(bm),'download_SHA256':hashlib.sha256(bm_original).hexdigest(),'url':MIRROR,
                               'folds_same_as_original_raw_manifests':sum(other[i]==src[i] for i in src),
                               'matching_fold_rows':sum(sum(src[i].get(k)==x for k,x in other[i].items()) for i in src)}
    rs={}
    for i in sorted(src):
        printed=dict(zip(KEYS,TABLE[i-1]))
        f=src[i]
        rr=fold_checks.cross_role(f)
        d=rr['image_count_by_role_and_class']
        m=sum(v['test']['M'] for v in d.values())
        b=sum(v['test']['B'] for v in d.values())
        n=b+m
        k=sum(g['test'] for g in rr['image_rows_for_catalog_keys_in_both_roles'].values())
        acc=pairs(printed['accuracy'],n)
        sa=pairs(printed['sensitivity'],m)
        sb=pairs(printed['specificity'],b)
        matches=[[tp,m-tp,b-tn,tn] for tp in sa for tn in sb
                 if tp+tn in acc and abs(Fraction(2*tp,m+tp+b-tn)-Fraction(printed['F1']))<=Fraction(1,20000)]
        rec={'table_9_printed':printed,'M_B_test_counts':[m,b],
             'n_test':n,'matrix_TP_FN_FP_TN_possibilities':matches,'test_rows_with_shared_catalog_key':k}
        if len(matches)==1:
            tp,fn,fp,tn=matches[0]
            min_removed_correct=max(0,k-fn)
            max_removed_correct=min(k,tp)
            rec['delete_exposed_positive_rows_fixed_predictions_accuracy_interval']=[
                 (tp+tn-max_removed_correct)/(n-k),(tp+tn-min_removed_correct)/(n-k)]
        rs[i]=rec
    out['folds']=rs
    print(json.dumps(out,indent=2,ensure_ascii=False,sort_keys=True))

if __name__=='__main__':main()
