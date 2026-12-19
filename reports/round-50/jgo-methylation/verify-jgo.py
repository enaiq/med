#!/usr/bin/env python3
"""Recompute available-probe score on a processed GEO source subcohort."""
import csv,gzip,hashlib,json,math,sys
from pathlib import Path
from collections import Counter

import numpy as np
from scipy.stats import rankdata
p=Path(sys.argv[1]); geo=p/'GSE49149.matrix.gz'
coef={'cg10547050':-10.86,'cg08823209':-10.38,'cg03306374':7.18,'cg09568464':12.02}
def obtain(fn):
    meta={}; val={}; probes=tuple(coef)
    with gzip.open(fn,'rt') as fp:
        for line in fp:
            if line.startswith('!series_matrix_table_begin'):break
            if line.startswith(('!Sample_geo_accession','!Sample_source_name_ch1')):
                row=next(csv.reader([line],delimiter='\t')); meta[row[0]]=row[1:]
        ids=next(csv.reader([next(fp)],delimiter='\t'))[1:]
        assert ids==meta['!Sample_geo_accession']
        for line in fp:
            if line.startswith('!series_matrix_table_end'):break
            key,_,row=line.partition('\t')
            key=key.strip('"')
            if key in coef:
                val[key]=[float(x) if x.strip().strip('"') not in ('','NA','NaN','null') else float('nan') for x in next(csv.reader([row],delimiter='\t'))]
                if len(val)==len(coef):break
    assert len(val)>0 and all(len(y)==len(ids) for y in val.values())
    present=[q for q in probes if q in val]
    return np.array(meta['!Sample_source_name_ch1']),np.array([val[q] for q in present],dtype=float).T,present
def auc(s,y):
    u=rankdata(s)[y].sum()-np.sum(y)*(np.sum(y)+1)/2
    return float(u/(np.sum(y)*np.sum(~y)))
def sha(f):
    with f.open('rb') as ff:return hashlib.file_digest(ff,'sha256').hexdigest()
lab,x,present=obtain(geo); assert set(lab)=={'Tumor','Adjacent'}
keep=np.isfinite(x).all(axis=1); y=lab[keep]=='Tumor'; xa=x[keep]
raw=xa@np.array([coef[k] for k in present])
neg=raw[~y]; pos=raw[y]
cmp=(pos[:,None]>neg[None,:]).sum(); eq=(pos[:,None]==neg[None,:]).sum()
A=auc(raw,y)
# Independent records would be needed to interpret sampling, so report point estimates only.
ft=[222,18]; fv=[223,17]; tc=[184,10]
assert [a+b for a,b in zip(ft,fv)]==[184+261,10+25]
limits={g:[u-t for t,u in zip(tc,v)] for g,v in [('training',ft),('validation',fv)]}
# Report the exact empirical pair-equivalent ranking-loss interval implied by rounding.
def losses(P,N,A):
    Q=int(round(A*1000)); total=P*N
    return [i for i in range(2*total+1) if (2*Q-1)*total <= (2*total-i)*1000 < (2*Q+1)*total]
res={'source_file_sha256':sha(geo),'source_article_pdf_sha256':sha(p/'jgo-original.pdf'),
 'original_DMR_supplement_workbook_sha256':sha(p/'jgo-tables.xls'),
 'validation_minimum_icgc_by_class_under_original_totals':limits,'available_assay_record_types':dict(Counter(lab)),
 'complete_tumor_records':int(y.sum()),'complete_adjacent_records':int((~y).sum()),
 'article_coefficients_fixed':coef,'GSE49149_available_probe_score_auc':round(A,10),'GSE49149_probes_present':present,'GSE49149_probes_absent':sorted(set(coef)-set(present)),
 'pair_order_counts':{'tumor_higher':int(cmp),'tie':int(eq),'pairs':int(len(pos)*len(neg))},
 'individual_probe_auc_in_fixed_coefficient_direction':{
    k:round(auc(v*math.copysign(1,coef[k]),y),10) for k,v in zip(present,xa.T)},
 'reported_article_before_split':{'kind':'combined_all_labeled_DMR_screen_then_internal_split','TCGA_tumor_normal':[184,10],
    'ICGC_tumor_normal':[261,25],'training_tumor_normal':[222,18],'validation_tumor_normal':[223,17],
    'Fig4D_AUC_training_validation':[.984,.988],
    'training_loss_in_half_pairs_range':[min(losses(222,18,.984)),max(losses(222,18,.984))],
    'validation_loss_in_half_pairs_range':[min(losses(223,17,.988)),max(losses(223,17,.988))]},
 'interpretation':'Fixed published coefficients for available probes on a related public processed source subcohort; only a partial score if any probe is absent. Published ComBat fit and train/test memberships are not re-created.'}
print(json.dumps(res,indent=2,sort_keys=True))
