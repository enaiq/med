#!/usr/bin/env python3
"""Aggregate-only interpublication serum ROC source reconstruction in CCA."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal, ROUND_HALF_UP
import hashlib
import importlib.util
import json
from pathlib import Path
from unicodedata import normalize
import urllib.request
import xml.etree.ElementTree as ET

import numpy as np
from openpyxl import load_workbook
from scipy.stats import norm, rankdata

HERE=Path(__file__).resolve().parent
MAIN=HERE.parent/'icca-dong-validation-overlap'/'verify.py'
FIELDS={
  'Fu-iCCA':{'CEA':'CEA, carcinoembryonic antigen (μg/L)',
             'CA19-9':'CA19-9, carbohydrate antigen 19-9 (U/mL)'},
  'HRA004766':{'CEA':'CEA (ng/mL)','CA19-9':'CA19-9 (U/mL)'},
}
PRINTED_AUC={'Fu-iCCA':{'CEA':.773,'CA19-9':.797},'HRA004766':{'CEA':.836,'CA19-9':.700}}


def read_inputs(cache,offline):
    cache.mkdir(parents=True,exist_ok=True)
    def read(q):
        key,s=q
        p=cache/s['file']
        if not p.exists():
            if offline: raise FileNotFoundError(p)
            tmp=p.with_suffix(p.suffix+'.part')
            req=urllib.request.Request(s['url'],headers={'User-Agent':'PublishedAggregateDataAudit/1.0'})
            with urllib.request.urlopen(req,timeout=90) as r,tmp.open('wb') as w:
                while data:=r.read(2**20):w.write(data)
            tmp.replace(p)
        with p.open('rb') as f:
            if hashlib.file_digest(f,'sha256').hexdigest()!=s['sha256']:
                raise ValueError(f'Source changed {p.name}')
        return key,p
    cfg=json.loads((HERE/'sources-addon.json').read_text())
    with ThreadPoolExecutor(max_workers=3) as pool:
        return dict(pool.map(read,cfg.items()))


def read_cutoffs(p):
    w=load_workbook(p,read_only=True,data_only=True)
    it=iter(w['Table S7I'].values)
    assert next(it)[:5]==('Cohort','Gene','Type','Cut-off','Sensitivity%')
    z={g:{} for g in FIELDS}
    for row in it:
        if row[0] in z and row[2]=='Serum biomarker':
            raw=row[3]
            v=''.join(c for c in raw.split('U')[0].split('ng')[0] if c.isdigit() or c=='.')
            z[row[0]][row[1]]={'cutoff':float(v),'sensitivity':row[4],'specificity':row[6],
                                'sensitivity_CI':row[5],'specificity_CI':row[7]}
    assert [len(a) for a in z.values()]==[2,2]
    w.close()
    return z


def read_groups(p):
    w=load_workbook(p,read_only=True,data_only=True)
    v=list(w['Table S4A'].values);w.close()
    assert [v[0][i] for i in (0,2,5,8)]==['Fu-iCCA cohort','HRA004766 cohort','OEP002768 cohort','GSE89749 cohort']
    u=[(x[0],x[1]) for x in v[2:] if isinstance(x[0],int)]
    z=[(x[3],x[4]) for x in v[2:] if isinstance(x[2],int)]
    groups={'Fu-iCCA':dict(u),'HRA004766':dict(z)}
    assert len(groups['Fu-iCCA'])==len(u)==255 and len(groups['HRA004766'])==len(z)==116
    other={v[0][i]:sum(q[i] is not None for q in v[2:]) for i in (5,8)}
    return groups,other


def scalar(x,mode):
    if isinstance(x,(int,float)) and not isinstance(x,bool):return float(x)
    if not isinstance(x,str):return np.nan
    v=normalize('NFKC',x).strip().replace(',','')
    try:
        if v.startswith('<'):
            return float(v[1:])*(.5 if mode=='half_lower' else 1.)
        if v.startswith('>'):
            return float(v[1:])*(1.01 if mode=='half_lower' else 1.)
        return float(v)
    except ValueError:return np.nan


def wilson(k,n):
    z=norm.ppf(.975);p=k/n
    center=(p+z*z/2/n)/(1+z*z/n)
    delta=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
    return [float(center-delta),float(center+delta)]


def rate_round(k,n):
    return float((Decimal(100)*k/n).quantize(Decimal('.01'),rounding=ROUND_HALF_UP))


def measure(v,y,cut):
    x=np.array(v,float);Y=np.array(y,bool);ok=np.isfinite(x)
    x=x[ok];Y=Y[ok];N=int(Y.sum());K=len(x)-N
    tp=int(np.sum(Y&(x>cut)));tn=int(np.sum(~Y&(x<=cut)))
    auc=float((rankdata(x,method='average')[Y].sum()-N*(N+1)/2)/(N*K))
    return {'positive_n':N,'negative_n':K,'true_pos':tp,'true_neg':tn,
            'sensitivity_percent_rounded':rate_round(tp,N),'specificity_percent_rounded':rate_round(tn,K),
            'sensitivity_wilson95':wilson(tp,N),'specificity_wilson95':wilson(tn,K),'AUC':auc}


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path,default=HERE/'source_cache')
    p.add_argument('--downstream-cache',type=Path)
    p.add_argument('--offline',action='store_true')
    opt=p.parse_args()
    sp=importlib.util.spec_from_file_location('base_r57',MAIN)
    base=importlib.util.module_from_spec(sp);sp.loader.exec_module(base)
    original=base.read_inputs(opt.cache,opt.offline)
    newer=read_inputs(opt.downstream_cache or opt.cache/'downstream',opt.offline)
    t=ET.parse(newer['article_xml'])
    assert any(e.get('pub-id-type')=='doi' and e.text=='10.1016/j.xcrm.2026.102708' for e in t.iter('article-id'))
    text=' '.join(' '.join(''.join(q.itertext()).split()) for q in t.iter('p'))
    assert 'four cohorts (n = 536)' in text
    assert '0.773 and 0.797 in the Fu-iCCA cohort and 0.836 and 0.700 in the HRA004766 cohort' in text
    L=load_workbook(original['Liu_tables'],read_only=True,data_only=True)
    R=load_workbook(original['Dong_tables'],read_only=True,data_only=True)
    l=base.variants(base.rows(L,'Supplementary Table S12'),'Tumor_Sample_Barcode','Chromosome','HUGO_Symbol','Site','Variant_Classification','Missense_Mutation')
    r=base.variants(base.rows(R,'S1B. WES mutations'),'Sample_ID','Chromosome','Gene','HGVSp','Mutation_Type','missense_variant')
    cross,_=base.match_summary(l,r)
    assert len(cross)==9
    lc=base.rows(L,'Supplementary Table S1');rc=base.rows(R,'S1A. Clinical info')
    lia={a['Seq ID']:a for a in lc if isinstance(a['Patient ID'],int) and isinstance(a['Seq ID'],str) and a['Seq ID'].startswith('T')}
    doa={int(a['Patient_ID']):a for a in rc if str(a['Patient_ID']).isdigit()}
    L.close();R.close()
    g,others=read_groups(newer['classification_S4'])
    fu=g['Fu-iCCA'];hra=g['HRA004766']
    ok=[(l,r) for l,r,*_ in cross if l in hra and r in fu]
    assert len(ok)==8
    assert all(lia[z[0]]['Patient ID']==z[1] for z in
               [(u[3],u[2]) for u in list(load_workbook(newer['classification_S4'],read_only=True,data_only=True)['Table S4A'].values)[2:] if isinstance(u[2],int)])
    fu_set={r for l,r in ok};hra_set={l for l,r in ok}
    published=read_cutoffs(newer['thresholds_S7'])
    result={};models={}
    for cohort,sub in g.items():
        D=doa if cohort=='Fu-iCCA' else lia
        rep=fu_set if cohort=='Fu-iCCA' else hra_set
        result[cohort]={};models[cohort]={}
        for marker,f in FIELDS[cohort].items():
            line=published[cohort][marker];cut=line['cutoff']
            V={j:scalar(D[j][f],'bound') for j in sub};y=[u=='SI' for u in sub.values()]
            full=measure(list(V.values()),y,cut)
            pc=' to '.join(f'{v*100:.2f}%' for v in full['sensitivity_wilson95'])
            nc=' to '.join(f'{v*100:.2f}%' for v in full['specificity_wilson95'])
            assert (full['sensitivity_percent_rounded'],full['specificity_percent_rounded'],pc,nc)==(
                line['sensitivity'],line['specificity'],line['sensitivity_CI'],line['specificity_CI'])
            if (cohort,marker)!=('HRA004766','CEA'):
                assert round(full['AUC'],3)==PRINTED_AUC[cohort][marker]
            else:
                assert abs(full['AUC']-.836)<.001
            alt=measure([scalar(D[j][f],'half_lower') for j in sub],y,cut)
            subset=[j for j in sub if j not in rep]
            omit=measure([V[j] for j in subset],[sub[j]=='SI' for j in subset],cut)
            result[cohort][marker]={'printed_AUC':PRINTED_AUC[cohort][marker],
                'printed_cutoff_and_rates':line,'full_observed_min_bound_encoding':full,
                'alternate_limit_encoding_full_AUC':alt['AUC'],
                'shared_case_rows_with_finite_measurement_n':int(sum(np.isfinite(V[j]) for j in rep)),
                'within_cohort_excluding_all_loci_overlap_sensitivity':omit,
                'ties_as_half_and_threshold_strictly_above':True}
            models[cohort][marker]=V
    both={}
    for marker in ('CEA','CA19-9'):
        a=models['HRA004766'][marker];b=models['Fu-iCCA'][marker]
        q=[(a[l],b[r]) for l,r in ok if np.isfinite(a[l]) and np.isfinite(b[r])]
        both[marker]={'matched_rows_finite_both_sides_n':len(q),
                      'matched_score_numerically_equal_n':int(sum(np.isclose(x,y,atol=1e-8,rtol=0) for x,y in q))}
    assert all(m['matched_rows_finite_both_sides_n']==m['matched_score_numerically_equal_n']==7 for m in both.values())
    n=sum(len(c) for c in g.values())+sum(others.values())
    assert n==536

    print(json.dumps({'cohort_entries':{**{a:len(b) for a,b in g.items()},**others},
        'published_four_cohorts_n':n,'known_source_overlap_in_both_S4A_columns_n':len(ok),
        'upper_bound_distinct_lineages_across_536_after_only_known_overlap':n-len(ok),
        'known_overlap_five_class_label_agreement_n':sum(hra[l]==fu[r] for l,r in ok),
        'known_overlap_SI_vs_rest_label_agreement_n':sum((hra[l]=='SI')==(fu[r]=='SI') for l,r in ok),
        'matching_serum_scores':both,'serum_ROC_aggregate':result},indent=2))

if __name__=='__main__':
    main()
