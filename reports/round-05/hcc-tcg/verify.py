#!/usr/bin/env python3
"""Recalculate curve denominators and published cohort totals (aggregate output only).
Dependencies: rdata>=1.0, numpy>=2, openpyxl. Install in a suitable Python environment.
"""
import argparse, io, json, itertools, hashlib, math
from collections import Counter
from fractions import Fraction
from pathlib import Path
from urllib.request import urlopen
import numpy as np
import rdata
from openpyxl import load_workbook

GIT='https://raw.githubusercontent.com/nightkid03/HCC-TCG/c0a5023a80638fc91f655d162694cff083544920/'
PMC='https://pmc-oa-opendata.s3.amazonaws.com/PMC13147943.1/'
SUP='IMT2-5-e70123-s001.xlsx'
PANELS=['3B','3C','3D','3E','3F','3I','3J','3K','4B','4C','4D','4E','4F','4G','5D','5E','5F','5G','5H','5I']

def evidence(b,u):return {'url':u,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
def ratio(x):
    y=Fraction(float(x)).limit_denominator(300)
    if abs(float(x)-float(y))>1e-12:raise ValueError('Off individual-observation fraction grid')
    return y

def ranks(es,p2,n2):
    x,y,p,n=es
    ps=np.repeat(np.arange(len(y)-1),np.diff(np.rint(y*p).astype(int)))
    ns=np.repeat(np.arange(len(x)-1),np.diff(np.rint(x*n).astype(int)))
    W=(ps[:,None]<ns[None,:]).astype(int)*2+(ps[:,None]==ns[None,:])
    assert len(ps)==p and len(ns)==n
    lo=hi=None; pd=set()
    for keep in itertools.combinations(range(p),p2):
        c=np.sort(W[list(keep)].sum(axis=0));l=int(c[:n2].sum());h=int(c[-n2:].sum())
        lo=l if lo is None else min(lo,l);hi=h if hi is None else max(hi,h)
        if n2==n:pd.add(l)
    scale=2*p2*n2
    return {'if_baseline_scores_preserved_and_only_rows_removed':{'min':lo/scale,'max':hi/scale,'denominator_twice_pairs':scale,'all_attainable_when_no_negative_removal':[x/scale for x in sorted(pd)] if pd else None}}

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--source-dir',type=Path);ap.add_argument('--output',type=Path,default=Path('results.json'));a=ap.parse_args();
    def load(url,fn):return (a.source_dir/fn).read_bytes() if a.source_dir else urlopen(url,timeout=50).read()
    panels={};sources={};steps={}
    for s in PANELS:
        fn=f'Fig{s}.rds';url=GIT+f'Figure{s[0]}/'+fn;raw=load(url,fn);sources[s]=evidence(raw,url); f=rdata.read_rds(io.BytesIO(raw));
        if 'specificity' in f.columns:
            x,y=map(lambda k:f[k].to_numpy(),['specificity','sensitivity']);assert np.all(np.diff(x)>=0) and np.all(np.diff(y)>=0) and x[0]==y[0]==0 and x[-1]==y[-1]==1
            n=math.lcm(*[ratio(v).denominator for v in x]);p=math.lcm(*[ratio(v).denominator for v in y]);steps[s]=x,y,p,n
            panels[s]={'roc_auc':float(np.trapezoid(y,x)),'point_count':len(x),'positive_min_grid_n':p,'negative_min_grid_n':n}
        elif 'Precision' in f.columns:
            assert f['Recall'].iloc[0]==1
            v=ratio(f['Precision'].iloc[0]);panels[s]={'full_recall_precision_fraction':str(v),'point_count':len(f),'full_recall_precision':float(v)}
        else:panels[s]={'group_counts':{str(k):int(v) for k,v in f['Group'].value_counts().items()}}
    wb=load(PMC+SUP,SUP);assert hashlib.sha256(wb).hexdigest()=='46a490e738a36a2fc2699b0c041e91744e153a412effd46e04f521f7fb19f46f'; w=load_workbook(io.BytesIO(wb),read_only=True,data_only=True)
    s8=list(w['S8'].values)[4:]; c1=Counter((r[2].strip(),r[3].strip()) for r in s8 if r[2] and r[3]);c2=Counter(r[6].strip() for r in s8 if r[5] and r[6]);u,q=[set(str(r[c]).strip() for r in s8 if r[c]) for c in [0,5]]
    s7=list(w['S7'].iter_rows(max_col=5,values_only=True));analysis={}
    for key,lo,lp,hi,hp in [('Surgery+PD-1','4B','4C','5D','5E'),('Surgery+TACE','4D','4E','5F','5G'),('Surgery Only','4F','4G','5H','5I')]:
        pp,nn=steps[lo][2:];pp2,nn2=steps[hi][2:];N=pp+nn; r=Fraction(pp2,pp2+nn2);assert Fraction(pp,N)==Fraction(panels[lp]['full_recall_precision_fraction']) and r==Fraction(panels[hp]['full_recall_precision_fraction']);assert (pp,nn)==(c1[key,'Recurrence'],c1[key,'No Recurrence']);
        allowed=[m*(pp2+nn2) for m in range(1,N//(pp2+nn2)+1)];assert allowed==[pp2+nn2]
        analysis[key]={'baseline_panels':[lo,lp],'clinical_added_panels':[hi,hp],'base_source_positive_negative':[pp,nn],'clinical_added_source_positive_negative':[pp2,nn2],'clinical_added_total_compatible_with_stated_cohort_ceiling':allowed,'base_auc':panels[lo]['roc_auc'],'clinical_added_auc':panels[hi]['roc_auc'],**ranks(steps[lo],pp2,nn2)}
    z={'doi':'10.1002/imt2.70123','author_curves_and_figures':sources,'official_supplement':evidence(wb,PMC+SUP),'panels':panels,'same_label_clinical_comparisons':analysis,'cohort2':{'source_S3_group_headings':list(next(w['S3'].iter_rows(min_row=3,max_row=3,min_col=3,max_col=4,values_only=True))),'S8_group_counts':dict(c2),'S8_unique_nonblank_sample_ids_cohort1':len(u),'S8_unique_nonblank_sample_ids_cohort2':len(q),'S8_between_column_id_intersection_count':len(u&q),'fig3c_group_counts':panels['3C']['group_counts'],'fig3d_min_group_counts':[steps['3D'][2],steps['3D'][3]]},'CTR_vs_iCCA':{'S7_B12_C12':list(s7[11][1:3]),'fig3j_auc':panels['3J']['roc_auc']},'fraction_grid_rule':'Recover the smallest integers making every published FPR and TPR coordinate an integer count. For the Figure 5 curves, any common multiplier >=2 exceeds the corresponding stated full cohort; PR precision at recall 1 independently fixes the class fraction.'};a.output.write_text(json.dumps(z,indent=2)+'\n')
if __name__=='__main__':main()
