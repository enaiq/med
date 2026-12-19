#!/usr/bin/env python3
"""Check the empirical ROC AUC's finite denominator and threshold bounds."""
import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re
from urllib.request import Request,urlopen
from zipfile import ZipFile

import fitz
from openpyxl import load_workbook

S=json.loads(Path(__file__).with_name('ranking-sources.json').read_text())
N={'COAD':24,'HNSC':51,'STAD':26,'UCEC':21,'Pan-cancer':333}
TOL=0.00000005005 # Seven decimal places; includes half unit and modest float allowance.


def ne(a,b):
    return abs(float(a)-float(b))>TOL


def mat(n,f1,accuracy,precision,recall):
    e=round(n*(1-accuracy))
    assert not ne(Fraction(n-e,n),accuracy)
    solutions=[]
    for fp in range(e+1):
        fn=e-fp
        for tp in range(1,n-e+1):
            tn=n-e-tp
            if not tp+fn or not (tn+fp):continue
            vals=[Fraction(tp,tp+fp),Fraction(tp,tp+fn),
                  (Fraction(2*tp,2*tp+fp+fn)+Fraction(2*tn,2*tn+fp+fn))/2]
            if not any(ne(m,a) for m,a in zip(vals,[precision,recall,f1])):
                solutions.append([tp,tn,fp,fn])
    return solutions


def check(x,auc):
    tp,tn,fp,fn=x
    comparisons=(tp+fn)*(tn+fp)
    min_auc=Fraction(tp*tn,comparisons)
    max_auc=1-Fraction(fp*fn,comparisons)
    grid_denom=2*comparisons
    m=round(auc*grid_denom)
    return {'confusion_matrix_TP_TN_FP_FN':x,'positive_negative_pair_count':comparisons,
            'threshold_AUC_bound':[[min_auc.numerator,min_auc.denominator],
                                   [max_auc.numerator,max_auc.denominator]],
            'on_ordinary_empirical_AUC_grid':not ne(Fraction(m,grid_denom),auc),
            'within_threshold_bounds':float(min_auc)-TOL<=auc<=float(max_auc)+TOL,
            'continuous_grid_nearest':str(Fraction(m,grid_denom)),
            'distance_from_nearest_grid':round(abs(auc-m/grid_denom),10)}


def pan_curve(z, findings):
    b=z.read('SupFig4.pdf')
    assert sha256(b).hexdigest()==S['supplement']['pan_cancer_figure_sha256']
    d=fitz.open(stream=b,filetype='pdf')
    assert len(d)==1
    p=d[0]
    w=p.get_text()
    labels=[(int(i),float(a)) for i,a in re.findall(r'Iteration([0-9]) \(AUC = ([0-9]\.[0-9]+)\)',w)]
    assert [i for i,a in labels]==list(range(10))
    curves=[]
    for l in p.get_cdrawings():
        if l['type']!='s' or len(l['items'])!=2: continue
        x0,y0,x1,y1=l['rect']
        if not(371.35<x0<371.45 and 71.20<y0<71.35 and 549.60<x1<549.75 and 249.3<y1<249.55):
            continue
        curves.append(l)
    assert len(curves)==10
    r=[]
    for j,(c,v) in enumerate(zip(curves,findings)):
        lower,kink,last=c['items'][0][1],c['items'][0][2],c['items'][1][2]
        assert c['items'][0][0]==c['items'][1][0]=='l' and c['items'][1][1]==kink
        x=(kink[0]-lower[0])/(last[0]-lower[0])
        y=(lower[1]-kink[1])/(lower[1]-last[1])
        tp,tn,fp,fn=v['confusion_matrix_TP_TN_FP_FN']
        xf=Fraction(fn,tp+fn)
        yf=Fraction(tn,tn+fp)
        ex=max(abs(float(xf)-x),abs(float(yf)-y))
        assert ex<.00015 and labels[j][1]==round(v['printed_auc'],4)
        hard=(1-xf+yf)/2
        r.append({'iteration_one_based':j+1,'xlsx_row':v['xlsx_row'],
                  'plot_kink_FPR_TPR':[round(x,9),round(y,9)],
                  'matrix_kink_FPR_TPR':[round(float(xf),9),round(float(yf),9)],
                  'max_plot_rate_deviation':round(ex,9),
                  'plot_geometric_AUC':round((1-x+y)/2,9),
                  'matrix_binary_AUC':round(float(hard),9),
                  'printed_auc':v['printed_auc'],
                  'printed_minus_hard_AUC':round(v['printed_auc']-float(hard),9)})
    return {'rows':r,'mean_plotted_auc':round(sum(x['plot_geometric_AUC'] for x in r)/len(r),9),
            'mean_printed_auc':round(sum(x['printed_auc'] for x in r)/len(r),9),
            'printed_minus_hard_AUC_minmax':[min(x['printed_minus_hard_AUC'] for x in r),
                                           max(x['printed_minus_hard_AUC'] for x in r)]}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source-zip',type=Path)
    args=ap.parse_args()
    if args.source_zip: raw=args.source_zip.read_bytes()
    else:
        with urlopen(Request(S['supplement']['url'],
                             headers={'User-Agent':'published-research-audit/1.0'}),timeout=90) as f:
            raw=f.read()
    assert sha256(raw).hexdigest()==S['supplement']['sha256']
    z=ZipFile(BytesIO(raw))
    w=load_workbook(BytesIO(z.read('SupplementaryTable3-done.xlsx')),read_only=True,data_only=True)
    findings=defaultdict(list)
    g=None
    for i,r in enumerate(w.active.values,1):
        if r[0] is not None:g=r[0]
        if g not in N or not isinstance(r[1],int) or r[3]==1:continue
        f,a,p,re,au=r[2:7]
        x=mat(N[g],f,a,p,re)
        assert len(x)==1,(g,i,x)
        findings[g].append({'xlsx_row':i,'iteration':r[1],'printed_auc':au,**check(x[0],au)})
    result={'test_size_inferred_from_accuracy':N,'n_nonperfect_classification_rows':sum(map(len,findings.values())),
            'n_outside_bounds':sum(not k['within_threshold_bounds'] for g in findings.values() for k in g),
            'n_off_empirical_grid':sum(not k['on_ordinary_empirical_AUC_grid'] for g in findings.values() for k in g),
            'outside_bounds_ids': {g:[v['xlsx_row'] for v in x if not v['within_threshold_bounds']]
                                   for g,x in findings.items()},
            'off_grid_ids': {g:[v['xlsx_row'] for v in x if not v['on_ordinary_empirical_AUC_grid']]
                                   for g,x in findings.items()},
            'rows':findings, 'pan_cancer_figure_S4B':pan_curve(z,findings['Pan-cancer'])}
    print(json.dumps(result,ensure_ascii=False,indent=2,sort_keys=True))

if __name__=='__main__':
    main()
