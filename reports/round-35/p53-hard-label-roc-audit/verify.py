#!/usr/bin/env python3
"""Check clinical research metrics without reporting specimen-level rows or predictions."""
import argparse
from collections import defaultdict
from hashlib import sha256
import io
import json
from pathlib import Path
import re
from urllib.parse import quote
from urllib.request import Request,urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import fitz
import numpy as np
from openpyxl import load_workbook
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.svm import SVC

S=json.loads(Path(__file__).with_name('sources.json').read_text())
G=['LUNG','BRCA','COAD','HNSC','STAD','UCEC','LIHC','Pan-cancer']


def download(url,post=False):
    with urlopen(Request(url,data=b'' if post else None,
                         headers={'User-Agent':'published-research-audit/1.0'}),timeout=90) as f:
        return f.read()


def inputs(folder):
    d={}
    for k,(url,h) in S['files'].items():
        if folder:b=(folder/k).read_bytes()
        elif k=='biocode.zip':
            cfg=S['biocode']
            t=json.loads(download(cfg['normal_public_token_url'],True))['result']['token']
            b=download(cfg['normal_public_file_url'].format(token=quote(t,safe='%')))
        else:b=download(url)
        assert sha256(b).hexdigest()==h,k
        d[k]=b
    return d


def workbook(z,k,data=True):
    return load_workbook(io.BytesIO(z.read(f'SupplementaryTable{k}-done.xlsx')),read_only=True,data_only=data)


def parse_tables(z):
    vals=list(workbook(z,3).active.values)
    fcs=list(workbook(z,3,False).active.values)
    v=defaultdict(list)
    g=None
    for i,r in enumerate(vals,1):
        if r[0] in G:g=r[0]
        if isinstance(r[1],int):
            assert all(isinstance(k,(int,float)) for k in r[2:7])
            v[g].append((i,*r[1:7]))
            assert not isinstance(fcs[i-1][6],str)
    assert list(v)==G and all(len(v[g])==10 for g in G)
    w=list(workbook(z,9).active.values)
    sizes={}
    g=None
    for r in w:
        if r[1] in G:g=r[1]
        if r[3] is None:continue
        a=re.search(r'Ntotal = (\d+)\. Npos = (\d+)\. Nneg = (\d+)',r[3])
        if a:sizes[g]=[int(x) for x in a.groups()]
        b=re.search(r'Ntrain = (\d+)\. Ntest = (\d+)',r[3])
        if b:sizes[g].extend(int(x) for x in b.groups())
    assert list(sizes)==G
    assert '5 equal-sized subsets' in w[27][3] and 'Ten-time hold-out' in w[47][3]
    return v,sizes


def report_acc(v,sizes):
    diag={}
    df={}
    for g,d in v.items():
        k,n0,n1,ntr,nt=sizes[g]
        assert n0+n1==ntr+nt==k
        nref=k//4
        tol=.000050001 if g in {'LUNG','BRCA'} else 0.00000005001
        # Ignore perfect values, which carry no denominator information.
        non=[r[3] for r in d if r[3]<1]
        compatible=[n for n in range(1,k+1) if all(abs(round(p*n)/n-p)<=tol for p in non)]
        near=[n for n in compatible if abs(n-k/4)<=2]
        diag[g]={'S3_n_iterations':len(d),'S9_n_total':k,'S9_n_test':nt,
                 'indicated_n_test_if_within_2_of_25pct':near if non else [],
                 'nonperfect_accuracy_rows':len(non),'reference_n_floor25pct':nref,
                 'accuracy_rows_matching_S9_n_test':sum(abs(round(r[3]*nt)/nt-r[3])<=tol for r in d),
                 'AUC_equals_recall_exactly':sum(r[5]==r[6] for r in d),
                 'AUC_equals_nonperfect_recall_exactly':sum(r[5]==r[6]<1 for r in d)}
        if g in {'LUNG','BRCA'}:
            hist=[]
            heads=(63,27) if g=='LUNG' else (33,28)
            for r in d:
                row,it,f,a,prec,rec,auc=r
                p,n=heads
                mats=[]
                for tp in range(1,p+1):
                    for tn in range(1,n+1):
                        fp,fn=n-tn,p-tp
                        mrec=(tp/p+tn/n)/2
                        mprec=(tp/(tp+fp)+tn/(tn+fn))/2
                        acc=(tp+tn)/(p+n)
                        mf=(2*tp/(2*tp+fp+fn)+2*tn/(2*tn+fp+fn))/2
                        if max(abs(j-k) for j,k in [(mrec,rec),(mprec,prec),(acc,a),(mf,f),(mrec,auc)])<=tol:
                            mats.append((tp,tn,fp,fn,mrec))
                assert len(mats)==1,(g,r,mats)
                tp,tn,fp,fn,ba=mats[0]
                hist.append({'xlsx_row':row,'iteration_one_based':it,
                    'TP_TN_FP_FN':[tp,tn,fp,fn],'hard_label_AUC':round(ba,9),
                    'sensitivity_positive_label':round(tp/p,9),'specificity':round(tn/n,9),
                    'continuous_AUC_min_max_same_confusion_bound':[round(tp*tn/(p*n),9),
                                             round(1-fn*fp/(p*n),9)]})
            df[g]=hist
    return diag,df


def curve_check(p,mats,rows):
    # Fig. 2K is made of filled outlines of strokes, not editable ROC polylines.
    d=p.get_drawings()
    g=[q for q in d if q['type']=='f' and len(q['items']) in (7,8)
       and 425.8<q['rect'].x0<426.2 and 325.1<q['rect'].y0<325.5
       and 511<q['rect'].x1<511.2 and 416<q['rect'].y1<416.3]
    assert len(g)==10
    labels=[]
    for v in p.get_text('blocks'):
        if not(450<v[0]<460 and 346<v[1]<418):continue
        for t in re.finditer(r'Iteration([0-9]) \(AUROC = (\d\.\d{3})',v[4]):
            labels.append([int(t[1]),float(t[2])])
    labels.sort()
    assert [i for i,a in labels]==list(range(10))
    assert [a for i,a in labels]==[round(x[-1],3) for x in rows]
    # The original tick centers determine the plot scale.
    x0,x1,y0,y1=426.289,511.064,416.124,325.610
    stroke_half_pt=.330
    summary=[]
    for j,(q,m) in enumerate(zip(g,mats)):
        assert all(x[0]=='l' for x in q['items'][:2])
        start,corner=q['items'][0][1:3]
        end=q['items'][1][2]
        assert abs(start.x-x0)<.4 and abs(start.y-y0)<.1
        assert abs(end.x-x1)<.022 and abs(end.y-y1)<.4
        fpr=(corner.x-stroke_half_pt-x0)/(x1-x0)
        tpr=(y0-(corner.y-stroke_half_pt))/(y0-y1)
        calc=[1-m['specificity'],m['sensitivity_positive_label']]
        e=max(abs(a-b) for a,b in zip([fpr,tpr],calc))
        assert e<.0005,(j,calc,fpr,tpr)
        summary.append({'figure_iteration_zero_based':j,'plot_kink_fpr_tpr':list(np.round([fpr,tpr],7)),
                        'confusion_kink_fpr_tpr':list(np.round(calc,7)),
                        'max_abs_rate_error':round(e,7),
                        'auc_legend':labels[j][1]})
    return summary


def code_audit(d,j):
    texts=[]
    for k in ['github.zip','biocode.zip']:
        with ZipFile(io.BytesIO(d[k])) as z:
            paths=[p for p in z.namelist() if p.endswith('/lib/pacmodule/svm.py')]
            assert len(paths)==1
            texts.append(z.read(paths[0]))
    assert texts[0]==texts[1] and sha256(texts[0]).hexdigest()==S['shared_svm_py_sha256']
    rows=texts[0].decode().splitlines()
    assert 'StratifiedKFold(n_splits = k)' in rows[284]
    assert '.predict_proba(X[test])' in rows[293]
    assert 'roc_curve(y[test], probas_[:, 1])' in rows[295]
    e={q.get('id'):''.join(q.itertext()).replace(' ','').replace('\n','') for q in j.findall('.//disp-formula')}
    assert 'TP+FN' in e['E2'] and 'TP+FP' in e['E3']
    return {'archives_function_identical':True,'ePage_source':'lib/pacmodule/svm.py:285–300',
            'ePage_roc_input':'predict_proba(X[test])[:,1]',
            'paper_recall_eq2':e['E2'],'paper_precision_eq3':e['E3']}


def full_scores(z):
    data=defaultdict(dict)
    r=workbook(z,2).active
    for sid,lab,*x,g in itertools_iter(r.values,3):
        assert sid not in data[g]
        data[g][sid]=np.array(x)
    sums={}
    for sh in list(workbook(z,4))[1:]:
        pan=sh.title.startswith('I_')
        g='Pan-cancer' if pan else sh.title.split('_',1)[1]
        rr=list(itertools_iter(sh.values,2 if pan else 3))
        train=[(q[0],q[2 if pan else 1]) for q in rr if q[0]]
        pred=[(q[4 if pan else 3],q[7 if pan else 5]) for q in rr if q[4 if pan else 3]]
        assert {a for a,b in train}.isdisjoint({a for a,b in pred})
        donor=lambda a: '-'.join(a.split('-')[:3])
        shared=len({donor(a) for a,b in train}&{donor(a) for a,b in pred})
        x=np.stack([data[g][a] for a,b in train])
        y=np.array(['/Truncating' in b for a,b in train],int)
        q=np.stack([data[g][a] for a,b in pred])
        truth=np.array([b=='pRF' for a,b in pred])
        rerun={}
        for c in [1,10]:
            cl=SVC(C=c,kernel='linear',gamma='auto').fit(x,y)
            yy=cl.predict(q)
            rerun[str(c)]={'same_predicted_label':int(np.sum(yy==truth)),'pRF_count':int(yy.sum())}
        aucs=[]
        for tr,te in StratifiedKFold(5).split(x,y):
            cl=SVC(C=10,kernel='linear',gamma='auto').fit(x[tr],y[tr])
            aucs.append([roc_auc_score(y[te],cl.decision_function(x[te])),
                         roc_auc_score(y[te],cl.predict(x[te]))])
        sums[g]={'n_reference_NT_or_TM':len(train),'n_target_WT_or_MM':len(pred),
                 'reference_and_target_shared_donor_keys':shared,
                 'full_reference_fit':rerun,'separate_fixed_CES_5fold_mean_margin_and_hard_AUC':list(np.round(np.mean(aucs,axis=0),9))}
    return sums


def itertools_iter(a,n):
    import itertools
    return itertools.islice(a,n,None)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-dir',type=Path)
    d=inputs(parser.parse_args().source_dir)
    z=ZipFile(io.BytesIO(d['supplement.zip']))
    j=ET.fromstring(d['article.xml'])
    p=fitz.open(stream=d['article.pdf'],filetype='pdf')
    data,sizes=parse_tables(z)
    a,b=report_acc(data,sizes)
    fig=curve_check(p[4],b['LUNG'],data['LUNG'])
    out={'doi':S['doi'],'supplement_s3_counts':a,'lung_and_brca_macro_metric_confusions':b,
         'figure_2k_ROC_vector_kinks':fig,'official_code_check':code_audit(d,j),
         'specimen_table_and_fixed_feature_reproduction':full_scores(z)}
    print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))

if __name__=='__main__':
    main()
