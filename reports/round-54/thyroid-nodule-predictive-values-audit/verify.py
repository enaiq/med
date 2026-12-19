#!/usr/bin/env python3
"""Replay aggregate nodule classification, Table S4 transpositions, and Wilson denominator audit."""
import argparse
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
import re
import urllib.request
import xml.etree.ElementTree as ET

import fitz
import numpy as np
import openpyxl
from scipy.stats import rankdata

HERE=Path(__file__).resolve().parent
COHORTS=['Discovery','Retrospective_Test','Prospective_Test','Bethesda_III+IV','Bethesda_III','Bethesda_IV']
GROUP_N=[579,288,294,74,52,22]
AUC_2={'Discovery':.94,'Retrospective_Test':.94,'Prospective_Test':.93,'Bethesda_III+IV':.89}
PCT=['Prevalence','Sensitivity','Specificity','PPV','NPV','Accuracy']
ORIGINAL_COUNTS=['Total nodules','Malignant nodules','Benign nodules','Predict M/M','Predict B/B']


def inputs(folder,offline):
    folder.mkdir(parents=True,exist_ok=True)
    o={}
    for key,rec in json.loads((HERE/'sources.json').read_text())['replay'].items():
        p=folder/rec['file']
        if not p.exists():
            if offline:
                raise FileNotFoundError(p)
            tmp=p.with_suffix(p.suffix+'.part')
            req=urllib.request.Request(rec['url'],headers={'User-Agent':'MedAggregateAudit/1.0'})
            with urllib.request.urlopen(req,timeout=90) as src,tmp.open('wb') as dest:
                while buf:=src.read(2**20):
                    dest.write(buf)
            tmp.replace(p)
        with p.open('rb') as f:
            h=hashlib.file_digest(f,'sha256').hexdigest()
        if h!=rec['sha256']:
            raise ValueError(f'Changed public source: {p.name} ({h})')
        o[key]=p
    return o


def primary(p):
    xml=ET.parse(p['article_xml'])
    txt=' '.join(' '.join(''.join(z.itertext()).split()) for z in xml.iter('p'))
    for v in ('250 of 294 samples','92%, 71%, 80%, and 87%','59 of 74 FNA biopsies',
              '85%, 70%, 73%, and 83%','of 85% and 93%, respectively',
              'dataset A containing 386 samples','dataset B containing 193 samples',
              'remaining 116 samples','calculated with 95% Wilson confidence intervals'):
        assert v in txt,v
    x=ET.parse(p['correction'])
    ct=' '.join(' '.join(''.join(z.itertext()).split()) for z in x.iter('p'))
    assert 'iProX ID is incorrect' in ct and 'IPX0001444000' in ct
    metric=p['get_metrics'].read_text().splitlines()
    load=p['loaddata'].read_text().splitlines()
    main=p['main'].read_text().splitlines()
    assert "predict_score >= 0.5" in metric[12] and "metrics.roc_auc_score" in metric[14]
    assert "Bethesda_Score" in metric[23] and "'IV'" in metric[23]
    assert "1.0 if item == 'B' else 0.0" in load[33]
    assert 'normalizer.fit(data_dis)' in main[226]
    assert 'Train_network(data_dis' in main[236] and 'max(auc_list)' in main[237]
    return {'amendment_scope':'iProX accession only: IPX0001444000',
      'published_FNA_text':[294,250,92,71,80,87],
      'published_Bethesda_III_IV_text':[74,59,85,70,73,83],
      'published_feature_selection_A_B_counts':[386,193],'published_weight_training_and_internal_holdout':[463,116],
      'external_code_fits_normalizer_from_discovery':True,'public_metrics_code_lines':[10,15,23,35],
      'public_training_runner_lines':[75,76,227,237,238]}


def s4(p):
    d=fitz.open(p)
    pages=[(i+1,z.get_text(sort=True)) for i,z in enumerate(d) if 'Model performance of the 19-protein classifier' in z.get_text()]
    (page,txt),=pages
    assert page==18
    table={}
    for line in txt.splitlines():
        v=line.strip()
        for k in PCT:
            if v.startswith(k):
                a=re.findall(r'(\d+\.\d+)\s*\(\s*(\d+\.\d+)\s*-\s*(\d+\.\d+)\s*\)',v)
                if a:
                    assert len(a)==len(COHORTS)
                    table[k]=[tuple(map(float,pct)) for pct in a]
        for k in ORIGINAL_COUNTS:
            if v.startswith(k):
                vals=list(map(int,re.findall(r'\b\d+\b',v)))
                assert len(vals)==len(COHORTS)
                table[k]=vals
    assert sorted(table)==sorted(PCT+ORIGINAL_COUNTS)
    return table


def s3(path):
    d=openpyxl.load_workbook(path,read_only=True,data_only=True)
    sets={}
    for key in COHORTS[:3]:
        r=list(d[key].values)
        i=next(i for i,row in enumerate(r) if row[0]=='Dataset')
        header=r[i]
        raw=[dict(zip(header,a)) for a in r[i+1:] if a[0]]
        sets[key]=raw
    f=sets['Prospective_Test']
    sets['Bethesda_III+IV']=[x for x in f if x['Cytopathological_type'] in ('III','IV')]
    sets['Bethesda_III']=[x for x in f if x['Cytopathological_type']=='III']
    sets['Bethesda_IV']=[x for x in f if x['Cytopathological_type']=='IV']
    for key,n in zip(COHORTS,GROUP_N):
        assert len(sets[key])==n
        for x in sets[key]:
            assert x['Classificaiton_type'] in ('B','M')
            assert x['Predicted_type']==('B' if x['Predicted_value']>.5 else 'M')
            assert x['Predicted_result']==(x['Classificaiton_type']==x['Predicted_type'])
            assert x['Predicted_value']!=.5
    return sets


def wilson(k,n,z=1.96):
    p=k/n
    v=z*z/n
    m=p+v/2
    d=z*math.sqrt(p*(1-p)/n+v/(4*n))
    return [round(100*max(0,(m-d)/(1+v)),2),round(100*min(1,(m+d)/(1+v)),2)]


def half_up(k,n):
    return (2*k+n)//(2*n)


def maybe(x):
    return round(100*x,2)


def s3_summary(g,rr):
    n=len(rr)
    y=np.array([x['Classificaiton_type']=='M' for x in rr])
    h=np.array([x['Predicted_type']=='M' for x in rr])
    tp=int((y&h).sum());fp=int((~y&h).sum());tn=int((~y&~h).sum());fn=int((y&~h).sum())
    M=tp+fn;B=tn+fp
    r=rankdata([-x['Predicted_value'] for x in rr])
    auc=float((r[y].sum()-M*(M+1)/2)/(M*B))
    if g in AUC_2:
        assert round(auc,2)==AUC_2[g]
    return {'n':n,'labelled_malignant':M,'labelled_benign':B,'TP':tp,'FN':fn,'TN':tn,'FP':fp,
            'nodule_accuracy':(tp+tn)/n,'sensitivity':tp/M,'specificity':tn/B,
            'correct_PPV_M_positive':tp/(tp+fp),'correct_NPV_M_positive':tn/(tn+fn),
            'auc_from_S3_benign_score_reversed_to_malignant':auc,
            'correct_PPV_Wilson95_nodule_independence':wilson(tp,tp+fp),
            'correct_NPV_Wilson95_nodule_independence':wilson(tn,tn+fn)}


def audit_cohorts(data,tab):
    out={}
    direct=[]
    special=[]
    mismatch=[]
    for j,g in enumerate(COHORTS):
        c=s3_summary(g,data[g])
        n,tp,fn,tn,fp=[c[d] for d in ['n','TP','FN','TN','FP']]
        for label,v in zip(ORIGINAL_COUNTS,[n,tp+fn,tn+fp,tp,tn]):
            q=tab[label][j]
            if q!=v:
                mismatch.append({'set':g,'printed_row':label,'printed_S4':q,'from_S3':v})
        measures={'Prevalence':(tp+fn,n),'Accuracy':(tp+tn,n),'Sensitivity':(tp,tp+fn),
                  'Specificity':(tn,tn+fp),'PPV':(tn,tn+fn),'NPV':(tp,tp+fp)}
        rel={}
        for name,(k,d) in measures.items():
            p,l,u=tab[name][j]
            pic=[l,u]
            assert p==maybe(k/d),(g,name,p,k,d)
            if name in ('PPV','NPV'):
                w=half_up(n*k,d)
                pseudo=wilson(w,n)
                close=[i for i in range(n+1) if wilson(i,n)==pic]
                assert pseudo==pic and close==[w],(g,name,k,d,n,pic,pseudo)
                proper=wilson(k,d)
                assert proper!=pic
                rel[name]={'published_value':p,'true_measure_for_malignant_positive':'NPV' if name=='PPV' else 'PPV',
                           'success_and_conditional_denominator':[k,d],'published_Wilson95':pic,
                           'correct_conditional_Wilson95':proper,
                           'unique_success_by_search_over_whole_cohort_n':[w,n]}
                special.append((g,name))
            else:
                proper=wilson(k,d)
                delta=max(abs(a-b) for a,b in zip(proper,pic))
                assert delta<.0101,(g,name,proper,pic)
                direct.append(delta)
        c['S4_rows_with_reversed_label_and_recreated_CI']=rel
        out[g]=c
    assert mismatch==[
         {'set':'Bethesda_III+IV','printed_row':'Malignant nodules','printed_S4':40,'from_S3':47},
         {'set':'Bethesda_III+IV','printed_row':'Benign nodules','printed_S4':19,'from_S3':27},
         {'set':'Bethesda_III','printed_row':'Predict B/B','printed_S4':16,'from_S3':14},
         {'set':'Bethesda_IV','printed_row':'Predict M/M','printed_S4':14,'from_S3':16}]
    return out, {'full_count_row_cells':len(ORIGINAL_COUNTS)*len(COHORTS),
        'full_count_mismatches':mismatch,'all_ppv_and_npv_rows_reversed':len(special),
        'predictive_intervals_reproduced_by_whole_N':len(special),
        'other_metric_intervals_proper_denominator':len(direct),'control_max_abs_percentage_point_difference':max(direct)}


def additional(inp,data):
    raw=openpyxl.load_workbook(inp['details_s1'],read_only=True,data_only=True).active
    r=list(raw.values)
    j=next(i for i,q in enumerate(r) if q[0]=='Dataset')
    h=r[j]
    labels={'Discovery':'Discovery_set','Retrospective_Test':'Retrospective_test_sets',
            'Prospective_Test':'Prospective_test_sets'}
    detail={}
    for key,label in labels.items():
        records=[dict(zip(h,row)) for row in r[j+1:] if row[0]==label]
        detail[key]={'nodule_rows':len(records),'distinct_open_Centers_PatientID_keys':
                     len({(x['Centers'],x['PatientID']) for x in records})}
    assert [v['nodule_rows'] for v in detail.values()]==[579,288,294]
    keys={g:{(str(x['Hospital']).strip(),str(x['Patient_ID']).strip()) for x in data[g]} for g in COHORTS[:3]}
    joint={g+'__'+l:len(keys[g]&keys[l]) for i,g in enumerate(COHORTS[:3]) for l in COHORTS[i+1:3]}
    f=[x for x in data['Prospective_Test'] if x['Cytopathological_type'] in ('II','V','VI')]
    c=sum((x['Cytopathological_type'] in ('V','VI'))==(x['Classificaiton_type']=='M') for x in f)
    m=sum(x['Predicted_result'] for x in f);assert (len(f),c,m)==(188,154,166)
    h=s3_summary('Prospective_Test',data['Prospective_Test'])
    q=.30;se=h['sensitivity'];sp=h['specificity']
    return {'independent_surgical_pathology_control':{'n_of_Bethesda_II_V_VI':len(f),'cytopathology_agrees':c,'model_agrees':m},
            'historical_rate_reweighting_positive_control':{'assumed_prevalence':q,'NPV_if_sensitivity_specificity_transport':sp*(1-q)/(sp*(1-q)+(1-se)*q)},
            'S1_public_key_counts':detail,'S3_exact_open_Hospital_PatientID_within_counts':{q:len(x) for q,x in keys.items()},
            'S3_exact_open_key_intersections':joint,
            'reported_participant_counts_distinct_from_nodule_counts':{'Discovery':578,'Retrospective_Test':271,'Prospective_Test':284}}


def constrained(n,right,spec):
    def p(x,y):return half_up(100*x,y)
    a=[]
    for t in range(1,right):
        tn=right-t
        for fn in range(n-right+1):
            fp=n-right-fn
            if p(t,t+fn)==spec[0] and p(tn,tn+fp)==spec[1]:
                a.append((p(t,t+fp),p(tn,tn+fn)))
    return {'S4_denominator_independent_integer_tables_meeting_first_metrics':len(a),
           'also_match_printed_PPV_then_NPV':a.count(tuple(spec[2:])),
           'also_match_printed_PPV_NPV_if_swapped':a.count(tuple(spec[:1:-1]))}


def main():
    a=argparse.ArgumentParser()
    a.add_argument('--cache',type=Path,default=HERE/'source_cache')
    a.add_argument('--offline',action='store_true')
    args=a.parse_args()
    p=inputs(args.cache,args.offline)
    d=s3(p['pred_s3'])
    c,k=audit_cohorts(d,s4(p['supp_pdf']))
    out={'paper_and_code':primary(p),'six_nodule_sets':c,'table_S4_matches':k,
         'whole_FNA_text_integer_enumeration':constrained(294,250,[92,71,80,87]),
         'aggregate_cohort_controls':additional(p,d)}
    print(json.dumps(out,ensure_ascii=False,indent=2))

if __name__=='__main__':
    main()
