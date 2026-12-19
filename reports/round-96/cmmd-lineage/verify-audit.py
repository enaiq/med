#!/usr/bin/env python3
"""Verify public trial/paper tables and fixed predictions, writing aggregates only."""
import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
import csv
from itertools import product
import json
from pathlib import Path
import re
import statistics as st
import warnings
from lxml import html
from openpyxl import load_workbook
import numpy as np
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

HERE=Path(__file__).resolve().parent

def tab(path,sheet):
    return load_workbook(path,read_only=True,data_only=True)[sheet].values

def asset_key(x):
    return re.fullmatch(r'D[12]-\d{4}', str(x)) is not None

def test(x):
    return [round(float(z),9) for z in (min(x),max(x))]

def cmmd_data(p):
    a=tab(p/'cmmd-clinical.xlsx','Sheet1')
    h=next(a)
    assert list(h)==['ID1','LeftRight','Age','number','abnormality','classification','subtype']
    donors=defaultdict(list)
    pathology=Counter(); images=Counter(); partitions=Counter(); types=Counter()
    for donor, side, _, num, kind, dx, subtype in a:
        if not asset_key(donor): continue
        assert side in ('L','R') and dx in ('Malignant','Benign')
        donors[donor].append((side,dx))
        pathology[dx]+=1
        images[donor[:2]]+=int(num)
        partitions[donor[:2],bool(subtype),dx]+=1
        types[kind.lower()]+=1
    g=Counter('+'.join(sorted(d for _,d in v)) for v in donors.values())
    assert all(len(v)==len(set(k for k,_ in v)) for v in donors.values())
    return {'donors':len(donors),'pathology_side_rows':sum(pathology.values()),
            'pathology_side_counts':dict(pathology),'finding_type_side_counts':dict(types),
            'donor_side_pathology_patterns':dict(g), 'clinical_table_total_image_field':sum(images.values()),
            'clinical_table_image_field_by_archive_prefix':dict(images),
            'clinical_rows_by_archive_prefix_typed_and_pathology':{'|'.join((p,str(q),x)):n for (p,q,x),n in partitions.items()}}

def curated(p):
    z=tab(p/'tompei-clinical.xlsx','Imaging Diagnosis Details Sheet')
    h=next(z)
    i=next(i for i,o in enumerate(h) if o and 'BI-RADS' in str(o))
    c=h.index('classification')
    r={}
    for row in z:
        donor,side=row[:2]
        if not asset_key(donor) or side not in ('L','R'): continue
        key=(donor,side)
        assert key not in r
        r[key]=(row[c],row[i])
    return r

def official_aliases(p):
    t=html.fromstring((p/'cmmd.html').read_bytes())
    groups=defaultdict(set)
    for node in t.xpath('//li'):
        v=' '.join(node.text_content().split())
        keys=re.findall(r'\bD[12]-\d{4}\b',v)
        nums=re.findall(r'\b\d+-\d+\.dcm\b',v)
        if len(keys)==len(nums)==2 and 'series' in v.lower():
            groups[tuple(keys)].add(tuple(nums))
    assert sorted(map(len,groups.values()))==[1,4]
    return sorted(groups.items(),key=lambda x:-len(x[1]))

def auc(y, x, c):
    a=sorted(v for k,v in zip(y,x) if k!=c)
    b=[v for k,v in zip(y,x) if k==c]
    assert a and b
    return sum((bisect_left(a,v)+bisect_right(a,v))/2 for v in b)/(len(a)*len(b))

def test_mabrok(p):
    pred=defaultdict(list)
    assignments=defaultdict(dict)
    with (p/'mabrok-pred.csv').open(newline='',encoding='utf-8-sig') as f:
        for rr in csv.DictReader(f):
            key=(rr['backbone'],rr['fusion'],rr['task'],int(rr['fold']))
            donor=rr['patient_id']
            v=(int(rr['true_left']),int(rr['true_right']),key[3])
            assert donor not in assignments[key[2]] or v==assignments[key[2]][donor]
            assignments[key[2]][donor]=v
            pred[key].append((donor,*v[:2],json.loads(rr['prob_left']),json.loads(rr['prob_right'])))
    source=curated(p)
    assert set(assignments['diagnosis'])==set(assignments['birads'])
    assert len(assignments['birads'])==706
    cross_b=Counter();cross_d=Counter()
    for k, a in assignments.items():
        for donor,(l,r,_) in a.items():
            for side,cl in zip('LR',(l,r)):
                s,b=source[donor,side]
                if k=='birads':cross_b[int(b),cl]+=1
                else:cross_d[s,cl]+=1
    assert sum(cross_b.values())==1412 and all(x==y+1 for x,y in cross_b)
    aucs=defaultdict(list); all_folds=[]; label_counts={}; missing_error=Counter()
    nc=Counter(); binary_cmp=defaultdict(list)
    for (model,fusion,k,fold), rows in sorted(pred.items()):
        labels_l=[l for _,l,r,pl,pr in rows]
        labels_r=[r for _,l,r,pl,pr in rows]
        y=list(map(max,labels_l,labels_r))
        if k=='birads':
            assert set(y)=={1,2,3,4}
            x=[[(a+b)/2 for a,b in zip(pl,pr)] for _,_,_,pl,pr in rows]
            assert all(len(z)==5 for z in x)
            try:
                roc_auc_score(y,x,multi_class='ovr',average='macro')
            except ValueError as e:
                assert 'Number of classes in y_true not equal to the number of columns' in str(e), str(e)
                missing_error[str(e)]+=1
            else:
                raise AssertionError('expected class-count error')
            v=st.mean(auc(y,[a[c] for a in x],c) for c in (1,2,3,4))
            aucs[model+' / '+fusion].append(v);all_folds.append(v)
            h=dict(sorted(Counter(y).items()))
            assert fold not in label_counts or label_counts[fold]==h
            label_counts[fold]=h
        else:
            per=[(cl, a[1],source[donor,side][0]) for donor,l,r,pl,pr in rows
                 for side,cl,a in (('L',l,pl),('R',r,pr))]
            union_auc=auc([a for a,_,_ in per],[b for _,b,_ in per],1)
            biopsied=[(a,b) for a,b,c in per if c in ('Benign','Malignant')]
            assert len({a for a,b in biopsied})==2
            biopsied_auc=auc([a for a,b in biopsied],[b for a,b in biopsied],1)
            patient_auc=auc(y,[max(pl[1],pr[1]) for _,_,_,pl,pr in rows],1)
            binary_cmp[model+' / '+fusion].append((union_auc,biopsied_auc,patient_auc))
        nc[k]+=len(rows)
    with (p/'mabrok-fold.csv').open(newline='',encoding='utf-8-sig') as f:
        zero=[float(u['auc']) for u in csv.DictReader(f) if u['task']=='birads' and u['level']=='patient']
    assert len(zero)==sum(missing_error.values())==80 and set(zero)=={0.}
    code=(p/'mabrok-bench.py').read_text()
    assert "patient_auc = roc_auc_score(patient_labels, patient_probs, multi_class='ovr', average='macro')" in code
    assert "except ValueError:\n            patient_auc = 0.0" in code
    alias_public=official_aliases(p)
    cross={}
    for k,d in sorted(assignments.items()):
        names=sorted(d); y=[d[x][0]*100+d[x][1] for x in names]
        mats={}
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            for i,(train,test_i) in enumerate(StratifiedKFold(5,shuffle=True,random_state=42).split(names,y)):
                assert all(d[names[z]][2]==i for z in test_i)
                vv=np.random.RandomState(42+i).permutation(len(train))
                n_val=max(1,int(.2*len(train)))
                mats[i]=(set(names[train[z]] for z in vv[n_val:]),set(names[train[z]] for z in vv[:n_val]))
        item=[]
        for (a,b),views in alias_public:
            use=sum(x in d for x in (a,b)); roles=[]
            if use==2:
                for u,v in ((a,b),(b,a)):
                    fold=d[u][2]
                    roles.append({'test_fold_zero_based':fold, 'other_archive_entry_role':
                        'train' if v in mats[fold][0] else 'validation' if v in mats[fold][1] else 'test'})
            item.append({'source_disclosed_equal_view_count':len(views),'archive_entries_in_evaluation':use,
                         'directions':sorted(roles,key=lambda q:q['test_fold_zero_based'])})
        cross[k]=item
    M={k:[round(st.mean(v0),9) for v0 in zip(*v)] for k,v in sorted(binary_cmp.items())}
    # A perfect side classifier can yield perfect patient ranking even with four asymmetric pairs.
    y=list(range(5));v=[[((j==0)+(j==i))/2 for j in y] for i in y]
    counterexample=[auc(y,[z[j] for z in v],j) for j in y]
    return {
        'published_prediction_rows_by_task':dict(nc),
        'source_BIRADS_category_to_model_code_counts':{f'{a}->{b}':v for (a,b),v in cross_b.items()},
        'source_pathology_category_to_model_code_counts':{f'{a}->{b}':v for (a,b),v in cross_d.items()},
        'patient_level_max_encoded_birads_support_by_fold':label_counts,'AUC_exception_counts':dict(missing_error),
        'printed_patient_level_birads_zero_fold_rows':len(zero),
        'available_class_OvR_fold_AUC_min_max':test(all_folds),
        'available_class_equal_fold_AUC_mean_per_config':{k:round(st.mean(v),9) for k,v in aucs.items()},
        'available_class_config_mean_AUC_min_max':test([st.mean(x) for x in aucs.values()]),
        'perfect_side_predictions_test_control_5_category_AUC':counterexample,
        'published_code_outer_fold_assignments_reproduce_all_donors':True,'tested_source_alias_groups_in_published_folds':cross,
        'diagnosis_optional_unchanged_scores_side_all_vs_side_biopsy_vs_patient_AUC_by_config':M,
        'diagnosis_mean_across_configuration_side_all_vs_side_biopsy_vs_patient_AUC':[round(st.mean(v),9) for v in zip(*M.values())]
    }

def contains(n,d,x):
    return d>0 and (2*x-1)*d <= 20000*n <= (2*x+1)*d

def raw_metrics(tp,fp,fn,tn):
    return [(tp+tn,tp+fp+fn+tn),(tp,tp+fp),(tp,tp+fn),(tn,tn+fp),(2*tp,2*tp+fn+fp)]

def vary(min_n,hi,row):
    name,acc,pre,sen,spe,f1,area=row
    best=[]
    def test(tp,tn,P,N):
        q=(tp,N-tn,P-tp,tn)
        raw=raw_metrics(*q)
        flags=tuple(contains(a,b,v) for (a,b),v in zip(raw,row[1:6]))
        if sum(flags)>=4:
            best.append({'TP_FP_FN_TN':list(q),'n':P+N,'matches_acc_prec_sens_spec_f1':flags,
                         'rates':[round(a/b,9) if b else None for a,b in raw]})
    # At least one of Sens/Spec is necessarily present in any four of five
    # marks. Each such marked numerator is unique here given its denominator.
    def irange(lo_num,lo_den,hi_num,hi_den,minimum,maximum):
        low=max(minimum,-(-lo_num//lo_den))
        high=min(maximum,hi_num//hi_den)
        return range(low,high+1)
    for P in range(1,hi):
        t=round(P*sen/10000); h=contains(t,P,sen)
        for N in range(max(1,min_n-P),hi-P+1):
            u=round(N*spe/10000); j=contains(u,N,spe)
            C=round((P+N)*acc/10000)
            maybe=set()
            if h:
                # At least one among Acc/PPV/F1 is also matched.
                if 0<=C-t<=N: maybe.add((t,C-t))
                lo,high=2*pre-1,2*pre+1
                for fp in irange(t*(20000-high),high,t*(20000-lo),lo,0,N):
                    maybe.add((t,N-fp))
                lo,high=2*f1-1,2*f1+1
                for fp in irange(40000*t-high*(P+t),high,40000*t-lo*(P+t),lo,0,N):
                    maybe.add((t,N-fp))
            if j:
                fp=N-u
                if 0<=C-u<=P: maybe.add((C-u,u))
                lo,high=2*pre-1,2*pre+1
                for tp in irange(lo*fp,20000-lo,high*fp,20000-high,0,P):
                    maybe.add((tp,u))
                lo,high=2*f1-1,2*f1+1
                for tp in irange(lo*(P+fp),40000-lo,high*(P+fp),40000-high,0,P):
                    maybe.add((tp,u))
            for tp,tn in sorted(maybe):
                test(tp,tn,P,N)
    max_hits=max((sum(x['matches_acc_prec_sens_spec_f1']) for x in best),default=0)
    return {'method':name,'candidates_matching_four_or_more':best,
            'max_matches_among_candidates_or_zero_if_no_four_match':max_hits}

def zhou():
    z=json.loads((HERE/'published-values.json').read_text())
    out={}
    for table,limits in [('cmmd_main',(355,452)),('cmmd_ablation',(355,452)),('inbreast_ext',(1,114)),('cbis_ext',(1,520))]:
        out[table]={'tested_denominator_range':limits,'rows':[vary(*limits,row) for row in z[table]]}
    _,acc,pre,sen,spe,f1,auc_col=z['cmmd_main'][-1]
    eps=.5/10000
    a,p,r,s=[z/10000 for z in (acc,pre,sen,spe)]
    prev_acc=[(A-S)/(R-S) for A,R,S in product(*[(v-eps,v+eps) for v in (a,r,s)])]
    prev_ppv=[P*(1-S)/(R*(1-P)+P*(1-S)) for P,R,S in product(*[(v-eps,v+eps) for v in (p,r,s)])]
    assert max(prev_ppv)<min(prev_acc)
    out['ours_from_accuracy_sens_spec_prevalence_rounding_bounds']=test(prev_acc)
    out['ours_from_ppv_sens_spec_prevalence_rounding_bounds']=test(prev_ppv)
    return out

def main(cache):
    return {'source_CMMD_aggregate':cmmd_data(cache),'mabrok':test_mabrok(cache),'zhou':zhou()}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache',type=Path,required=True)
    a=p.parse_args()
    print(json.dumps(main(a.cache),sort_keys=True,indent=2,ensure_ascii=False))
