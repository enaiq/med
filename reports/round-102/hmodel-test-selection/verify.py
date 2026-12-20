#!/usr/bin/env python3
"""Reproduce the Hmodel evaluation paths and printed margins using synthetic inputs only."""
import argparse
import ast
import csv
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from fractions import Fraction as F
from hashlib import sha256
from io import BytesIO, StringIO
from itertools import product
import json
from math import exp
from pathlib import Path
import re
from types import SimpleNamespace
from urllib.request import Request, urlopen
from xml.etree.ElementTree import fromstring
from zipfile import ZipFile

SOURCE=Path(__file__).resolve().with_name("sources.json")


def exact_audit_metrics(y, scores):
    pos=[s for a,s in zip(y,scores) if a==1]
    neg=[s for a,s in zip(y,scores) if a==0]
    auc=sum(F(1 if a>b else 0) if a!=b else F(1,2) for a in pos for b in neg)/(len(pos)*len(neg))
    alternatives=[]
    for t in sorted(set(scores)):
        tp=sum(x>=t for x in pos)
        tn=sum(x<t for x in neg)
        sen,spe=F(tp,len(pos)),F(tn,len(neg))
        acc=F(tp+tn,len(y))
        alternatives.append((sen+spe-1,acc,t,sen,spe))
    youden,acc,t,sen,spe=max(alternatives,key=lambda a:(a[0],a[1]))
    return dict(auc=float(auc),threshold=float(t),sensitivity=float(sen),specificity=float(spe),accuracy=float(acc))


TOY_SCORES=[
    ([.1,.4,.3,.8],[.8,.3,.4,.1]),
    ([.2,.9,.3,.8],[.1,.3,.8,.9]),
    ([.4,.4,.4,.4],[.4,.4,.4,.4]),
    ([.4,.4,.4,.4],[.4,.4,.4,.4]),
    ([.4,.4,.4,.4],[.4,.4,.4,.4]),
]
TOY_LABELS=[0,0,1,1]
GENES=(["toy-A1","toy-A2"],["toy-B1","toy-B2"])
FOLD_SLOTS=[[2*i,2*i+1] for i in range(5)]


def one_run(exact, flip):
    tests=[]
    for i,pair in enumerate(TOY_SCORES,1):
        labs=[1-k for k in TOY_LABELS] if flip and i==2 else TOY_LABELS
        tests.append([exact(labs,x) for x in pair])
    stage=[0 if a['auc']>=b['auc'] else 1 for a,b in tests]
    i=max(range(5),key=lambda f:tests[f][stage[f]]['auc'])
    return tests,stage,dict(fold=i+1,stage=stage[i]+1,test_auc=tests[i][stage[i]]['auc'],node_tags=GENES[stage[i]])


def key_summary(b):
    txt=b.decode('utf8')
    for term in ['chosen_auc_test','highest TEST AUC across folds','fold{fold_idx}_best_genes.txt',
                 'inter = [g for g in best_genes','compose_edges_rna(expr_train.loc[inter]']:
        assert term in txt,term


def original_function(source,names,namespace):
    tree=ast.parse(source)
    body=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names]
    assert len(body)==len(names)
    exec(compile(ast.Module(body=body,type_ignores=[]),'<fixed public snippets>','exec'),namespace)
    return [namespace[k] for k in names]


def branch_code(source):
    m=next(k for k in ast.parse(source).body if isinstance(k,ast.FunctionDef) and k.name=='main')
    cv=next(k for k in m.body if isinstance(k,ast.For) and k.lineno==503)
    selection=[n for n in cv.body if 587<=n.lineno and n.end_lineno<=633]
    deployment=[n for n in m.body if 665<=n.lineno and n.end_lineno<=695]
    assert [n.lineno for n in selection]==[587,588,590,609,625]
    assert [n.lineno for n in deployment]==[665,666,673]
    def pack(els):
        return compile(ast.Module(body=els,type_ignores=[]),'<fixed public main branches>','exec')
    return pack(selection),pack(deployment)


class Capture:
    def __init__(self):
        self.files={}
        self.captured_edges=[]
    def __truediv__(self,key):
        parent=self
        class Writer(StringIO):
            def close(self):
                if not self.closed:
                    parent.files[key]=self.getvalue()
                super().close()
        return SimpleNamespace(open=lambda *a,**k:Writer())


def run_source_counterfactual(raw, readout):
    import numpy as np
    import pandas as pd
    source=raw['random3.py'].decode('utf8')
    key_summary(raw['random3.py'])
    names=['auc_binary','compute_binary_metrics','subtype_labels_from_scores','evaluate_module',
           'rank_transform','corr_pairs','compose_edges_rna','apply_filters']
    defs={'np':np,'pd':pd}
    original_function(source,names,defs)
    exact=defs['compute_binary_metrics']
    select,deploy=branch_code(source)
    for flip,key in [(False,'same_labels'),(True,'flip_only_fold2_test_labels')]:
        results=readout['selection'][key]
        ns=dict(np=np,pd=pd,cv_summary=[],best_overall=None)
        for f,stage_pair in enumerate(TOY_SCORES,1):
            ys=[1-x for x in TOY_LABELS] if flip and f==2 else TOY_LABELS
            samples=[f'slot{i}' for i in range(4)]
            def ev(genes,score):
                dex=pd.DataFrame([score,score],index=genes,columns=samples)
                return defs['evaluate_module'](dex,genes,dict(zip(samples,ys)),1,0)
            sa,sb=[ev(g,s) for g,s in zip(GENES,stage_pair)]
            assert [sa,sb]==results['test_metrics_no_hidden_data'][f-1]
            ns.update(fold_idx=f,metrics_test_s1=sa,metrics_test_s2=sb,
                      metrics_train_s1={'auc':.75},metrics_train_s2={'auc':.75},
                      stage1_best={'genes':GENES[0]},stage2_best={'genes':GENES[1]},
                      train_samples=['training-fixed']*8,test_samples=['held-out']*2)
            exec(select,ns)
        cv=ns['cv_summary']
        assert [int(r['chosen_stage'][-1]) for r in cv]==results['per_fold_stage_number']
        got=ns['best_overall']
        assert dict(fold=got['fold'],stage=int(got['stage'][-1]),test_auc=got['test_metrics']['auc'],node_tags=got['genes'])==results['global']
        capture=Capture()
        slots=np.array([f'S{i}' for i in range(10)])
        df=pd.DataFrame(np.arange(40).reshape((4,10)),index=GENES[0]+GENES[1],columns=slots)
        def edge_capture(train_frame,min_non_na):
            class Table:
                def to_csv(self,out,index):
                    return None
            capture.captured_edges.append(list(train_frame.columns))
            return Table()
        ns.update(outdir=capture,args=SimpleNamespace(min_non_na=2,abs_min=0,top_k_edges=0),apply_filters=lambda d,**_:d,
                  compose_edges_rna=edge_capture, expr=df, folds=FOLD_SLOTS, samples=slots,
                  write_best_gene_csv=lambda out,genes,fname:capture.files.update({fname:'\n'.join(genes)}))
        exec(deploy,ns)
        assert list(capture.files.keys())==['best_50_genes.csv']+[f'fold{i}_best_genes.txt' for i in range(1,6)]
        assert [v.splitlines() for v in list(capture.files.values())[1:]]==results['nodes_in_five_exports']
        for c,inds in zip(capture.captured_edges,FOLD_SLOTS):
            assert len(c)==8 and not ({slots[i] for i in inds}&set(c))
    th=readout['threshold']
    assert exact(TOY_LABELS, th['scores_train'])==th['train_selected_metrics']
    assert exact(TOY_LABELS, th['scores_test'])==th['test_reselected_metrics']
    assert defs['apply_filters'](defs['compose_edges_rna'](pd.DataFrame(
        [[1,2,3,4],[4,3,2,1]],index=['toy-X','toy-Y']),min_non_na=2))['weight'].to_list()==[-1.0]

    class ProxyTensor:
        def __init__(self,a):
            self.a=np.asarray(a)
        def view(self,*s):
            return ProxyTensor(self.a.reshape(s))
        def t(self):
            return ProxyTensor(self.a.T)
        def __matmul__(self,b):
            return ProxyTensor(self.a@b.a)
        def squeeze(self):
            return self.a.squeeze()
    for filename in ['morph_gene_aligned_full.py','morph_gene_aligned_full3.py']:
        src=raw[filename].decode()
        tree=ast.parse(src)
        head=next(n for n in tree.body if isinstance(n,ast.Assign) and any(
            isinstance(t,ast.Name) and t.id=='NUM_GENES' for t in n.targets))
        assert ast.literal_eval(head.value)==50
        assert 'fold{fold_id}_best_genes.txt' in src and 'fold{fold_id}_gene_edges.csv' in src
        assert 'MorphGeneModel(NUM_GENES)' in src and 'nodelist=genes' in src
        loss,=original_function(src,['graph_smoothness_loss'],{})
        actual={}
        for g in (26,46,50):
            try:
                loss(ProxyTensor(np.ones(50)),ProxyTensor(np.zeros((g,g))))
                actual[str(g)]=True
            except ValueError:
                actual[str(g)]=False
        assert actual==readout['matrix_dimensions']['accepts_direct_product']
        val=[float(loss(ProxyTensor([1,-1]),ProxyTensor([[w,-w],[-w,w]]))) for w in (-1,1)]
        assert val==readout['signed_weight_control']['one_edge_weights_negative_then_positive']
    v3=raw['morph_gene_aligned_full3.py'].decode()
    assert 'if auc > best_val_auc:' in v3 and 'clone() for k, v in model.state_dict().items()' in v3
    assert v3.index('if auc > best_val_auc:') < v3.index('test_auc,  test_sens,  test_spec  = evaluate(model, test_loader)')
    assert '== "low"].copy()' in raw['morph_gene_aligned_full.py'].decode()
    assert ('SUBTYPE_POS='+chr(36)+'{SUBTYPE_POS:-Classical}') in raw['random2.txt'].decode()
    assert 'threshold=0.5' in v3 and '"Basal-like": 1' in v3


def toy():
    out={}
    for switched,key in [(False,'same_labels'),(True,'flip_only_fold2_test_labels')]:
        tests,stage,winner=one_run(exact_audit_metrics,switched)
        out[key]=dict(test_metrics_no_hidden_data=tests,per_fold_stage_number=[i+1 for i in stage],
                      nodes_in_five_exports=[list(winner['node_tags']) for _ in range(5)], **{'global':winner},
                      training_slots_per_edge_file=8)
    a=[.2,.4,.6,.8]
    b=[.8,1.,1.2,1.4]
    tr=exact_audit_metrics(TOY_LABELS,a)
    te=exact_audit_metrics(TOY_LABELS,b)
    return dict(selection=out,
        threshold=dict(scores_train=a,scores_test=b,train_selected_metrics=tr,test_reselected_metrics=te,
                       locked_training_threshold_on_test={'sensitivity':1.,'specificity':0.,'accuracy':.5}),
        matrix_dimensions=dict(declared_output_heads=50,
                               graph_side_lengths=[26,46,50], accepts_direct_product={'26':False,'46':False,'50':True}),
        signed_weight_control={'one_edge_weights_negative_then_positive':[-4.,4.]})


def rounding_has_value(x,s):
    d=Decimal('0'+s if s.startswith('.') else s)
    w=Decimal('0.5').scaleb(d.as_tuple().exponent)
    return F(d-w)<=x<=F(d+w)


def merged_metrics(vals,p,n):
    matches=[]
    for tp,tn in product(range(p+1),range(n+1)):
        se,sp=F(tp,p),F(tn,n)
        acc,ba=F(tp+tn,p+n),(se+sp)/2
        if all(rounding_has_value(v,vals[k]) for k,v in [('sen',se),('spe',sp),('acc',acc),('bacc',ba)]):
            matches.append([tp,p-tp,tn,n-tn])
    return matches


def Q_numerator(cols):
    return 3*sum(t*t for t in cols)-sum(cols)**2


def feasible_disagreements(total,col,m):
    # Each row-class here is a count of model agreements, never a reconstructed patient row.
    patterns=[(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0)]
    def weak_parts(z,k):
        if k==1:
            yield [z]
        else:
            for i in range(z+1):
                for r in weak_parts(z-i,k-1):
                    yield [i]+r
    nn=0
    for counts in weak_parts(m,6):
        ab=[c-sum(k*p[i] for p,k in zip(patterns,counts)) for i,c in enumerate(col)]
        if 0<=ab[0]<=total-m and ab[0]==ab[1]==ab[2]:
            nn+=1
    return nn


def paper_stats(source):
    p,n=source['cohort']['paired_high']
    obs=source['paired_high_headline']
    A=[merged_metrics(v,p,n) for v in obs]
    B=[merged_metrics(v,n,p) for v in obs]
    assert all(len(m)==1 for m in A) and B==[[],[],[]]
    a=[z[0] for z in A]
    col={'sen':[z[0] for z in a],'spe':[z[2] for z in a],'acc':[z[0]+z[2] for z in a]}
    N=p+n
    Ns={'sen':p,'spe':n,'acc':N}
    P=source['published_paired_Q_P']
    s={k:Q_numerator(c) for k,c in col.items()}
    options={k:[m for m in range(1,Ns[k]+1) if rounding_has_value(F(exp(-s[k]/(2*m))),P[k])]
                for k in ['sen','acc']}
    assert options=={'sen':[20],'acc':[40]}
    m=options['acc'][0]-options['sen'][0]
    possibilities={k:feasible_disagreements(Ns[k],col[k],m) for k in ['sen','spe']}
    assert m==20 and all(possibilities.values())
    C=source['cohort']
    hh=sum(C['paired_high']); low=sum(C['paired_low'])
    return dict(printed_predictions=dict(basal_like_as_positive=A,classical_as_positive=B,
                    column_correct_counts=col,ordinary_Q_discordant_rows_from_rounding=options,
                    specificity_discordant_rows_if_accuracy_SEN_SPE_use_same_predictions=m,
                    implied_specificity_Q_chi_square_upper_tail_P=exp(-s['spe']/(2*m)),
                    feasible_aggregate_prediction_pattern_tables=possibilities),
                enrollment=dict(total_source=C['rna_total'], source_high=C['high_reference'],
                    paired_reference_high=hh,paired_reference_low=low, paired_total=hh+low,
                    unmatched_to_paired_counts=[C['high_reference']-hh,C['rna_total']-C['high_reference']-low],
                    high_and_other_fraction_in_reported_paired_comparison=[hh/C['high_reference'],low/(C['rna_total']-C['high_reference'])]))


def authenticate(manifest, directory):
    def load(item):
        k,v=item
        if directory:
            b=(directory/k).read_bytes()
        else:
            with urlopen(Request(v['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=15) as r:
                b=r.read()
        assert len(b)==v['bytes'] and sha256(b).hexdigest()==v['sha256'],k
        return k,b
    with ThreadPoolExecutor() as ex:
        return dict(ex.map(load,manifest['frozen_files'].items()))


def read_original_paper(raw):
    x=fromstring(raw['PMC13639034.1.xml'])
    all_t=' '.join(''.join(x.itertext()).split())
    for term in ('10.1038/s41392-026-03051-2','github.com/AI4Path-Lab/Hmodel','n = 176; 96 basal-like and 80 classical',
                 'n = 361; 115 basal-like and 246 classical','identified a dominant co-expression community containing 46 genes',
                 'p = 0.0027','p = 0.449','test AUROC of 0.873'):
        assert term in all_t,term
    ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    with ZipFile(BytesIO(raw['41392_2026_3051_MOESM1_ESM.docx'])) as z:
        d=fromstring(z.read('word/document.xml'))
    txt=' '.join(''.join(v.text or '' for v in i.findall('.//w:t',ns)) for i in d.findall('.//w:p',ns))
    for k in ('180 patients from the TCGA-PAAD cohort and 617 patients','797 patients, including 188 high-confidence cases',
              'strict separation between training and evaluation data','only the training samples within each fold'):
        assert k in txt,k
    genes=list(csv.reader(StringIO(raw['25ablation.csv'].decode('utf-8-sig'))))
    assert genes[0]==['gene'] and len(genes)==27 and len(set(v[0] for v in genes[1:]))==26


def main():
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group()
    g.add_argument('--online',action='store_true')
    g.add_argument('--raw-dir',type=Path)
    cli=p.parse_args()
    source=json.loads(SOURCE.read_text(encoding='utf8'))
    t=toy()
    n=paper_stats(source)
    if cli.online or cli.raw_dir:
        raw=authenticate(source,cli.raw_dir)
        read_original_paper(raw)
        run_source_counterfactual(raw,t)
    print(json.dumps(dict(synthetic_unit_controls=t, publication_checks=n, scope='aggregate published numbers and synthetic controls'),indent=2))


if __name__=='__main__':
    main()
