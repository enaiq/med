#!/usr/bin/env python3
"""Aggregate diagnostic operating-point/curve and Cox-Wald audit for An et al."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import re
import urllib.request
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np
from scipy.stats import norm

HERE=Path(__file__).resolve().parent
W='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'


def inputs(cache,offline,cfg):
    cache.mkdir(parents=True,exist_ok=True)
    def read(x):
        k,s=x; p=cache/s['file']
        if not p.exists():
            if offline:raise FileNotFoundError(p)
            tmp=p.with_suffix(p.suffix+'.part')
            req=urllib.request.Request(s['url'],headers={'User-Agent':'PublishedAggregateDataAudit/1.0'})
            with urllib.request.urlopen(req,timeout=80) as r,tmp.open('wb') as out:
                while block:=r.read(1024*1024):out.write(block)
            tmp.replace(p)
        with p.open('rb') as f:
            if hashlib.file_digest(f,'sha256').hexdigest()!=s['sha256']:raise ValueError(f'Source bytes changed: {p.name}')
        return k,p
    with ThreadPoolExecutor(max_workers=3) as p:
        return dict(p.map(read,cfg['replay'].items()))


def words(t):
    return ' '.join(t.replace('–','-').replace('−','-').split())


def publication(xml):
    x=ET.parse(xml)
    assert any(z.get('pub-id-type')=='doi' and z.text=='10.1038/s41392-026-02815-0' for z in x.iter('article-id'))
    p=' '.join(words(''.join(z.itertext())) for z in x.iter('p'))
    for wanted in ['GSE164121 cohort of 80 slides with 80 patients after exclusion of one unreadable case',
                   'approximately 4.5 to 1','During training, we employed balanced mini-batch sampling',
                   '13.6%','GSE164121 validation cohort: An independent in-house cohort of 81 patients',
                   '0.697 in the AMC discovery dataset','0.800 in the GSE164121 dataset','0.661 in the Ajou dataset',
                   'low prevalence of RB1-Bi (5.1-8.3%)']:
        assert wanted in p,wanted
    return {'original_figure_4b_transcribed_preprocessing_labels':['Test set resampling','Importance weighting'],
            'method_balanced_minibatches_training':True,'dataset_method_one_GSE164121_unreadable_removed':True,
            'paper_earlier_GSE_cohort_n':81,'paper_earlier_GSE_RB1_Bi_percent':13.6,
            'paper_GSE_pathology_case_and_slide_n':80,'paper_GENOMIC_AMC_N':206,'paper_Ajou_slide_N':79,
            'paper_overall_TCGA_development_patients':347,'paper_overall_TCGA_development_slides':628}


def doc_tables(path,expected_images):
    with ZipFile(path) as z:
        t=ET.fromstring(z.read('word/document.xml'))
        for image,digest in expected_images.items():
            assert hashlib.sha256(z.read(image)).hexdigest()==digest
    active=0;out={}
    for node in t.find(W+'body'):
        if node.tag==W+'p':
            s=words(''.join(a.text or '' for a in node.iter(W+'t')))
            m=re.match(r'Supplementary Table (\d+)\.',s)
            if m:active=int(m[1])
        if node.tag==W+'tbl':
            rows=[]
            for r in node.findall(W+'tr'):
                rows.append([words(''.join(t.text or '' for t in c.iter(W+'t'))) for c in r.findall(W+'tc')])
            out.setdefault(active,[]).append(rows)
    return out


def bounds(r,s,p):
    # same binary positive label. ROC has a guaranteed rectangle. PR has a guaranteed triangle.
    return {'ROC_single_binary':r*s,'ROC_equal_weight_average_binary':max(0.,r+s-1),
            'PR_single_binary':.5*r*p,'PR_equal_weight_average_binary':.5*max(0.,r+p-1),
            'TPR_implied_by_binary_macro_recall_and_class_specificity':2*r-s,
            'ROC_equal_weight_macro_recall_binary_specificity':max(0.,2*r-1),
            'PR_equal_weight_macro_P_R_binary_specificity':.5*max(0.,2*p-1+2*r-s-1),
            'PR_equal_weight_macro_P_R_without_specificity':.5*max(0.,2*p+2*r-3)}


def diagnostic(cfg):
    out=[]
    for v in cfg['published_metrics']:
        r=v['recall'];s=v['specificity'];p=v['precision']
        b=bounds(r,s,p)
        # Roundoff on numbers printed in Fig. 4e as percentages with two decimals, and S14 as fractions with three.
        u=.0005 if v['source']=='S14' else .00005
        margin={k:b[k]-v['auroc'] for k in b if k.startswith('ROC_')}
        if 'auprc' in v:margin.update({k:b[k]-v['auprc'] for k in b if k.startswith('PR_')})
        lower={'ROC_equal_weight_average_binary':max(0.,r+s-1-2*u),
               'ROC_equal_weight_macro_recall_binary_specificity':max(0.,2*r-1-2*u),
               'PR_equal_weight_average_binary':.5*max(0.,r+p-1-2*u),
               'PR_equal_weight_macro_P_R_binary_specificity':.5*max(0.,2*p+2*r-s-2-5*u)}
        conservative={k:lower[k]-(v['auroc']+u if k.startswith('ROC_') else v['auprc']+.0005)
                      for k in lower if k.startswith('ROC_') or 'auprc' in v}
        out.append({**v,'minimum_bounds':b,'gap_lower_bound_minus_reported_area':margin,
                    'gap_under_worst_printing_roundoff_only':conservative})
    q={v['name']:v for v in out}
    for z in ['TCGA_LIHC_validation','AMC_grade_III_IV','GSE164121_validation']:
        assert q[z]['gap_under_worst_printing_roundoff_only']['ROC_equal_weight_average_binary']>0
    for z in ['AMC_discovery_validation','GSE164121_validation','Ajou_validation','AMC_grade_III_IV']:
        assert q[z]['gap_under_worst_printing_roundoff_only']['PR_equal_weight_average_binary']>0
        assert q[z]['gap_under_worst_printing_roundoff_only']['PR_equal_weight_macro_P_R_binary_specificity']>0
    return out


def rate_options(n,x,u):
    return [i for i in range(n+1) if x-u-1e-12<=i/n<=x+u+1e-12]


def split_controls(doc,cfg):
    sheets=doc[13]
    t=[]
    for q in sheets:
        assert q[1][0]=='RB1-nonBi' and q[2][0]=='RB1-Bi'
        n=[int(a.split(' ')[0]) for a in q[3][1:4]]
        pos=[int(a.split(' ')[0]) for a in q[2][1:4]]
        t.append({'n_by_split':n,'positive_n_by_split':pos,'negative_n_by_split':[a-b for a,b in zip(n,pos)]})
    assert t[0]['n_by_split']==[173,139,35] and t[1]['n_by_split']==[307,259,62]
    assert [t[0]['positive_n_by_split'][-1],t[1]['positive_n_by_split'][-1]]==[6,11]
    v=next(q for q in cfg['published_metrics'] if q['name']=='TCGA_LIHC_validation')
    s={}
    for label,f in zip(('patients','slides'),t):
        a=f['positive_n_by_split'][-1];b=f['negative_n_by_split'][-1]
        s[label]={'positive_n':a,'negative_n':b,'binary_single_confusion_recall_count_options':rate_options(a,v['recall'],.00005),
                  'binary_single_confusion_specificity_count_options':rate_options(b,v['specificity'],.00005)}
    assert all(not a['binary_single_confusion_recall_count_options'] and not a['binary_single_confusion_specificity_count_options'] for a in s.values())
    return {'case_then_slide_declared_splits':t,'TCGA_validation_count_lattice':s}


def exact_fold_min(P,N):
    # All 3 folds nonempty in each class; enumerate integer allocations up to permuting folds.
    best=1.;solutions=[]
    for p1 in range(1,P-1):
        for p2 in range(p1,P-p1):
            p3=P-p1-p2
            if p3<p2:continue
            for n1 in range(p1+1,N-p2-p3-1):
                for n2 in range(p2+1,N-n1-p3):
                    n3=N-n1-n2
                    if n3<=p3:continue
                    v=(p1/n1+p2/n2+p3/n3)/3
                    if v<best-1e-15:best=v;solutions=[(p1,n1,p2,n2,p3,n3)]
                    elif abs(v-best)<1e-15:solutions.append((p1,n1,p2,n2,p3,n3))
    s=solutions[0]
    exact=(Fraction(s[0],s[1])+Fraction(s[2],s[3])+Fraction(s[4],s[5]))/3
    return {'exact_minimum_as_rational':str(exact),'exact_minimum_rate':float(exact),
            'one_minimizing_aggregate_fold_pos_total_allocation':[list(s[0:2]),list(s[2:4]),list(s[4:6])],
            'analytic_Cauchy_lower':(math.sqrt(P-2)+2)**2/(3*N)}


def prevalence(cfg):
    g=cfg['GSE164121_pr_baseline']
    assert g==.051
    pre=rate_options(81,.136,.0005)
    assert pre==[11]
    eligible=[pre[0]-1,pre[0]]
    pooled=[i/80 for i in eligible]
    lowest={str(p):exact_fold_min(p,80) for p in eligible}
    assert min(q['exact_minimum_rate'] for q in lowest.values())>.0515
    assert not rate_options(80,g,.0005)
    return {'numerators_giving_published_13_6_percent_at_n81':pre,
            'eligible_numerators_after_one_total_exclusion':eligible,
            'eligible_pooled_rates_at_n80':pooled,'S13b_printed_baseline':g,
            'all_counts_that_round_to_S13b_at_n80':rate_options(80,g,.0005),
            'min_equal_weight_mean_if_three_disjoint_exhaustive_binary_valid_folds':lowest,
            'AMC_positive_count_control_consistent_with_printed_prev_0_083_at_206':rate_options(206,.083,.0005),
            'Ajou_positive_count_control_consistent_with_printed_prev_0_076_at_79':rate_options(79,.076,.0005)}


def parse_bound(x):
    d=Decimal(x)
    h=Decimal(5).scaleb(d.as_tuple().exponent-1)
    return (float(d-h),float(d+h))


def cox(tables):
    out={}
    for k in [8,9,10,11]:
        tab,=tables[k]
        available=0;bad=[]
        for row in tab:
            if len(row)!=7:continue
            for j,mode in [(1,'univariate'),(4,'multivariate')]:
                m=re.fullmatch(r'([0-9.]+)\s*-\s*([0-9.]+)',row[j+1])
                if not m or not re.fullmatch(r'[0-9.]+',row[j]):continue
                h=float(row[j]);lo=float(m[1]);hi=float(m[2])
                assert min(h,lo,hi)>0
                a,b=parse_bound(row[j]);c,d=parse_bound(m[1]);e,f=parse_bound(m[2])
                low,high=math.sqrt(c*e),math.sqrt(d*f);available+=1
                if max(a,low)<=min(b,high):continue
                w={'variable':row[0],'fit':mode,'printed_HR':h,'printed_CI':[lo,hi],'printed_P':row[j+2],
                   'HR_rounding_range':[a,b],'CI_log_Wald_geometric_center_at_printed_values':math.sqrt(lo*hi),
                   'all_CI_log_Wald_geometric_centers_over_rounding_box':[low,high]}
                if re.fullmatch(r'[0-9.]+',row[j+2]):
                    p=float(row[j+2])
                    se=abs(math.log(h))/norm.isf(p/2)
                    w['HR_P_implied_Wald_interval_using_rounded_values']=[math.exp(math.log(h)-1.96*se),math.exp(math.log(h)+1.96*se)]
                bad.append(w)
        out['S'+str(k)]={'assessable_intervals_n':available,'incompatible_with_geometric_center_after_rounding':bad}
    a,b=3.32-.005,3.32+.005
    lo,hi=1.93,5.72
    assert a<math.sqrt(lo*hi)<b
    assert any(v['variable']=='RB1-Mono' and v['fit']=='multivariate' for v in out['S8']['incompatible_with_geometric_center_after_rounding'])
    return {'all_tables':out,'abstract_and_S8_RB1_Bi_positive_control':{'HR':3.32,'CI':[lo,hi],'geometric_center':math.sqrt(lo*hi)}}


def controls():
    # Same score and label, once unweighted and once with an explicit toy shift in test weights.
    pos=[.9,.15,.12,.10];neg=[.8,.78,.75,.05]
    wa=[1,1,1,1];wb=[9,1,1,1];wc=[1,1,1,9]
    def ex(pp,nn):
        R=sum(w for v,w in zip(pos,pp) if v>=.5)/sum(pp)
        S=sum(w for v,w in zip(neg,nn) if v<.5)/sum(nn)
        a=sum((int(x>y)+.5*int(x==y))*u*v for x,u in zip(pos,pp) for y,v in zip(neg,nn))/(sum(pp)*sum(nn))
        assert a>=R*S
        return {'ROC':a,'TPR':R,'TNR':S,'bound':R*S}
    basic=ex(wa,wa);weighted=ex(wb,wc)
    assert basic['ROC']<weighted['bound']
    return {'matching_score_weights_synthetic_positive':basic,'matching_shifted_weights_synthetic_positive':weighted,
            'mixed_weight_compatible_explanation_example':{'unweighted_ROC':basic['ROC'],'weighted_threshold_product':weighted['bound']}}


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path,default=HERE/'source_cache')
    p.add_argument('--offline',action='store_true')
    a=p.parse_args()
    cfg=json.loads((HERE/'sources.json').read_text())
    files=inputs(a.cache,a.offline,cfg)
    m=cfg['figure_transcriptions']
    d=doc_tables(files['supplement'],cfg['docx_image_sha256'])
    out={'publication':publication(files['article_xml']),
         'diagnostic_bounds':diagnostic(m),
         'three_external_folds_transcribed':m['external_fold_ROC_PR'],
         'split_controls':split_controls(d,m),
         'validation_baseline_prevalence':prevalence(m),
         'Cox_log_Wald':cox(d),
         'controls':controls()}
    print(json.dumps(out,indent=2,ensure_ascii=False))


if __name__=='__main__':
    main()
