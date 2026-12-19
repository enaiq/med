#!/usr/bin/env python3
"""Aggregate-only audit of the official PanSeer releases. Python, numpy and openpyxl."""
import argparse
from collections import Counter
import hashlib
import html
import json
from math import comb
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unicodedata
from urllib.request import Request,urlopen
import numpy as np
from openpyxl import load_workbook

HERE=Path(__file__).resolve().parent
GROUPS=('Healthy','Post-Diagnosis','Pre-Diagnosis')
SETS=('Leave-In','Leave-Out')


def xrows(path):
    book=load_workbook(path,read_only=True,data_only=True)
    try:
        return list(book.active.values)
    finally:
        book.close()


def registry(path):
    s=json.loads(path.read_text())
    p=s['protocolSection']
    ss=p['statusModule']
    return {'nct':p['identificationModule']['nctId'],
            'official_title':p['identificationModule'].get('officialTitle'),
            'target':p['designModule']['enrollmentInfo'],
            'study_status':ss['overallStatus'],
            'last_update_posted':ss['lastUpdatePostDateStruct']['date'],
            'start':ss['startDateStruct']['date'],
            'primary_completion':ss['primaryCompletionDateStruct'],
            'results_posted':s['hasResults']}


def norm(s):
    return ' '.join(unicodedata.normalize('NFKC',html.unescape(re.sub(r'</?[A-Za-z][^>]*>|<!--[\s\S]*?-->',' ',s))).lower().replace('–','-').replace('−','-').split())


def htmltext(path):
    return norm(path.read_bytes().decode('utf-8',errors='replace'))


def pdftext(path):
    return norm(subprocess.run(['pdftotext','-layout',str(path),'-'],check=True,
                               capture_output=True).stdout.decode())


def need(s, terms, name):
    for t in terms:
        assert norm(t) in s, (name,t)


def binom_cdf(n,k,p):
    if k<0:return 0.0
    if k>=n:return 1.0
    return sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(k+1))


def q_from_cdf(n,k,q):
    lo,hi=0.0,1.0
    for _ in range(57):
        x=(lo+hi)/2
        if binom_cdf(n,k,x)>q:lo=x
        else:hi=x
    return (lo+hi)/2


def cp(k,n):
    return [0 if k==0 else q_from_cdf(n,k-1,.975),
            1 if k==n else q_from_cdf(n,k,.025)]


def r6(x):return round(float(x),6)


def metrics(rows, threshold=None):
    def called(r):
        return r[14]=='Cancer' if threshold is None else r[13]>=threshold
    def right(r):
        return called(r)==(r[5]!='Healthy')
    out={}
    for setname in SETS:
        for g in GROUPS:
            data=[r for r in rows if r[4]==setname and r[5]==g]
            n=len(data); k=sum(right(r) for r in data)
            out[setname+' / '+g]={'hits':k,'n':n,'pct':r6(k/n*100),
                          'cp95_pct':[r6(100*v) for v in cp(k,n)]}
            if g=='Pre-Diagnosis':
                for y in range(1,5):
                    d=[r for r in data if r[7]==y]
                    nn=len(d); kk=sum(right(r) for r in d)
                    out[setname+' / before-bin '+str(y)]={'hits':kk,'n':nn,
                            'pct':r6(kk/nn*100),'cp95_pct':[r6(100*v) for v in cp(kk,nn)]}
    return out


def finite_threshold(rows):
    neg=max(r[13] for r in rows if r[14]=='Healthy')
    pos=min(r[13] for r in rows if r[14]=='Cancer')
    return {'largest_healthy_strict_lower':neg,'smallest_cancer_inclusive_upper':pos}


def derive(d,run_cv=True):
    for x in json.loads((HERE/'sources.json').read_text())['sources']:
        if not x['reproduce']:continue
        p=d/x['file']
        if x['comparison']=='sha256':
            assert hashlib.sha256(p.read_bytes()).hexdigest()==x['sha256'],p.name
    p=xrows(d/'pan-metadata.xlsx')
    g=xrows(d/'pan-author-metadata.xlsx')
    assert p[0]==g[0] and len(p[0])==28
    pub={r[0]:r for r in p[1:] if r[0] is not None}
    git={r[0]:r for r in g[1:] if r[0] is not None}
    assert len(pub)==len(git)==828 and pub.keys()==git.keys()
    assert sum(r[0] is not None for r in p[1:])==len(pub)
    dd={p[0][i]:sum(r[i]!=git[k][i] for k,r in pub.items()) for i in range(28)}
    assert dd['LR Call']==14 and sum(dd.values())==14,dd
    keys_changed=[k for k,r in pub.items() if r[14]!=git[k][14]]
    changed=Counter(' / '.join((pub[k][4],pub[k][5],git[k][14],pub[k][14])) for k in keys_changed)
    years={k:dict(sorted(Counter(r[3] for r in pub.values() if r[4]==k and r[5]=='Healthy').items()))
           for k in SETS}
    n2=sum(x for yy in years.values() for y,x in yy.items() if y>=2011)
    assert n2==235
    shifts=[]
    for off in range(10):
        group=lambda r:(r[2],(int(r[1])-off)//10)
        a=Counter(group(r) for r in pub.values() if r[5]=='Healthy')
        b=Counter(group(r) for r in pub.values() if r[5]!='Healthy')
        shifts.append(sum((a-b).values()))
    assert min(shifts)==18
    steps=load_workbook(d/'pan-steps.xlsx',read_only=True,data_only=True)
    try:
        cutoff=float(steps.active['A3'].value.split('>=')[1].split(':')[0])
    finally:
        steps.close()
    assert cutoff==.531
    agree={k:sum((r[13]>=cutoff)==(r[14]=='Cancer') for r in val.values())
           for k,val in [('publisher',pub),('author',git)]}
    assert agree=={'publisher':814,'author':828}
    compat_at_581=sum((r[13]>=.581)==(r[14]=='Cancer') for r in pub.values())
    assert compat_at_581==828
    scores=[pub[k][13] for k in keys_changed]
    published=metrics(pub.values()); auth=metrics(git.values()); instruction=metrics(pub.values(),cutoff)
    assert published['Leave-Out / Healthy']['hits']==199
    assert published['Leave-Out / Pre-Diagnosis']['hits']==93
    assert published['Leave-In / Pre-Diagnosis']['hits']==85
    t={}
    for file,fn in [('pan-main.pdf',pdftext),('consensus-doi.html',htmltext),('consensus.html',htmltext),
                    ('caca.html',htmltext),('pan-fudan-2020.html',htmltext),('can.html',htmltext),('pan-supp.pdf',pdftext),('consensus-cast.pdf',pdftext)]:
        t[file]=fn(d/file)
    need(t['pan-main.pdf'],['in the 143','191 pre-diagnosis samples','solely developed to detect cancer regardless of',
                           'within 4 years','least five','using a random number generator'], 'PanSeer primary')
    need(t['consensus-doi.html'],['基于液体活检技术的多癌种联合筛查专家共识'],'journal DOI landing page')
    need(t['consensus.html'],['基于cfdna片段组学的panseer','97.8%','83.5%','non-invasive early detection of cancer'],'CAST official journal full text')
    need(t['consensus-cast.pdf'],['cfdna 片段组学的 panseer','87.4%','83.5%'],'journal original PDF')
    need(t['caca.html'],['cancerseek','26种不同癌症','baker m, cameron j m, sala a',
                        'multicancer early detection with a spectroscopic liquid biopsy platform','常规筛查最多早4年'], 'CACA official')
    need(t['pan-fudan-2020.html'],['414个随访超过10年','98名未确诊之前1-4年','94.7%'], 'Fudan official')
    need(t['can.html'],['87.4%','97.8%','82.4%','3,724','53.5%','98.1%'], 'Bao author version')
    need(t['pan-supp.pdf'],['score_leaveout.loc[negative_leaveout] < 0.581',
                           'score_leavein.loc[negative_leavein] < 0.581'],'published Supplementary Note 1')
    desc=norm(__import__('zipfile').ZipFile(d/'pan-extra.docx').read('word/document.xml').decode())
    need(desc,['score and call for 10 sets'],'publisher dataset descriptions')
    early={k:[sum(r[14]=='Cancer' for r in a),len(a)] for k,v in [('publisher',pub),('author',git)]
           for a in [[r for r in v.values() if r[4]=='Leave-Out' and r[5]=='Post-Diagnosis' and r[8]=='Early (I/II)']]}
    assert early=={'publisher':[26,32],'author':[26,32]}
    out={'releases':{'analysis_rows_each':len(pub),'common_column_mismatches':{k:v for k,v in dd.items() if v},
                     'changed_calls_author_to_publisher':dict(sorted(changed.items())),
                     'scores_of_changed_calls_range':[min(scores),max(scores)],
                     'publisher_call_interval':finite_threshold(pub.values()),
                     'author_call_interval':finite_threshold(git.values()),
                     'published_workbook_cutoff':cutoff,'annotation_agreement_at_documented_cutoff':agree,
                     'publisher_label_agreement_at_point_581':compat_at_581},
         'printed_flags':{'n_in_results_paragraph':143,'selected_pre_diagnosis_n':191,
                          'planned_case_frame':575,'first_pre_diagnosis_selection':221,
                          'published_test_before_bin3_pct':93.6,'dataset_description_number_of_cv_sets':10},
         'published_source_metrics':published,'author_release_metrics':auth,'using_s3_documented_cutoff':instruction,
         '2022_reference_panSeer_part_early_stage':{
           'both_S2_releases':early, 'sensitivity_pct':r6(26/32*100),
           'paper_2022_printed_sensitivity_pct':81.3,'paper_2022_printed_specificity_pct':93.7},
         'control_draw_years':years,'controls_drawn_2011_or_later':n2,'controls_total':414,
         'minimum_mismatched_if_fixed_10y_bands':shifts,
         'registration_snapshots':{k:registry(d/k) for k in ('pan-fu-reg.json','jinling-reg.json')},
         'numeric_comparators':{'CanScan_prospective_abstract':{'total':3724,'sensitivity_pct':53.5,'specificity_pct':98.1},
                                'DETECT_A':{'first_detected':26,'all_cancers':96,'pct':r6(26/96*100)}}}
    if run_cv:
        z=xrows(d/'pan-split.xlsx')
        cv=z[0][3:]
        assert tuple(f'CV_{i}' for i in range(1000))==cv
        assert len({r[0] for r in z[6:]})==len(z[6:])==828
        labels=[(r[1],r[2]) for r in z[6:]]
        assert all((pub[r[0]][5],pub[r[0]][4])==(r[1],r[2]) for r in z[6:])
        vals=np.asarray([[float(x) if isinstance(x,(int,float)) else np.nan for x in r[3:]] for r in z[6:]])
        err=np.abs(np.nanmean(vals,axis=1)-np.asarray([pub[r[0]][13] for r in z[6:]]))
        assert np.max(err)<1e-8
        first=np.asarray([r[3:] for r in z[1:4]],float)
        tests={}
        for i,kind in enumerate(('Post-Diagnosis','Pre-Diagnosis','Healthy')):
            allmask=np.asarray([g0==kind for g0,s0 in labels])
            innermask=np.asarray([g0==kind and s0=='Leave-In' for g0,s0 in labels])
            outer=allmask & ~innermask
            group={}
            for name,flag in [('combined',allmask),('inner',innermask),('locked_test',outer)]:
                n=np.isfinite(vals[flag]).sum(axis=0)
                fractions=first[i]*n
                group[name]={'denominators':sorted(set(map(int,n))),
                             'printed_column_rates_compatible_with_integer_hits':
                               int((np.abs(fractions-np.rint(fractions))<1e-5).sum())}
            tests[kind]=group
        assert all(x['combined']['printed_column_rates_compatible_with_integer_hits']==1000 and
                   x['locked_test']['printed_column_rates_compatible_with_integer_hits']==0 and
                   x['inner']['printed_column_rates_compatible_with_integer_hits']==0 for x in tests.values())
        out['published_cv']={'columns':len(cv),'sample_vectors':len(z[6:]),
                             'max_difference_from_final_scores':float(f'{np.max(err):.6g}'),
                             'rows_correct_to_tolerance_1e_minus_8':int((err<1e-8).sum()),
                             'disjoint_scope_reconstruction':tests}
    return out


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--raw-dir',type=Path)
    ap.add_argument('--skip-full-splits',action='store_true')
    a=ap.parse_args()
    if a.raw_dir:
        print(json.dumps(derive(a.raw_dir,not a.skip_full_splits),ensure_ascii=False,indent=2))
        return
    with tempfile.TemporaryDirectory(prefix='panseer-audit-') as tmp:
        d=Path(tmp)
        for f in json.loads((HERE/'sources.json').read_text())['sources']:
            if f['reproduce']:
                with urlopen(Request(f['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=25) as x:
                    data=x.read(24_000_001)
                assert len(data)<=24_000_000
                (d/f['file']).write_bytes(data)
        print(json.dumps(derive(d,not a.skip_full_splits),ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()

