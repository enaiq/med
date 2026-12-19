#!/usr/bin/env python3
"""Aggregate-only reconstruction of Liu 2024/Dong 2022 iCCA cohort provenance."""
import argparse
import concurrent.futures
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import re
import urllib.request
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np
from openpyxl import load_workbook
from scipy.stats import chi2

HERE=Path(__file__).resolve().parent
W='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
AA=dict(zip('Ala Arg Asn Asp Cys Gln Glu Gly His Ile Leu Lys Met Phe Pro Ser Thr Trp Tyr Val Ter'.split(),'ARNDCQEGHILKMFPSTWYV*'))
ONE=set(AA.values())
PAT=re.compile(r'p\.\(?([A-Za-z*]{1,3})(\d+)([A-Za-z*]{1,3})\)?$')
LABS={
    'AFP':('AFP (ng/mL)','Preoperative serum AFP（ng/mL）'),
    'CA19_9':('CA19-9 (U/mL)','CA19-9, carbohydrate antigen 19-9 (U/mL)'),
    'CEA':('CEA (ng/mL)','CEA, carcinoembryonic antigen (μg/L)'),
    'ALT':('ALT (U/L)','ALT, aminoleucine transferase (U/L)'),
    'albumin':('Albumin (g/L)','ALB, albumin, (g/L)'),
    'total_bilirubin':('TB (μmol/L)','TB: total bilirubin (μmol/L)'),
    'GGT':('GGT (U/L)','γ-GT, γ-glutamyltransferase (U/L)'),
}


def clean(v):
    return ' '.join(v.replace('‐','-').replace('−','-').replace('–','-').split())


def read_inputs(cache,offline):
    cache.mkdir(parents=True,exist_ok=True)
    def read(q):
        key,s=q
        p=cache/s['file']
        if not p.exists():
            if offline:
                raise FileNotFoundError(p)
            tmp=p.with_suffix(p.suffix+'.part')
            req=urllib.request.Request(s['url'],headers={'User-Agent':'PublishedAggregateDataAudit/1.0'})
            with urllib.request.urlopen(req,timeout=110) as r,tmp.open('wb') as w:
                while data:=r.read(2**20):w.write(data)
            tmp.replace(p)
        with p.open('rb') as f:
            if hashlib.file_digest(f,'sha256').hexdigest()!=s['sha256']:
                raise ValueError(f'Source snapshot changed: {p.name}')
        return key,p
    cfg=json.loads((HERE/'sources.json').read_text())['replay']
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        return dict(pool.map(read,cfg.items()))


def rows(w,name):
    r=iter(w[name].values);next(r);h=next(r)
    return [dict(zip(h,z)) for z in r if z[0] is not None]


def labels(s):
    m=PAT.search(str(s))
    if not m:return None
    before,pos,after=m.groups()
    parse=lambda a:a if a in ONE else AA.get(a)
    before,after=parse(before),parse(after)
    if before is None or after is None or before==after:return None
    return (before,int(pos),after)


def variants(rows,id_col,chr_col,gene_col,prot_col,kind_col,kind):
    q=defaultdict(set)
    for d in rows:
        if d[kind_col]!=kind: continue
        code=labels(d[prot_col])
        if code is None:continue
        gene=str(d[gene_col]).strip().upper()
        chrom=str(d[chr_col]).strip().lower().removeprefix('chr')
        assert gene and chrom and d[id_col] is not None
        q[d[id_col]].add((chrom,gene,code))
    return dict(q)


def match_summary(left,right,threshold=3):
    L=Counter(t for a in left.values() for t in a)
    R=Counter(t for a in right.values() for t in a)
    rare={t for t in L.keys()&R.keys() if L[t]==R[t]==1}
    wide=Counter();strict=Counter();candidate=[];remaining=Counter()
    for l,a in left.items():
        for r,b in right.items():
            shared=a&b
            k=len(shared);u=len(shared&rare)
            wide[k]+=1;strict[u]+=1
            if u>=threshold:
                candidate.append((l,r,k,u))
            else:
                remaining[k]+=1
    return candidate,{'all_pairs_n':len(left)*len(right),'shared_cohort_singleton_markers_n':len(rare),
                      'shared_all_missense_count_across_all_pairs_histogram':dict(sorted(wide.items())),
                      'shared_singleton_count_across_all_pairs_histogram':dict(sorted(strict.items())),
                      'shared_all_non_candidate_histogram':dict(sorted(remaining.items())),
                      'candidate_n':len(candidate),'candidate_distinct_Liu_records_n':len({l for l,r,*_ in candidate}),
                      'candidate_distinct_Dong_records_n':len({r for l,r,*_ in candidate}),
                      'candidate_singleton_counts_histogram':dict(sorted(Counter(u for l,r,k,u in candidate).items()))}


def synthetic_control():
    assert labels('p.Arg401His')==labels('NM_00.2:p.R401H')==('R',401,'H')
    assert labels('p.Gly2Gly') is None and labels('p.Ala3fs') is None
    # One intact re-keyed 4-marker set; an unrelated set shares only one otherwise unique marker.
    a={'case_A':{'m0','m1','m2','m3'},'case_B':{'m4','m5'},'case_C':{'m6','m7'}}
    b={'other_9':{'m0','m1','m2','m3'},'other_4':{'n1','n2','m5'},'other_1':{'n3','n4'}}
    c,s=match_summary(a,b)
    assert c==[('case_A','other_9',4,4)]
    assert s['shared_all_non_candidate_histogram']=={0:7,1:1}
    return {'pairs':9,'intact_rekeyed_control_candidates':1,'noncandidate_singleton_match_max':1}


def number(x):
    try:return float(x)
    except (TypeError, ValueError):return np.nan


def sex(x):
    s=str(x).strip().lower()
    return {'m':'male','f':'female'}.get(s,s)


def hb(x):
    return {1:'positive',0:'negative'}.get(x,str(x).strip().lower())


def assays_and_confirmations(lc,rc,c,d_book):
    # Source identifiers are used in memory for row association only.
    la={x['Seq ID']:x for x in lc if isinstance(x['Patient ID'],int) and isinstance(x['Seq ID'],str) and x['Seq ID'].startswith('T')}
    da={int(x['Patient_ID']):x for x in rc if re.fullmatch(r'\d+',str(x['Patient_ID']))}
    assert len(la)==116 and len(da)==262
    prot={i for i,x in da.items() if x['Proteome']=='Yes'}
    hdr=next(d_book['S1D. proteins expression'].iter_rows(min_row=3,max_row=3,values_only=True))
    ids=[x for x in hdr if isinstance(x,int)]
    assert len(ids)==len(set(ids))==214 and set(ids)==prot
    matches=[(la[l],da[r]) for l,r,*_ in c]
    lab={}
    for k,(a,b) in LABS.items():
        pairs=[(number(l[a]),number(r[b])) for l,r in matches]
        obs=[abs(z-y) for z,y in pairs if np.isfinite(z) and np.isfinite(y)]
        lab[k]={'numeric_pairs_n':len(obs), 'agree_within_1e_minus_8':int(sum(d<1e-8 for d in obs))}
    age0=sum(number(a['Age (years)'])==number(b['Age']) for a,b in matches)
    age1=sum(abs(number(a['Age (years)'])-number(b['Age']))==1 for a,b in matches)
    bt=sum(hb(a['HBsAg'])==hb(b['HBsAg  (1, positive; 0, negative)']) for a,b in matches)
    sexn=sum(sex(a['Sex'])==sex(b['Sex']) for a,b in matches)
    masked_count=sum(r in prot for l,r,*_ in c)
    total=sum(lab[k]['numeric_pairs_n'] for k in ('AFP','CA19_9','CEA'))
    equal=sum(lab[k]['agree_within_1e_minus_8'] for k in ('AFP','CA19_9','CEA'))
    assert (masked_count,sexn,age0,age1,total,equal)==(7,9,8,1,22,22)
    assert sum(da[r]['WES_seq']=='Yes' for l,r,*_ in c)==9
    return {'Liu_T_clinical_case_n':len(la),'Dong_clinical_case_n':len(da),
            'Dong_clinical_proteome_yes_n':len(prot),'Dong_proteome_S1D_case_columns_n':len(ids),
            'Dong_S1A_Proteome_Yes_equals_S1D_column_key_set':True,
            'cross_cohort_candidates_with_Dong_proteome_n':int(masked_count),
            'cross_cohort_candidates_without_Dong_proteome_n':len(matches)-int(masked_count),
            'cross_cohort_candidates_with_Dong_WES_yes_n':9,
            'same_sex_n':int(sexn),'same_age_integer_years_n':int(age0),
            'age_disagrees_by_one_year_n':int(age1),'same_HBsAg_n':int(bt),
            'bulk_independent_clinical_comparisons':lab,
            'prespecified_AFP_CA19_9_CEA_numeric_n':total,'prespecified_AFP_CA19_9_CEA_equal_n':equal,
            'direct_integer_part_Liu_labels_equals_Dong_labels_n':sum(int(l[1:])==r for l,r,*_ in c)}


def logrank(time,event,group):
    g=np.unique(group); score=np.zeros(len(g)); v=np.zeros((len(g),len(g)))
    for tt in np.unique(time[event]):
        n=np.array([np.sum((time>=tt)&(group==i)) for i in g],float)
        d=np.array([np.sum((time==tt)&event&(group==i)) for i in g],float)
        N=n.sum();D=d.sum();p=n/N
        score+=d-D*p
        if N>1:v+=D*(N-D)/(N-1)*(np.diag(p)-np.outer(p,p))
    stat=score[:-1]@np.linalg.solve(v[:-1,:-1],score[:-1])
    return {'chi_square':float(stat),'degrees_of_freedom':len(g)-1,'P':float(chi2.sf(stat,len(g)-1))}


def km(t,e):
    s=1.;mid=None
    for tt in np.unique(t[e]):
        s*=1.-float(np.sum((t==tt)&e))/np.sum(t>=tt)
        if mid is None and s<=.5:mid=float(tt)
    return {'n':len(t),'death_events':int(e.sum()),'observed_followup_max_months':float(t.max()),
            'number_still_at_risk_at_60_month':int(np.sum(t>=60)),
            'KM_median_OS_months':mid,'KM_after_final_death_event':float(s)}


def survival(lc):
    x=[r for r in lc if isinstance(r['Patient ID'],int) and isinstance(r['Seq ID'],str) and r['Seq ID'].startswith('T')]
    t=np.array([number(r['OS (months)']) for r in x]);e=np.array([r['OS Status']=='Yes' for r in x])
    g=np.array([r['Metabolic subtype'] for r in x])
    assert len(t)==116 and all(np.isfinite(t))
    results={}
    for z in ('S1','S2','S3'):
        mask=g==z;results[z]=km(t[mask],e[mask])
    assert [z['n'] for z in results.values()]==[24,43,49]
    assert results['S1']['KM_median_OS_months'] is None
    assert results['S1']['observed_followup_max_months']==50.73333
    assert round(results['S2']['KM_median_OS_months'],1)==20.5
    assert e.sum()==55
    fit=logrank(t,e,g);assert fit['P']<.001
    return {'n_with_times':len(t),'n_events':int(e.sum()),'KM_by_group':results,'logrank_Fig1c':fit,
            'S1_reported_prose_median_threshold_months':60,
            'S2_reported_prose_median_months':20.5}


def prose(z):
    x=ET.parse(z['Liu_xml'])
    assert any(q.get('pub-id-type')=='doi' and q.text=='10.1002/cac2.12513' for q in x.iter('article-id'))
    section,=[s for s in x.iter('sec') if 'Construction of metabolic subtype predictors' in str(s.findtext('title',''))]
    text=clean(' '.join(''.join(p.itertext()) for p in section.findall('p')))
    assert 'supplemental data from Dong et al.' in text
    assert 'best accuracy' in text and 'in the validation set for each subtype' in text
    assert 'three metabolic subtypes using the same metabolic stratification method' in text
    b=clean(' '.join(''.join(p.itertext()) for p in x.iter('p')))
    assert 'median OS > 60 months' in b and 'median OS = 20.5 months' in b
    with ZipFile(z['Liu_fig_s2']) as f:
        s=ET.fromstring(f.read('word/document.xml'))
    pp=[clean(''.join(v.text or '' for v in q.iter(W+'t'))) for q in s.iter(W+'p')]
    assert any('alluvial diagram of metabolic subtype and proteomic cluster from the validation data shared by Dong' in q for q in pp)
    return {'Dong_validation_doi':'10.1016/j.ccell.2021.12.006','model_classes':['SVM','DNN','RF'],
            'model_selected_using_Dong_validation_accuracy_AUC':True,
            'labels_derived_from_reclustering_Dong_expression_and_alignment':True,
            'Figure1F_read_from_panel':{'Vali_S1':{'selected_family':'SVM','ACC':.88,'AUC':.89},
                                        'Vali_S2':{'selected_family':'DNN','ACC':.76,'AUC':.88},
                                        'Vali_S3':{'selected_family':'DNN','ACC':.77,'AUC':.86}}}


def main():
    a=argparse.ArgumentParser()
    a.add_argument('--cache',type=Path,default=HERE/'source_cache')
    a.add_argument('--offline',action='store_true')
    opt=a.parse_args();z=read_inputs(opt.cache,opt.offline)
    L=load_workbook(z['Liu_tables'],read_only=True,data_only=True)
    R=load_workbook(z['Dong_tables'],read_only=True,data_only=True)
    lv=rows(L,'Supplementary Table S12');rv=rows(R,'S1B. WES mutations')
    a=variants(lv,'Tumor_Sample_Barcode','Chromosome','HUGO_Symbol','Site','Variant_Classification','Missense_Mutation')
    b=variants(rv,'Sample_ID','Chromosome','Gene','HGVSp','Mutation_Type','missense_variant')
    c,m=match_summary(a,b)
    m['Liu_S12_published_total_variant_rows']=len(lv)
    m['Dong_S1B_published_total_variant_rows']=len(rv)
    m['Liu_detectable_missense_profile_n']=len(a)
    m['Dong_detectable_missense_profile_n']=len(b)
    m['Liu_detectable_normalized_distinct_case_marker_count']=sum(map(len,a.values()))
    m['Dong_detectable_normalized_distinct_case_marker_count']=sum(map(len,b.values()))
    assert (len(a),len(b),m['all_pairs_n'])==(115,251,28865)
    assert m['candidate_singleton_counts_histogram']=={4:2,9:2,14:1,15:1,19:1,23:1,26:1}
    assert m['candidate_distinct_Liu_records_n']==m['candidate_distinct_Dong_records_n']==len(c)==9
    assert m['shared_all_non_candidate_histogram']=={0:28631,1:225}
    lc=rows(L,'Supplementary Table S1');rc=rows(R,'S1A. Clinical info')
    out={'variant_fingerprint':m,'unlinked_control':synthetic_control(),
         'candidate_group_followup':assays_and_confirmations(lc,rc,c,R),'evaluation':prose(z),
         'OS':survival(lc)}
    L.close();R.close()
    print(json.dumps(out,ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()
