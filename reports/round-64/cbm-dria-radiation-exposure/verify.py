#!/usr/bin/env python3
"""Public source reanalysis for DRIA/Parikh. Outputs only aggregate counts and statistics."""
import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
from urllib.request import urlopen

import numpy as np
import openpyxl
from scipy.stats import chi2, fisher_exact, rankdata

SPECS = Path(__file__).with_name('sources.json')
PHASES = ('Pre-Tx', 'Pre-xRT', 'Post-xRT')
GENES = {'CXCL10', 'IDO1', 'IFI44L'}
BOR = ('CR','PR','SD','PD','NE')


def data(spec, given):
    if given:
        d=Path(given).read_bytes()
    else:
        with urlopen(spec['url'],timeout=60) as q:
            d=q.read()
    assert hashlib.sha256(d).hexdigest()==spec['sha256'], spec['url']
    return d


def pdf_text(d,p):
    return subprocess.run(['pdftotext','-f',str(p),'-l',str(p),'-layout','-','-'],
                          input=d,check=True,capture_output=True).stdout.decode()


def published(paper, supp):
    # Printed Figure 4 is p. 260, PDF page 9.
    body=pdf_text(paper,9)
    assert ('AUC: 0.806' in body and 'P = 0.077' in body and 'P = 0.006' in body
            and 'P = 0.072' in body and 'n = 15' in body and 'n = 8' in body)
    s5=pdf_text(supp,8)
    out={}
    for b in BOR:
        line=re.search(r'^\s+'+b+r'\s+.*$',s5,re.M).group()
        cells=re.split(r'\s{2,}',line.strip())
        out[b]=int(re.match(r'\d+',cells[2]).group())
    lr=pdf_text(supp,9)
    r=re.search(r'^Parikh22\s+(.+)$',lr,re.M)
    a=[float(z) for z in re.findall(r'(0\.\d{3})\s+\(',r[1])]
    assert len(a)==3 and sum(out.values())==22
    return {'s5_bor':out,'s6_aucs_dria_ddir9_ddir44':a,
            'figure4_AUC':.806,'figure4_ORR_fisher':.077,
            'figure4_PFS_logrank':.006,'figure4_OS_logrank':.072}


def geo_soft(raw):
    groups={}
    g=None
    for line in gzip.decompress(raw).decode().splitlines():
        if line.startswith('^SAMPLE = '):
            g=line.split(' = ',1)[1]
            groups[g]={}
        elif g is not None and line.startswith('!Sample_title = '):
            groups[g]['title']=line.split(' = ',1)[1]
        elif g is not None and line.startswith('!Sample_characteristics_ch1 = '):
            k,v=line.split(' = ',1)[1].split(': ',1)
            groups[g][k]=v
    stage={}
    for o in groups.values():
        m=re.fullmatch(r'(\d+)-(Pre-Tx|Pre-xRT|Post-xRT)',o['title'])
        assert m and m[2]==o['time point']
        k=(int(m[1]),m[2])
        assert k not in stage
        stage[k]=o['cancer type'].replace('MSS ','')
    return stage


def parse_expr(raw, meta):
    with gzip.open(io.BytesIO(raw),mode='rt') as f:
        r=csv.reader(f,delimiter='\t')
        head=next(r)
        assert head[:6]==['gene.id','ensembl.gene.id','chr','gene.symbol','gene.type','length']
        keys=[]
        for field in head[10:]:
            m=re.fullmatch(r'X(\d+)\.(Pre\.Tx|Pre\.xRT|Post\.xRT)',field)
            assert m
            keys.append((int(m[1]),m[2].replace('.','-')))
        assert len(keys)==len(set(keys))==len(meta)
        assert {k for k in keys if k[1]=="Pre-Tx"}=={k for k in meta if k[1]=="Pre-Tx"}
        denom=np.zeros(len(keys))
        chosen={}
        for row in r:
            if len(row)==len(head)+1:
                row=row[1:]
            assert len(row)==len(head)
            length=float(row[5]) if row[5] not in ('NA','') else 0.
            vals=np.asarray([float(x) if x not in ('NA','') else 0. for x in row[10:]])
            if length>0:
                denom+=vals/length
            if row[3] in GENES:
                assert row[3] not in chosen and length>0 and all(v>=0 for v in vals)
                chosen[row[3]]=(vals,length)
    assert set(chosen)==GENES and all(denom>0)
    counts=np.asarray([v[0] for v in chosen.values()])
    tpm=np.asarray([v[0]/v[1] for v in chosen.values()])/denom*1e6
    scores={}
    for label, matrix in (('DESeq2_normalized_counts',counts),('length_library_rescaled_counts',tpm)):
        scores[label+'_geometric_mean']=np.cbrt(np.prod(matrix,axis=0))
        scores[label+'_geometric_mean_of_log2_plus_one']=np.cbrt(np.prod(np.log2(matrix+1),axis=0))
        scores[label+'_mean_log2_plus_one']=np.mean(np.log2(matrix+1),axis=0)
    return keys, scores


def source_tables(surv, resp):
    def read(z):
        return list(openpyxl.load_workbook(io.BytesIO(z),read_only=True,data_only=True).active.values)
    a=read(surv)
    b=read(resp)
    assert tuple(a[0])==('ID','Cohort','XRT','OS (Months)','OS Censor','PFS (Months)','PFS Censor')
    assert tuple(b[0])==('ID','Cohort','Out of Field Lesion Best Response RECIST','Out of Field Best Response % Change')
    fin={}
    for i,c,x,os,oe,pfs,pe in a[1:]:
        if not isinstance(i,int):
            continue
        assert i not in fin and x in ('XRT','No') and oe in (0,1) and pe in (0,1)
        fin[i]=(c,x,float(os),int(oe),float(pfs),int(pe))
    lab={}
    for i,c,x,_ in b[1:]:
        if not isinstance(i,int):
            continue
        assert i not in lab and x in ('CR','PR','SD','PD','---')
        lab[i]=(c,x if x!='---' else 'NE')
    assert len(fin)==len(lab)==65 and set(fin)==set(lab)
    assert all(fin[i][0]==lab[i][0] for i in fin)
    assert Counter(v[1] for v in fin.values())=={'XRT':44,'No':21}
    return fin, lab


def binary_auc(s,y):
    p=int(np.sum(y))
    n=len(y)-p
    assert p and n
    obs=float(np.sum(rankdata(s,method='average')[y]))
    return (obs-p*(p+1)/2)/(p*n)


def logrank(t,e,g):
    u=v=0.
    for a in sorted(set(t[e])):
        y=t>=a
        d=(t==a)&e
        risk,events,grouprisk,g_events=[int(np.sum(z)) for z in (y,d,y&g,d&g)]
        u+=g_events-events*grouprisk/risk
        if risk>1:
            v+=events*(risk-events)*grouprisk*(risk-grouprisk)/(risk*risk*(risk-1))
    return float(chi2.sf(u*u/v,1)) if v else None


def km_median(t,e):
    p=1.
    for a in sorted(set(t[e])):
        p*=1-int(np.sum((t==a)&e))/int(np.sum(t>=a))
        if p<=.5:
            return round(float(a),9)
    return None


def public_rate_lattice(aucs,p,n):
    table={}
    for factor in (1,2):
        d=factor*p*n
        table[str(factor)]={
            'grid_denominator':d,
            'compatible_numerators':{str(a):[
                k for k in range(d+1) if (Decimal(k)/Decimal(d)).quantize(Decimal('.001'),rounding=ROUND_HALF_UP)==Decimal(str(a))
            ] for a in aucs}}
    return table


def stage_counts(keys, surv, resp):
    out={}
    for name in PHASES+('any_public_timepoint',):
        a={i for i,t in keys if name=='any_public_timepoint' or t==name}
        treatment=Counter(surv[i][1] if i in surv else 'unknown_link' for i in a)
        outcomes=Counter(resp[i][1] if i in resp else 'unknown_link' for i in a)
        out[name]=dict(matrix_columns=(len(keys) if name=='any_public_timepoint' else sum(t==name for i,t in keys)),
                       unique_participants=len(a),linked_both=len(a&set(surv)&set(resp)),
                       radiotherapy=dict(treatment),responses=dict(outcomes))
    return out


def reproduce_baseline(keys,scores,surv,resp):
    ix=np.array([j for j,(i,t) in enumerate(keys) if t=='Pre-Tx' and i in surv and i in resp],dtype=int)
    IDs=[keys[j][0] for j in ix]
    y=np.array([resp[i][1] for i in IDs])
    x=np.array([surv[i][1]=='XRT' for i in IDs])
    tb=np.array([surv[i][2:] for i in IDs])
    ev=y!='NE'
    pos=(y=='CR')|(y=='PR')
    ot,oe,pt,pe=tb.T
    assert all(oe==1) and all(pe==1)
    def block(d,mask):
        return {'PFS':round(logrank(pt[mask],pe[mask]==1,d[mask]),9),
                'OS':round(logrank(ot[mask],oe[mask]==1,d[mask]),9)}
    def all_d(d):
        tp=int(np.sum(d&ev&pos));fp=int(np.sum(d&ev&~pos))
        fn=int(np.sum(~d&ev&pos));tn=int(np.sum(~d&ev&~pos))
        j=Fraction(tp,tp+fn)+Fraction(tn,tn+fp)-1
        graded=block(d,np.ones(len(ix),dtype=bool))
        return {'j_exact':str(j),'counts_assessed_high_low':[[tp,fp],[fn,tn]],
                'score_group_totals_high_low':[int(np.sum(d)),int(np.sum(~d))],
                'unassessed_high_low':[int(np.sum(d&~ev)),int(np.sum(~d&~ev))],
                'high_low_by_radiation':{'actual_XRT':[int(np.sum(d&x)),int(np.sum(~d&x))],
                                         'no_XRT':[int(np.sum(d&~x)),int(np.sum(~d&~x))]},
                'logrank_all_linked':graded,'logrank_actual_XRT_fixed_groups':block(d,x) if any(d&x) and any(~d&x) else None}
    results={}
    for key,values in scores.items():
        s=values[ix]
        opt=[]
        best=Fraction(-2)
        for v in sorted(set(s)):
            d=s>=v
            if all(d):
                continue
            tp=int(np.sum(d&ev&pos)); fp=int(np.sum(d&ev&~pos))
            j=Fraction(tp,int(np.sum(ev&pos)))-Fraction(fp,int(np.sum(ev&~pos)))
            if j>best:
                best=j
                opt=[d]
            elif j==best:
                opt.append(d)
        stats=[all_d(d) for d in opt]
        results[key]={'ORR_AUC_complete_cases':round(binary_auc(s[ev],pos[ev]),9),'optimal_groups':stats}
    exposed={'actual_XRT':x,'no_XRT':~x,'all':np.ones(len(ix),dtype=bool)}
    spans={}
    for k,a in exposed.items():
        spans[k]={'n':int(np.sum(a)), 'n_evaluable_ORR':int(np.sum(a&ev)),
                  'PFS_KM_median_months':km_median(pt[a],pe[a]==1),
                  'OS_KM_median_months':km_median(ot[a],oe[a]==1)}
    return {'explicit_linked_baseline_n':len(ix),'baseline_response_counts':dict(Counter(y.tolist())),
            'risk_endpoints_event_counts_os_pfs':[int(np.sum(oe)),int(np.sum(pe))],
            'classifications_by_actual_treatment':spans,'score_variants':results,
            'fisher_exact_reported_ORR_counts':round(float(fisher_exact([[3,4],[0,8]]).pvalue),9)}


def main():
    p=argparse.ArgumentParser()
    s=json.loads(SPECS.read_text())['audit_inputs']
    for n in s:
        p.add_argument('--'+n.replace('_','-'),dest=n)
    opt=vars(p.parse_args())
    z={n:data(spec,opt[n]) for n,spec in s.items()}
    pub=published(z['paper'],z['supp'])
    soft=geo_soft(z['geo_meta'])
    keys,scores=parse_expr(z['geo_counts'],soft)
    sv,reac=source_tables(z['parikh_fig2'],z['parikh_fig3'])
    match=[k for k in set(soft)&set(keys) if k[0] in sv]
    conflicting=[k for k in match if soft[k]!=sv[k[0]][0]]
    bas=reproduce_baseline(keys,scores,sv,reac)
    assert pub['s5_bor']==bas['baseline_response_counts']
    out={'target_doi':'10.20892/j.issn.2095-3941.2023.0303','published_target':pub,
         'same_source_independent_positive_control':{
            'original_trial_source_treatment_counts':dict(Counter(v[1] for v in sv.values())),
            'primary_sources_n_each':len(sv),
            'histology_checks_n_libraries':len(match),
            'histology_checks_distinct_linked_n':len(set(k[0] for k in match)),
            'histology_discordance_count':len(conflicting),
            'histology_discordance_by_stage':dict(sorted(Counter(k[1] for k in conflicting).items())),
            'pretreatment_no_XRT_conservative_min_after_excluding_all_histology_conflicts':max(0,
                 stage_counts(keys,sv,reac)['Pre-Tx']['radiotherapy']['No']-sum(k[1]=='Pre-Tx' for k in conflicting))},
         'parikh_public_geo_counts':stage_counts(keys,sv,reac), 'public_independent_reproduction':bas,
         'parikh_geo_public_title_matrix_link':{'exact_key_count':len(set(keys)&set(soft)),
                 'matrix_only_timepoints':dict(Counter(k[1] for k in set(keys)-set(soft))),
                 'soft_only_timepoints':dict(Counter(k[1] for k in set(soft)-set(keys))),
                 'soft_counts':stage_counts(list(soft),sv,reac)},
         'auc_rounding_grids':{'assessed_3_12':public_rate_lattice(pub['s6_aucs_dria_ddir9_ddir44'],3,12),
                              'all_nonresponders_3_19':public_rate_lattice(pub['s6_aucs_dria_ddir9_ddir44'],3,19)}}
    print(json.dumps(out,ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()

