#!/usr/bin/env python3
"""Rebuild the aggregate R51 audit; Python 3, numpy/scipy/openpyxl."""
import argparse
import collections
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import tarfile
import urllib.request
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np
import openpyxl
from scipy.optimize import minimize
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
FOUR = {
    "HOXC5": (.0026, 4, .63, [.47,.85]),
    "VENTX": (.00017, 5, .56, [.42,.76]),
    "ISL1": (.011, 3, .64, [.45,.91]),
    "OTP": (.0001, None, .52, [.38,.71]),
}


def get_sources(folder, allow_network, include_firehose):
    folder.mkdir(parents=True, exist_ok=True)
    inputs = {}
    for key, rec in json.loads((HERE/'sources.json').read_text())['replay'].items():
        if key == 'firehose' and not include_firehose:
            continue
        dest = folder/rec['file']
        if not dest.exists():
            if not allow_network:
                raise FileNotFoundError(dest)
            tmp = dest.with_suffix(dest.suffix+'.part')
            req = urllib.request.Request(rec['url'],headers={'User-Agent':'MedAggregateAudit/1.0'})
            with urllib.request.urlopen(req, timeout=120) as src, tmp.open('wb') as f:
                while buf := src.read(2**20):
                    f.write(buf)
            tmp.replace(dest)
        with dest.open('rb') as f:
            h=hashlib.file_digest(f,'sha256').hexdigest()
        if h != rec['sha256']:
            raise ValueError(f'Source hash changed: {dest.name}, {h}')
        inputs[key] = dest
    return inputs


def source_fingerprints(inputs):
    z=ZipFile(inputs['archive'])
    def lines(path):
        return z.read(next(n for n in z.namelist() if n.endswith('/'+path))).decode().splitlines()
    qc=lines('RNA-seq/AnalysisPipeline/1.preProcessData.R')
    motif=lines('ATAC/AnalysisPipeline/5.2.motif.analysis.R')
    sr=lines('Functions/analysis.diff.survival.TCGA.R')
    assert [i for i,l in enumerate(qc,1) if re.search(r'percent.mt\s*<\s*10',l)] == [101,115,129,143]
    assert all(t in motif[227] for t in ('tumor.specific.TFs$Name','meta.signature = T','single.signature = T'))
    assert 'match(' in '\n'.join(sr[74:79])
    assert re.search(r'>\s*median.score',sr[84]) and re.search(r'>\s*med.exp',sr[113])
    assert 'min(a)*0.001' in motif[101]
    xml=ET.parse(inputs['xml'])
    prose=' '.join(' '.join(''.join(t.itertext()).split()) for t in xml.iter('p'))
    assert re.search(r'mitochondrial content\s*>\s*10%',prose)
    return {'RNA_retention_percent_mt_lt_10_lines':[101,115,129,143],
            'paper_percent_mt_phrase':'>10%', 'all_candidate_survival_call_line':228,
            'motif_display_floor_code_lines':[100,101,102,103]}


def sheets(inputs):
    cand=list(openpyxl.load_workbook(inputs['s6'],read_only=True,data_only=True).active.values)[3:]
    assert len(cand)==len({q[0] for q in cand})==49
    w=openpyxl.load_workbook(inputs['s5'],read_only=True,data_only=True)
    rows=list(w['Tumor'].values)[1:]
    floor=math.nextafter(0.0,1.0)
    data=collections.defaultdict(set)
    for q in rows:
        data[q[6]].add((round(q[2],2),round(-math.log10(q[5] or floor),2),q[5]==0))
    count=sum(any((a,b)==(fc,p) for a,b,_ in data[g]) for g,p,fc in cand)
    n0=sum((fc,p,True) in data[g] for g,p,fc in cand)
    assert (len(rows),sum(q[5]==0 for q in rows),count,n0)==(870,340,49,48)
    neg_floor=10.0**-300
    neg={(q[6],round(-math.log10(q[5] or neg_floor),2),round(q[2],2)) for q in rows}
    return {q[0] for q in cand}, {'S5_Tumor_motifs':len(rows),
        'S5_Tumor_adjusted_p_equal_zero':sum(q[5]==0 for q in rows),
        'S6_TFs':len(cand),'S6_values_323_31':sum(q[1]==323.31 for q in cand),
        'join_gene_round_log2FC_round_minuslog10_adjusted_p_n':count,
        'joined_gene_log2FC_with_adjusted_p_zero_n':n0, 'floor':floor,'minus_log10_floor':-math.log10(floor),
        'negative_control_floor_1e_minus_300_exact_matches':sum(q in neg for q in cand)}


def risk(T,E):
    times=np.unique(T[E])
    return (times[:, None]<=T), (times[:,None]==T)&E


def logrank(T,E,g):
    r,d=risk(T,E)
    n=r.sum(1); k=d.sum(1); m=(r*g).sum(1)
    v=np.sum(k*m*(n-m)/(n*n)*(n-k)/np.maximum(n-1,1))
    if v==0:
        return 1.0
    return float(chi2.sf(((d*g).sum()-np.dot(k/n,m))**2/v,1))


def cox_low(T,E,high):
    # Binary univariate Cox, Efron ties, low vs high (high is reference).
    x=(~high).astype(float)
    r,d=risk(T,E)
    k=d.sum(1); j=np.repeat(np.arange(len(k)),k)
    frac=(np.arange(len(j))-(np.cumsum(k)-k)[j])/k[j]
    l0=(r[j]*(1-x)).sum(1)-frac*(d[j]*(1-x)).sum(1)
    l1=(r[j]*x).sum(1)-frac*(d[j]*x).sum(1)
    obs=np.dot(x,E)
    def fun(b):
        ew=np.exp(b[0])*l1
        p=ew/(l0+ew)
        return (float(np.log(l0+ew).sum()-obs*b[0]), np.array([p.sum()-obs]),
                np.array([[np.dot(p,1-p)]]))
    res=minimize(lambda b:fun(b)[0],np.zeros(1),jac=lambda b:fun(b)[1],
                 hess=lambda b:fun(b)[2],method='trust-exact',options={'gtol':1e-8})
    b=float(res.x[0])
    assert abs(fun([b])[1][0]) < 2e-5
    se=1/math.sqrt(fun([b])[2][0,0])
    return float(math.exp(b)),[math.exp(b-1.96*se),math.exp(b+1.96*se)]


def bh(p):
    p=np.asarray(p); order=np.argsort(p)
    v=np.minimum(1,np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
    out=np.empty_like(v); out[order]=v
    return out


def xena(paths,genes):
    with gzip.open(paths['rna'],'rt') as f:
        samples=f.readline().rstrip('\n').split('\t')[1:]
        X={}
        for line in f:
            a=line.rstrip('\n').split('\t')
            if a[0] in genes:
                X[a[0]]=np.array([float(x) for x in a[1:]])
    return samples,X


def firehose(paths,genes):
    samples=None
    with tarfile.open(paths['firehose'],'r|gz') as t:
        for member in t:
            if member.isfile() and member.size>1000000 and member.name.endswith('.data.txt'):
                f=t.extractfile(member)
                header=f.readline().decode().strip().split('\t')
                cols=[i for i in range(1,len(header),3) if header[i].replace('.','-')[13:15] in ('01','11')]
                samples=[header[i].replace('.','-')[:15] for i in cols]
                tag=f.readline().decode().strip().split('\t')
                assert {tag[i] for i in cols}=={'raw_count'}
                names=[]
                mat=[]
                for line in f:
                    a=line.decode().rstrip('\n').split('\t')
                    g=a[0].split('|')[0]
                    if g not in ('','?'):
                        names.append(g)
                        mat.append(np.rint([float(a[i]) for i in cols]))
                break
    assert samples is not None and len(samples)==605 and names[16272]=='SLC35E2'
    names.pop(16272);mat.pop(16272)
    a=np.asarray(mat)
    logs=np.log(a[(a>0).all(1)])
    scales=np.exp(np.median(logs-logs.mean(axis=1)[:, None],axis=0))
    return samples,{g:q/scales for g,q in zip(names,a) if g in genes}


def analyze(paths,samples,X,genes,from_raw=False):
    with paths['survival'].open() as f:
        hdr=f.readline().rstrip('\n').split('\t')
        assert hdr[:4]==['sample','_PATIENT','OS','OS.time']
        values=[q.rstrip('\n').split('\t') for q in f if q.strip()]
    rows={s:row for row in values if (s:=row[0]) and row[2] in ('0','1') and row[3] not in ('','NA')
          and float(row[3])>=0}
    ix=[i for i,s in enumerate(samples) if s[:15] in rows and s[13:15]=='01']
    assert len(ix)==len({samples[i][:12] for i in ix})==533
    T=np.array([float(rows[samples[i][:15]][3]) for i in ix]);E=np.array([rows[samples[i][:15]][2]=='1' for i in ix])
    assert E.sum()==175
    allrows={}
    x_all=[]
    for g in sorted(genes & X.keys()):
        x=X[g][ix]
        assert np.isfinite(x).all()
        x_all.append(x)
        threshold=np.median(x)
        a=x>threshold
        if not a.any():
            continue
        allrows[g]=(logrank(T,E,a), a, float(threshold), int((x==threshold).sum()))
    qvalues=dict(zip(allrows,bh([v[0] for v in allrows.values()])))
    extracts={}
    for g in FOUR:
        p,a,m,ties=allrows[g]
        hr,ci=cox_low(T,E,a)
        extracts[g]={'high_n':int(a.sum()),'low_n':int((~a).sum()),'high_deaths':int((E&a).sum()),
               'low_deaths':int((E&~a).sum()),'n_tied_at_median':ties,'median':m,'logrank_p':p,
               'bh_q_among_available':float(qvalues[g]),'cox_hr_low_vs_high':hr,'cox_ci_95':ci}
    a_mat=np.asarray(x_all)
    def aggregate(score):
        grp=score>np.median(score)
        hr,ci=cox_low(T,E,grp)
        return {'logrank_p':logrank(T,E,grp),'cox_hr_low_vs_high':hr,
                'cox_ci_95':ci,'high_low_at_risk_0_50_100_150_months':
                [[int(((T>=m*30.4375)&(grp==v)).sum()) for m in (0,50,100,150)] for v in (True,False)]}
    other=np.log2(a_mat+1) if from_raw else np.expm1(a_mat*math.log(2))
    return {'n':len(ix),'deaths':int(E.sum()),'risk_time_unit':'days in Xena OS.time',
            'missing_symbols':sorted(genes-X.keys()),'exact_name_count':len(x_all),
            'logrank_tests':len(allrows),'nominal_p_lt_05':sum(p<.05 for p,*_ in allrows.values()),
            'bonferroni_49_lt_05':sum(49*p<.05 for p,*_ in allrows.values()),
            'bh_lt_05':int(sum(q<.05 for q in qvalues.values())),'four_figure_TFs':extracts,
            'unweighted_mean_linear':aggregate((a_mat if from_raw else other).mean(0)),
            'unweighted_mean_log2_plus_1':aggregate((other if from_raw else a_mat).mean(0))}



def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path,default=HERE/'source_cache')
    p.add_argument('--offline',action='store_true')
    p.add_argument('--firehose',action='store_true',help='Also replay Broad Firehose raw counts (~152 MiB download)')
    args=p.parse_args()
    inp=get_sources(args.cache,not args.offline,args.firehose)
    genes, motif=sheets(inp)
    pub={}
    for g,(v,places,hr,ci) in FOUR.items():
        delta=None if places is None else .5*10**(-places)
        pub[g]={'paper_logrank_p':v,'p_interpret_as_strict_upper_bound':places is None,
          'paper_hr_low_vs_high':hr,'paper_ci':ci,'bonferroni_49_same_bound_semantics':min(1,49*v),
          'bonferroni_49_rounded_input_interval':[0,round(49*v,10)] if delta is None
                                 else [round(49*(v-delta),10),round(49*(v+delta),10)]}
    ans={'published_figure_3a':pub,'source_fingerprints':source_fingerprints(inp),'motif_display':motif,
         'xena':analyze(inp,*xena(inp,genes),genes)}
    if args.firehose:
        ans['firehose_counts_xena_OS']=analyze(inp,*firehose(inp,genes),genes,from_raw=True)
        out=ans['firehose_counts_xena_OS']
        for g,stat in out['four_figure_TFs'].items():
            v,places,hr,ci=FOUR[g]
            assert stat['logrank_p']<v if places is None else round(stat['logrank_p'],places)==v
            assert round(stat['cox_hr_low_vs_high'],2)==hr
            assert [round(k,2) for k in stat['cox_ci_95']]==ci
        g=out['unweighted_mean_log2_plus_1']
        assert (round(g['logrank_p'],3),round(g['cox_hr_low_vs_high'],2))==(.011,.68)
        assert g['high_low_at_risk_0_50_100_150_months']==[[266,99,18,0],[267,101,21,0]]
    print(json.dumps(ans,indent=2,ensure_ascii=False))


if __name__=='__main__':
    main()
