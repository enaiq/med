#!/usr/bin/env python3
"""Aggregate audit of Hu et al. 2025 Figure 2 versus public Xena/METABRIC files."""
import argparse, collections, csv, gzip, hashlib, json, math, os, pathlib, subprocess
import numpy as np

ROOT='https://media.githubusercontent.com/media/cBioPortal/datahub/'
MR='public/brca_metabric/'
OLD='5a1688049fd636be23d49e5f3ac080fd56fca4e2'
NEW='45dcc57fb4007480207102cf48645c08c0c378ec'
YURL='https://ucscpublic.xenahubs.net/download/YauClinical_public/'
SOURCES={
 'hu-jmlm.pdf':'https://lib.zjsru.edu.cn/25-7.3-1.pdf',
 'YauClinical_public_clinicalMatrix.gz':YURL+'YauClinical_public_clinicalMatrix.gz',
 'YauClinical_public_clinicalMatrix.json':YURL+'YauClinical_public_clinicalMatrix.json',
 'YauGeneExp_genomicMatrix.gz':YURL+'YauGeneExp_genomicMatrix.gz',
 'YauGeneExp_genomicMatrix.json':YURL+'YauGeneExp_genomicMatrix.json',
}
HEAD={'old.expression.header.tsv','pre.expression.header.tsv'}
for tag,commit,expr in [('old',OLD,'data_expression.txt'),('pre',NEW,'data_mrna_illumina_microarray.txt')]:
    for key in ['data_clinical_patient.txt','data_clinical_sample.txt']:
        SOURCES[tag+'.'+key]=ROOT+commit+'/'+MR+key
    SOURCES[tag+'.expression.header.tsv']=ROOT+commit+'/'+MR+expr

# Transcribed from PDF p. 4 (printed p. 9); independently auditable from original download.
TICKS=np.asarray([0,730,1460,2190,2920,3650],dtype=float)
PUBLISHED={
 'A':{'high':[55,27,17,10,5,1],'low':[101,62,37,27,17,7]},
 'D':{'high':[79,57,47,41,24,8],'low':[87,73,69,57,44,31],'HR':2.03,'CI':[1.19,3.47],'P':.008},
 'E':{'high':[187,115,78,49,16,0],'low':[112,73,49,25,10,1],'HR':1.45,'CI':[1.03,2.03],'P':.032}
}
FIG_TOTAL={q:np.add(m['high'],m['low']) for q,m in PUBLISHED.items()}
GENES={'HAPLN1':-.129,'ITGB4':-.185,'FREM1':-.145,'FBLN5':-.158,'ADAM9':.215,'SDC1':.341}
# Supplementary key audit: published gene and documented HGNC/NCBI or MedlinePlus aliases.
FREM_ALIASES={'frem1','bnar','c9orf143','c9orf145','c9orf154','mota','tilrr','trigno2',
              'flj25461','qbrick','158326','ensg00000164946'}

def sources(fetch):
    out={}
    for filename,url in SOURCES.items():
        p=pathlib.Path(filename)
        if not p.exists():
            if not fetch:raise FileNotFoundError(f'{p} (use --fetch or provide source cache)')
            t=p.with_suffix(p.suffix+'.download')
            cmd=['curl','-fLsS','--retry','2','--connect-timeout','15','--max-time','90']
            if filename in HEAD:
                # Fetch a public prefix; the output is expressly the verified header only.
                # Close the stream after the first line if the host sends a longer response.
                with subprocess.Popen(cmd+['--range','0-65535',url],stdout=subprocess.PIPE,
                                      stderr=subprocess.DEVNULL) as cp:
                    first=cp.stdout.readline()
                    cp.stdout.close()
                    code=cp.wait()
                if code not in (0,23) or not first.startswith(b'Hugo_Symbol\tEntrez_Gene_Id\t'):
                    raise RuntimeError(f'Unable to read public TSV header: {url}')
                t.write_bytes(first)
            else:
                subprocess.run(cmd+[url,'-o',str(t)],check=True)
            t.replace(p)
        out[filename]={'url':url,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'bytes':p.stat().st_size,
                       'scope':'first TSV line only' if filename in HEAD else 'complete object'}
    return out

def table(fn):
    op=gzip.open if fn.endswith('.gz') else open
    with op(fn,'rt',encoding='utf-8-sig') as f:
        return list(csv.DictReader((l for l in f if not l.startswith('#')),delimiter='\t'))

def numeric(x):
    try:return float(x)
    except (TypeError,ValueError):return float('nan')

def find_risk(x,factor=1):
    return np.count_nonzero(np.asarray(x,dtype=float)[:,None]*factor>=TICKS,axis=0)

def bounds_fixed_n(times, target):
    # For the entire fixed cohort, risk count k at t requires scale >=t / kth largest
    # and scale < t / (k+1)th largest. Combine all recorded axes.
    v=np.sort(np.asarray(times,dtype=float))[::-1]
    lows=[0.];highs=[float('inf')]
    for t,k in zip(TICKS[1:],target[1:]):
        if k>0:lows.append(t/v[k-1])
        if k<len(v) and v[k]>0:highs.append(t/v[k])
    return [max(lows),min(highs)]

def hist_summary(fn):
    p={r['PATIENT_ID']:r for r in table(fn+'.data_clinical_patient.txt')}
    sr=table(fn+'.data_clinical_sample.txt')
    with open(fn+'.expression.header.tsv',encoding='utf-8-sig') as z:
        h=next(csv.reader(z,delimiter='\t'))
    assert h[:2]==['Hugo_Symbol','Entrez_Gene_Id']
    keys=set(h[2:]); assert len(keys)==len(h)-2
    assert len(sr)==len(set(r.get('SAMPLE_ID') for r in sr))
    possible=[]; ihc=[]; alternate=[]
    for r in sr:
        if r['SAMPLE_ID'] not in keys: continue
        j={**r,**p[r['PATIENT_ID']]}
        status=j['OS_STATUS'].split(':')[-1].upper()
        t=numeric(j['OS_MONTHS'])
        if status not in {'LIVING','DECEASED'} or not np.isfinite(t):continue
        j['event']=status=='DECEASED';j['time']=t
        if all(j[k]=='Negative' for k in ('ER_STATUS','PR_STATUS','HER2_STATUS')):
            possible.append(j)
        if all(j[k]=='Negative' for k in ('ER_IHC','PR_STATUS','HER2_STATUS')):ihc.append(j)
        if j['CLAUDIN_SUBTYPE']=='Basal':alternate.append(j)
    real_n=len(possible)
    v=[j['time'] for j in possible]
    v12=find_risk(v,12); vproper=find_risk(v,365.25/12)
    k0=int(FIG_TOTAL['E'][0])
    d={'archive_patients':len(p),'archive_samples':len(sr),'expression_samples':len(keys),
       'three_negative_record_n':real_n,'OS_death_events':sum(j['event'] for j in possible),
       'OS_months_x_12_at_risk':v12,'same_as_printed_E':np.array_equal(v12,FIG_TOTAL['E']),
       'OS_at_risk_using_36525_days_per_year':vproper,'ER_IHC_in_place_of_ER_STATUS_n':len(ihc),
       'PAM50_claudin_Basal_n':len(alternate),
       'max_observed_OS_months':max(v)}
    if real_n>=k0:d['OS_proper_days_lower_bound_for_any_subset_of_printed_n']=np.maximum(0,vproper-(real_n-k0))
    if real_n==k0:d['common_factor_matches_entire_curve_risk_counts_lower_inclusive_upper_exclusive']=bounds_fixed_n(v,FIG_TOTAL['E'])
    if all('RFS_MONTHS' in j for j in possible):
        q=[numeric(j['RFS_MONTHS']) for j in possible if np.isfinite(numeric(j['RFS_MONTHS']))]
        if len(q)==real_n:
            d['RFS_proper_days_at_risk_control']=find_risk(q,365.25/12)
            d['RFS_proper_days_lower_bound_for_any_subset_of_printed_n']=np.maximum(0,d['RFS_proper_days_at_risk_control']-(real_n-k0))
    return d,keys

def logrank(t,e,g):
    oe=var=0.
    for u in np.unique(t[e]):
        y=t>=u; d=e&(t==u); n=y.sum(); k=(y&g).sum(); m=d.sum()
        oe+=(d&g).sum()-m*k/n
        if n>1:var+=m*(k/n)*(1-k/n)*(n-m)/(n-1)
    return math.erfc(abs(oe)/math.sqrt(2*var)) if var>0 else None

def cox(t,e,g):
    # Binary Efron fit. Group 1 = higher score.
    x=g.astype(float);beta=0.
    unique=np.unique(t[e])
    for _ in range(30):
        w=np.exp(beta*x);u=0.;info=0.
        for j in unique:
            risk=t>=j;d=(t==j)&e
            sr=w[risk].sum();sx=(w[risk]*x[risk]).sum()
            dr=w[d].sum();dx=(w[d]*x[d]).sum()
            n=int(d.sum());u+=x[d].sum()
            for k in range(n):
                m=(sx-dx*k/n)/(sr-dr*k/n)
                u-=m;info+=m*(1-m)
        if info<=0:return None
        delta=u/info;beta+=delta
        if abs(beta)>10:return None
        if abs(delta)<1e-11:break
    se=1/math.sqrt(info)
    return {'HR':math.exp(beta),'CI95':[math.exp(beta-1.95996398454*se),math.exp(beta+1.95996398454*se)]}

def yau():
    q=table('YauClinical_public_clinicalMatrix.gz')
    keys=[j['sampleID'] for j in q]
    assert len(keys)==len(set(keys))
    data=np.asarray([numeric(j['DMFS.time']) for j in q])
    status=np.asarray([j['DMFS'] for j in q])
    ER=np.asarray([j['er'] for j in q]);H=np.asarray([j['erbstat'] for j in q])
    valid=np.isfinite(data)&np.isin(status,['0','1'])
    basal=np.asarray([j['pam50subtype']=='Basal' for j in q])&valid
    controls={'PAM50_Basal':basal,'ER_and_ERBB2_negative':(ER=='0')&(H=='0')&valid,
              'PAM50_Basal_and_both_negative':basal&(ER=='0')&(H=='0'),
              'recomputed_Basal':np.asarray([j['Recomputed_Subtype']=='Basal' for j in q])&valid,
              '306_gene_Basal':np.asarray([j['306geneSetSubtype']=='Basal' for j in q])&valid}
    risk={}
    for c,m in controls.items():
        r={str(y):find_risk(data[m],y) for y in (365,365.25,366)}
        risk[c]={'n':m.sum(),'DMFS_events':((status=='1')&m).sum(),'risk_by_days_per_year':r,
                 'matches_printed_D':all(np.array_equal(s,FIG_TOTAL['D']) for s in r.values())}
    with gzip.open('YauGeneExp_genomicMatrix.gz','rt',encoding='utf-8-sig') as f:
        h=next(csv.reader(f,delimiter='\t'))
        m={k:i for i,k in enumerate(h[1:])}
        all_genes=set(); expr={}
        for line in f:
            g=line.split('\t',1)[0]
            all_genes.add(g)
            if g in GENES:
                assert g not in expr
                expr[g]=np.asarray([numeric(z) for z in line.rstrip('\r\n').split('\t')[1:]])
    positions=[m[k] for k,x in zip(keys,basal) if x]
    alias=[j for j in sorted(all_genes) if j.casefold().split('.')[0] in FREM_ALIASES]
    x=sum(GENES[g]*z[positions] for g,z in expr.items())
    qt=data[basal]; qe=status[basal]=='1'
    scores={}
    for label,k in [('published_2_047',2.047),('cohort_median',np.median(x)),
                    ('partition_with_published_high_n_79',np.mean(np.sort(x)[-80:-78]))]:
        grp=x>k
        scores[label]={'threshold':k,'n_high':grp.sum(),'n_low':(~grp).sum(),
                       'DMFS_high_risk_counts':find_risk(qt[grp],365.25),
                       'DMFS_low_risk_counts':find_risk(qt[~grp],365.25),
                       'logrank_p':logrank(qt,qe,grp),'cox':cox(qt,qe,grp)}
    return {'clinical_rows':len(q),'expression_rows':len(all_genes),'expression_columns':len(m),
            'unique_known_DMFS':valid.sum(),'clinical_and_expression_key_intersection':len(set(m)&set(keys)),
            'table_fields':list(q[0]),'DMFS_two_fields_match':sum(j['DMFS']==j['e_dmfs'] and j['DMFS.time']==j['t_dmfs'] for j in q),
            'source_batches_all_public':dict(collections.Counter(j['Source'] for j in q)),
            'risk_sets':risk,'within_PAM50_Basal_ER_and_ERBB2':{
                e+'/'+b:int((basal&(ER==e)&(H==b)).sum()) for e in ('0','1') for b in ('0','1')},
            'available_named_model_genes':sorted(expr),'FREM1_name_or_alias_rows':alias,
            'five_available_gene_sensitivity_raw_xena_arrays':scores}

def tidy(x):
    if isinstance(x,(bool,np.bool_)):return bool(x)
    if isinstance(x,(int,np.integer)):return int(x)
    if isinstance(x,(float,np.floating)):return float(format(x,'.12g'))
    if isinstance(x,np.ndarray):return tidy(x.tolist())
    if isinstance(x,(list,tuple)):return [tidy(y) for y in x]
    if isinstance(x,dict):return {k:tidy(v) for k,v in x.items()}
    return x

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--cache',type=pathlib.Path,default=pathlib.Path('.'))
    ap.add_argument('--fetch',action='store_true')
    ar=ap.parse_args()
    if ar.fetch:ar.cache.mkdir(parents=True,exist_ok=True)
    os.chdir(ar.cache)
    inputs=sources(ar.fetch)
    old,a=hist_summary('old')
    pre,b=hist_summary('pre')
    d={'publication':'10.3969/j.issn.1671-7414.2025.03.002','publication_methods_n':{'TCGA':156,'Yau':166,'METABRIC':297},
       't_axis_printed_label':'Time in days','val_axis_printed_label':'Overall Survival (%)',
       'figure_risk_ticks':TICKS.astype(int),
       'figure_2_transcription':PUBLISHED,'figure_2_total_ticks':FIG_TOTAL,
       'published_gene_coefficients':GENES,'public_sources':inputs,'Yau_Xena_crosscheck':yau(),
       'METABRIC_2018_1904_expression_release':old,'METABRIC_2024_1980_expression_release':pre,
       'expression_sample_key_overlap_between_releases':len(a&b)}
    print(json.dumps(tidy(d),indent=2,sort_keys=True,ensure_ascii=False,allow_nan=False))
if __name__=='__main__': main()
