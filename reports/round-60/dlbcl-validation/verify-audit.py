#!/usr/bin/env python3
"""Reproduce the public GEO DLBCL audit; outputs aggregated counts only."""
import argparse, csv, gzip, hashlib, itertools, math, json, collections, os, urllib.request
from pathlib import Path
import numpy as np
FILES={10846:'GSE10846.matrix.gz',11318:'GSE11318-GPL570.matrix.gz',53786:'GSE53786.matrix.gz',181063:'GSE181063.matrix.gz',19426:'GSE19426.matrix.gz'}
GENE={'SRM':.254,'MAT2A':.178,'MPST':.224,'MSRB2':-.027,'GCLC':.216,'GSS':.289,'AMD1':.218,'TXN':.154}
def first(n):
 # Parse GEO Series Matrix sample metadata and preserve column order.
 with gzip.open(FILES[n],'rt') as f:
  h=collections.defaultdict(list)
  for x in csv.reader(f,delimiter='\t'):
   if not x:continue
   if x[0].startswith('!Sample_'):h[x[0]].append(x[1:])
   if x[0].startswith('!Series_platform_id'):h[x[0]].append(x[1:])
   if x[0].startswith('!series_matrix_table_begin'):break
 c={}
 for hrow in h['!Sample_characteristics_ch1']:
  for x in hrow:
   if x and ': ' in x:
    name=x.rsplit(': ',1)[0]; break
  else: continue
  if name not in c: c[name]=[x.rsplit(': ',1)[-1] for x in hrow]
 return dict(h),c
def gene_platform(path,symbols,gpl):
 r=collections.defaultdict(list)
 opening = gzip.open if str(path).endswith('.gz') else open
 with opening(path,'rt',encoding='utf-8-sig') as f:
  rows=csv.reader(f,delimiter='\t')
  for s in rows:
   if s and s[0]=='ID':
    i=s.index('Gene symbol' if gpl==570 else 'Symbol');break
  else: raise ValueError(f'No platform table: {gpl}')
  for s in rows:
   if s and s[0]=='!platform_table_end':break
   if len(s)>i and s[i] in symbols:r[s[i]].append(s[0])
 return dict(r)
def numeric(s):
 try:return float(s)
 except (ValueError,TypeError):return float('nan')
def cox(t,e,x):
 beta=0.0
 eq=np.asarray(e,dtype=bool)
 x=np.asarray(x,dtype=float)
 uniq=np.unique(t[eq])
 for _ in range(25):
  w=np.exp(np.clip(beta*x,-500,500));g=0.;h=0.
  for u in uniq:
   risk=t>=u;ev=(t==u)&eq;n=int(sum(ev))
   m=np.sum(x[ev]);g+=m
   sr=w[risk].sum();sx=(w[risk]*x[risk]).sum();sz=(w[risk]*x[risk]**2).sum()
   dr=w[ev].sum();dx=(w[ev]*x[ev]).sum();dz=(w[ev]*x[ev]**2).sum()
   for k in range(n):
    q=k/n; den=sr-q*dr; mean=(sx-q*dx)/den
    g-=mean;h-=(sz-q*dz)/den-mean**2
  if h==0:return None
  step=-g/h
  beta+=step
  if abs(step)<1e-10:break
 if abs(beta)>10:return None
 se=math.sqrt(-1/h)
 return {'HR':math.exp(beta),'CI':[math.exp(beta-1.95996398454*se),math.exp(beta+1.95996398454*se)],
         'wald_p':math.erfc(abs(beta/se)/math.sqrt(2))}
def score_stats(t,e,x,th=None):
 e=np.asarray(e,dtype=bool)
 if len(x)==0:return None
 if th is None:th=float(np.median(x))
 g=x>th
 power=(x[:,None]>x[None,:])+.5*(x[:,None]==x[None,:])
 comp=(t[:,None]<t[None,:])&e[:,None]
 cc=float(power[comp].mean()) if comp.any() else None
 logrank_oe=0.;logrank_v=0.;weights={};si=1.
 for v in np.unique(t):
   rr=t>=v;evt=(t==v)&e
   rr0=np.count_nonzero(rr);rr1=np.count_nonzero(rr&g)
   evt0=np.count_nonzero(evt);evt1=np.count_nonzero(evt&g)
   logrank_oe+=evt1-(evt0*rr1/rr0)
   if rr0>1:logrank_v+=evt0*(rr1/rr0)*(1-rr1/rr0)*(rr0-evt0)/(rr0-1)
   weights[v]=si
   si*=1-np.count_nonzero((t==v)&~e)/rr0
 def auc(u):
  ec=(t<=u)&e;co=t>u
  if not ec.any() or not co.any():return None
  w=np.asarray([1/weights[v] if weights[v]>0 else 0 for v in t[ec]])
  return float(np.average(power[ec,:][:,co].mean(axis=1),weights=w)) if sum(w) else None
 return {'n':len(t),'events':int(sum(e)),'median_cutoff_used':float(th),'high_n':int(sum(g)),
          'cox_high_vs_low':cox(t,e,g) if len(set(g))==2 else None,
          'logrank_p':math.erfc(abs(logrank_oe)/math.sqrt(2*logrank_v)) if logrank_v>0 else None,
          'C_index':cc,'AUC_1_3_5':[auc(v) for v in (1.,3.,5.)]}
def matrix_wanted(n,want,which=()):
 with gzip.open(FILES[n],'rt') as f:
  r=csv.reader(f,delimiter='\t')
  for x in r:
   if x and x[0].startswith('!series_matrix_table_begin'):break
  hdr=next(r)
  assert hdr[0]=='ID_REF'
  assert len(hdr[1:])==len(set(hdr[1:]))
  m={k:i+1 for i,k in enumerate(hdr[1:])}
  indices=[m[k] for k in which]
  res={}; keys=[];comp=[]
  for x in r:
   if x and x[0].startswith('!series_matrix_table_end'):break
   if not x:continue
   if x[0] in want:res[x[0]]=np.array([numeric(v) for v in x[1:]])
   if indices:
    keys.append(x[0]);comp.append(np.array([numeric(x[i]) for i in indices],dtype='float64'))
 return res, keys,np.asarray(comp)

A, B, C, D, P = 10846, 11318, 53786, 181063, 19426
ACGH = 'GSE11318-GPL6400.matrix.gz'
AFFY = 'GPL570.annot.gz'
ILL = 'GPL14951.geo.txt'
URLS = {f: (
    f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{n//1000}nnn/GSE{n}/matrix/'
    + (f'GSE{n}-GPL570_series_matrix.txt.gz' if n==B else f'GSE{n}_series_matrix.txt.gz'))
    for n,f in FILES.items()}
URLS.update({
    AFFY:'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz',
    ILL:'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL14951&targ=self&form=text&view=full',
    ACGH:'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11318/matrix/GSE11318-GPL6400_series_matrix.txt.gz'
})
TIME, EVENT, DIAG, REG = ('Clinical info: Follow up years', 'Clinical info: Follow up status',
                         'Clinical info: Submitting diagnosis','Clinical info: Chemotherapy')
PAIRS = ((A,B),(A,C),(B,C))
FINAL = 'Clinical info: Final microarray diagnosis'
CHOP = ('CHOP-Like Regimen','R-CHOP-Like Regimen')

def freqs(xs):
    return dict(sorted(collections.Counter(xs).items()))

def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()

def obtain(fetch):
    src={}
    for filename,url in URLS.items():
        dest=Path(filename)
        if not dest.exists():
            if not fetch:raise FileNotFoundError(f'{filename}; run with --fetch or supply the source cache')
            temp=dest.with_suffix(dest.suffix+'.download')
            urllib.request.urlretrieve(url,temp)
            temp.replace(dest)
        src[filename]={'url':url,'sha256':sha(dest),'bytes':dest.stat().st_size}
    return src

def indices(a, ids):
    return np.asarray([a.index(k) for k in ids],dtype=int)

def boolsum(x):
    return int(np.count_nonzero(x))

def af_os(meta):
    t=np.asarray([numeric(s) for s in meta[TIME]])
    status=np.asarray([s.strip().upper() for s in meta[EVENT]])
    e=status=='DEAD'
    valid=np.isfinite(t)&np.isin(status,['DEAD','ALIVE'])
    return t,e,valid

def score(rows,probes,form):
    vals=[]
    for gene,coefficient in GENE.items():
        z=np.asarray([rows[p] for p in probes[gene] if p in rows])
        if not z.size:raise ValueError(f'Missing platform probe for {gene}')
        if form=='log2_floor':z=np.log2(np.maximum(z,.05))
        vals.append(coefficient*z.mean(axis=0))
    return sum(vals)

def clean_float(obj):
    # Fixed floating precision across common NumPy/BLAS builds.
    if isinstance(obj,(bool,np.bool_)):return bool(obj)
    if isinstance(obj,(int,np.integer)):return int(obj)
    if isinstance(obj,(float,np.floating)):return float(format(obj,'.12g'))
    if isinstance(obj,dict):return {str(k):clean_float(v) for k,v in obj.items()}
    if isinstance(obj,(list,tuple)):return [clean_float(v) for v in obj]
    return obj

def glycolysis_table_1(ids, meta, clinical):
    # Cui & Leng v1. Table 1, positive category first in each printed descriptor.
    printed={A:(305,[146,171,230,157,144,133,163,282]),
             C:(83,[38,51,57,43,36,31,49,77])}
    names=('age_le_60','male','ECOG_lt_2','LDH_le_upper_limit',
           'Ann_Arbor_I_or_II','GCB','rituximab','extranodal_sites_lt_2')
    out={}; keys={}
    for n in (A,C):
        m=meta[n]
        ecog,stage,ldh,extra=('Clinical info: ECOG performance status','Clinical info: Stage',
                              'Clinical info: LDH ratio','Clinical info: Number of extranodal sites')
        def s(k):return np.asarray(m[k])
        def v(k):return np.asarray([numeric(x) for x in m[k]])
        t,e,ok=clinical[n]
        known=ok&np.isin(s(REG),CHOP)
        for k in ('Age','Gender',ecog,stage,ldh,extra):
            known&=~np.isin(s(k),['NA','-',''])
        flags=(v('Age')<=60,s('Gender')=='male',v(ecog)<2,v(ldh)<=1,v(stage)<=2,
               s(FINAL)=='GCB DLBCL',s(REG)=='R-CHOP-Like Regimen',v(extra)<2)
        out[n]={'published_n':printed[n][0],'published_first_category_counts':dict(zip(names,printed[n][1]))}
        for name,mask in [('OS_gt_0',known&(t>0)),('OS_ge_30_days',known&(t>=30/365.25))]:
            counts=[boolsum(mask&flag) for flag in flags]
            keys[n,name]=set(np.asarray(ids[n])[mask])
            out[n][name]={'n':boolsum(mask),'first_category_counts':dict(zip(names,counts)),
                          'matches_all_eight_table_counts_and_n':boolsum(mask)==printed[n][0] and counts==printed[n][1]}
    a_fit=keys[A,'OS_gt_0']; b_fit=keys[C,'OS_ge_30_days']
    return {'DOI':'10.3389/fcell.2023.1070777','model_validation_archive_table_1':out,
            'same_GSM_using_table_matching_filters':len(a_fit&b_fit),
            'only_in_reconstructed_GSE53786':len(b_fit-a_fit),
            'same_GSM_using_OS_ge_30_in_both':len(keys[A,'OS_ge_30_days']&b_fit)}

def audit(fetch=False):
    sources=obtain(fetch)
    meta={}; hdr={}; ids={}; exposure={}
    for n in FILES:
        hdr[n],meta[n]=first(n)
        ids[n]=hdr[n]['!Sample_geo_accession'][0]
        assert len(ids[n])==len(set(ids[n]))
    sets={n:set(ids[n]) for n in FILES}
    clinical={n:af_os(meta[n]) for n in (A,B,C)}
    for n,(t,e,ok) in clinical.items():
        exposure[n]={'archive_n':len(ids[n]),'OS_known':boolsum(ok),'OS_positive':boolsum(ok&(t>0)),
                     'OS_gt_30d_36525':boolsum(ok&(t>30/365.25)),
                     'diagnostic_labels':freqs(meta[n][DIAG]),'treatment_labels':freqs(meta[n][REG]),
                     'OS_status_spelling':freqs(meta[n][EVENT]),
                     'strict_CHOP_or_R_CHOP_n':boolsum(np.isin(meta[n][REG],CHOP)),
                     'strict_CHOP_or_R_CHOP_and_OS_gt_30d':boolsum(ok&(t>30/365.25)&np.isin(meta[n][REG],CHOP))}

    # Check DNA copy-number records separately from expression records.
    FILES['aCGH']=ACGH
    ha,ma=first('aCGH')
    FILES.pop('aCGH')
    acgh=set(ha['!Sample_geo_accession'][0])

    ap=gene_platform(AFFY,set(GENE),570)
    ip=gene_platform(ILL,set(GENE),14951)
    probe_union={p for k in GENE for p in ap[k]}
    targets=sets[A]&(sets[B]|sets[C])
    records={}
    for n in (A,B,C):
        order=sorted(sets[n]&targets)
        records[n]=(*matrix_wanted(n,probe_union,order),order)
    pairs={}
    for a,b in PAIRS:
        gsm=sorted(sets[a]&sets[b])
        ka=indices(ids[a],gsm);kb=indices(ids[b],gsm)
        ta,ea,va=clinical[a];tb,eb,vb=clinical[b]
        _,pa,xa,axis_a=records[a];_,pb,xb,axis_b=records[b]
        assert len(pa)==len(set(pa)) and len(pb)==len(set(pb)) and set(pa)==set(pb)
        if pa!=pb:
            lookup={p:i for i,p in enumerate(pb)}
            xb=xb[[lookup[p] for p in pa],:]
        xx=xa[:,indices(axis_a,gsm)]
        yy=xb[:,indices(axis_b,gsm)]
        eq=np.isclose(xx,yy,rtol=0,atol=0,equal_nan=True)
        neg=np.isclose(xx,np.roll(yy,1,axis=1),rtol=0,atol=0,equal_nan=True)
        sa,sb=[hdr[n]['!Sample_supplementary_file'][0] for n in (a,b)]
        pairs[f'{a}_{b}']={'shared_gsm':len(gsm), 'probes_per_vector':len(pa),
                           'identical_expression':boolsum(eq.all(axis=0)),
                           'rotated_different_gsm_control_identical':boolsum(neg.all(axis=0)),
                           'matching_nonempty_sample_file_url':sum(sa[i]==sb[j] and sa[i] not in ('','NONE','NA') for i,j in zip(ka,kb)),
                           'shared_OS_known_both':boolsum(va[ka]&vb[kb]),
                           'shared_OS_positive_both':boolsum(va[ka]&vb[kb]&(ta[ka]>0)&(tb[kb]>0)),
                           'known_OS_equal_time_and_status':boolsum(va[ka]&vb[kb]&(ta[ka]==tb[kb])&(ea[ka]==eb[kb])),
                           'treatment_in_first_archive':freqs(meta[a][REG][i] for i in ka),
                           'treatment_in_second_archive':freqs(meta[b][REG][i] for i in kb)}

    da=meta[D]
    dt=np.asarray([numeric(s) for s in da['os_followup_y']])
    de=np.asarray([s=='1' for s in da['os_status']])
    complete=np.isfinite(dt)&np.isin(da['os_status'],['0','1'])
    dg=np.asarray(da['diagnostic_group'])
    reg=np.asarray(da['firstline_regimen'])
    dr,_,_=matrix_wanted(D,{p for g in ip for p in ip[g]})
    for k in list(ip):
        ip[k]=[p for p in ip[k] if p in dr]
    ilscore=score(dr,ip,'raw')
    diagnoses={
        'all':complete,'strict_DLBCL':complete&(dg=='DLBCL'),
        'DLBCL_plus_DLBCL_HL':complete&np.isin(dg,['DLBCL','DLBCL-HL']),
        'strict_DLBCL_CHOP_R':complete&(dg=='DLBCL')&(reg=='CHOP-R')}
    dstat={}
    allmedian=float(np.median(ilscore[complete]))
    for label,cut in diagnoses.items():
        dstat[label]={'cohort_median':score_stats(dt[cut],de[cut],ilscore[cut]),
                      'fixed_all_archive_median':score_stats(dt[cut],de[cut],ilscore[cut],allmedian)}
    dstatus_by_label={label:{'n':boolsum(dg==label),'known_OS':boolsum((dg==label)&complete),
                             'OS_events':boolsum((dg==label)&complete&de)}
                      for label in sorted(set(dg))}

    ba=np.isin(ids[B],sorted(sets[A]))
    pmbl=np.asarray(meta[B][FINAL])=='PMBL'
    bt0,be0,bk0=clinical[B]
    bdx={}
    for label, keep in [('all',np.ones(len(ba),dtype=bool)),('shared_with_GSE10846',ba),
                        ('outside_GSE10846',~ba),('outside_GSE10846_and_known_OS',~ba&bk0)]:
        bdx[label]={'n':boolsum(keep),'final_diagnosis':freqs(np.asarray(meta[B][FINAL])[keep]),
                    'submitting_diagnosis':freqs(np.asarray(meta[B][DIAG])[keep]),
                    'treatment':freqs(np.asarray(meta[B][REG])[keep])}
    outcomes={}
    for transform in ('raw','log2_floor'):
        aa=score(records[A][0],ap,transform);bb=score(records[B][0],ap,transform)
        at,ae,ak=clinical[A]; bt,be,bk=clinical[B]
        eligible_a=ak&(at>0)
        eligible_train={ids[A][i] for i in np.flatnonzero(eligible_a)}
        traincut=float(np.median(aa[eligible_a]))
        in_train=np.isin(ids[B], sorted(eligible_train))
        in_archive=np.isin(ids[B],sorted(sets[A]))
        outcomes[transform]={'train_positive_time':score_stats(at[eligible_a],ae[eligible_a],aa[eligible_a])}
        for sel,allow in [('known_time',bk),('positive_time',bk&(bt>0))]:
            outcomes[transform][sel]={}
            for name,clip in [('validation_all',allow),('validation_exclude_eligible_training_GSM',allow&~in_train),
                              ('validation_exclude_all_training_archive_GSM',allow&~in_archive),
                              ('validation_exclude_all_training_archive_GSM_and_PMBL',allow&~in_archive&~pmbl)]:
                outcomes[transform][sel][name]={
                    'cohort_median':score_stats(bt[clip],be[clip],bb[clip]),
                    'fixed_training_median':score_stats(bt[clip],be[clip],bb[clip],traincut)}
    AB=len(sets[A]&sets[B]); AC=len(sets[A]&sets[C])
    return {
        'official_downloads':sources,'affymetrix_archive_cohorts':exposure,
        'affymetrix_archive_pair_evidence':pairs,
        'distinct_expression_GSM_all_three':len(sets[A]|sets[B]|sets[C]),
        'triple_shared_GSM':len(sets[A]&sets[B]&sets[C]),
        'distinct_GSM_GSE10846_plus_GSE53786':len(sets[A]|sets[C]),
        'Cui_Leng2023_external_Table_1_reconstruction':glycolysis_table_1(ids,meta,clinical),
        'gse11318_copy_number_control':{'aCGH_platform':sorted(set(ha['!Sample_platform_id'][0])),
                                         'aCGH_GSM_n':len(acgh),'shared_with_GPL570_GSM_n':len(acgh&sets[B])},
        'fixed_published_8_gene_coefficients':GENE, 'used_GPL570_probes':ap, 'used_GPL14951_probes':ip,
        'Wang2026_affymetrix_risk_sensitivity':outcomes,
        'GSE181063_diagnoses_and_OS':dstatus_by_label,
        'GSE11318_final_diagnosis_vs_training_membership':bdx,
        'Wang2026_GSE181063_fixed_recipe_sensitivity':dstat,
        'printed_cohort_lower_bounds':{
            'Wang2026_412_and_200_among_420_and_203':AB-(420-412)-(203-200),
            'Wang2026_at_least_PMBL_if_200_from_203':boolsum(pmbl)-(203-200),
            'Yang2023_376_and_107_among_420_and_119':AC-(420-376)-(119-107),
            'Yang2023_376_and_107_if_source_train_frame_is_414_clinical':AC-(414-376)-(119-107)},
        '2016_printed_GSE19426_check':{'archive_GSM_n':len(ids[P]),
                                      'matrix_platform':hdr[P]['!Series_platform_id'][0],
                                      'sample_characteristic_keys':sorted(meta[P]),
                                      'organ_labels':freqs(meta[P]['organ'])}
    }

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache',type=Path,default=Path('.'), help='Directory containing downloaded GEO objects')
    p.add_argument('--fetch',action='store_true',help='Download missing public files to the cache')
    args=p.parse_args()
    if args.fetch:args.cache.mkdir(parents=True,exist_ok=True)
    os.chdir(args.cache)
    print(json.dumps(clean_float(audit(args.fetch)),indent=2,sort_keys=True,allow_nan=False,ensure_ascii=False))
