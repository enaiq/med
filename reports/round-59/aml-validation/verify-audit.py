#!/usr/bin/env python3
"""Replay public AML archive and figure audits. Outputs only aggregate data."""
import argparse
from collections import defaultdict,Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from decimal import Decimal
import gzip
from hashlib import sha256
from io import BytesIO
import json
import math
from pathlib import Path
import re
import tarfile
from urllib.request import Request,urlopen
from zipfile import ZipFile
import zlib
import numpy as np
from openpyxl import load_workbook
from PIL import Image

FTP='https://ftp.ncbi.nlm.nih.gov/geo/'
S3='https://pmc-oa-opendata.s3.amazonaws.com/'
def matrix_url(n,gpl=''):
    return FTP + f'series/GSE{str(n)[:-3]}nnn/GSE{n}/matrix/GSE{n}{gpl}_series_matrix.txt.gz'
INPUT={
 'GSE106291.matrix.gz':matrix_url(106291),
 'GSE146173.matrix.gz':matrix_url(146173),
 'GSE12417-GPL96.matrix.gz':matrix_url(12417,'-GPL96'),
 'GSE37642-GPL96.matrix.gz':matrix_url(37642,'-GPL96'),
 'GSE37642-GPL570.matrix.gz':matrix_url(37642,'-GPL570'),
 'GPL96.annot.gz':FTP+'platforms/GPLnnn/GPL96/annot/GPL96.annot.gz',
 'GSE146173-counts.gz':FTP+'series/GSE146nnn/GSE146173/suppl/GSE146173_GEO_raw_gene_counts.txt.gz',
 'GSE106291.raw.tar':FTP+'series/GSE106nnn/GSE106291/suppl/GSE106291_RAW.tar',
 '12885_2025_13658_MOESM2_ESM.docx':S3+'PMC11830216.1/12885_2025_13658_MOESM2_ESM.docx',
 'dai-full.html':'https://cs.medjournals.cn/article/doi/full/10.3760/cma.j.issn.0254-9026.2026.06.011',
 'beataml_wv1to4_clinical.xlsx':'https://media.githubusercontent.com/media/biodev/beataml2.0_data/main/beataml_wv1to4_clinical.xlsx',
 'beataml_waves1to4_sample_mapping.xlsx':'https://media.githubusercontent.com/media/biodev/beataml2.0_data/main/beataml_waves1to4_sample_mapping.xlsx',
 'hgnc.tsv':'https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt',
}
for n in (2018,2022):
    for k in ('patient','sample'):
        INPUT[f'beat{n}-{k}.txt']=f'https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/aml_ohsu_{n}/data_clinical_{k}.txt'

STAT={
 '117DPS':{'ARTN':-.257,'IL5RA':-.400,'LTK':-.239,'SERPINI2':.534,'SLC9A3R2':-.530,'TPPP3':-.189},
 'STAT5':{'BATF':.245,'IFITM3':.133,'IGF2R':.174,'PIM1':.217,'SLC29A2':.689,'SOCS2':.181},
}
PCD={'ARL6IP5':.37434,'CCDC6':.3433,'PARP1':.25214,'ACSF2':.19137,'SMAD3':.14562,'RNF41':1.06868,
     'PDLIM1':.09251,'MANBA':-.753672,'MIB1':-.50081,'PRKAG2':-.42662,'MYB':-.40219,'KEAP1':-.18682,
     'SIAH1':-.09336,'HGF':-.06780}
DIGITIZED=[
 ('StepCox[forward]',39,'.771','.546','.537','.611','.616'),
 ('Enet[alpha=0.1]',30,'.755','.560','.549','.594','.614'),
 ('Enet[alpha=0.4]',20,'.755','.561','.546','.592','.613'),
 ('CoxBoost+StepCox[forward]',14,'.741','.550','.548','.611','.613'),
]

def file_sha(p):
    h=sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()

def fetch(p,url):
    if p.exists():return
    tmp=p.with_suffix(p.suffix+'.partial')
    with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0 Public cohort auditing'}),timeout=70) as source,tmp.open('wb') as out:
        for b in iter(lambda:source.read(1024*1024),b''):out.write(b)
    tmp.replace(p)

def matrix(path,need_expr=False,probes=()):
    h=defaultdict(list); raw={}
    with gzip.open(path,'rt') as f:
        r=csv.reader(f,delimiter='\t')
        for s in r:
            if not s:continue
            if s[0].startswith('!Sample_'):h[s[0]].append(s[1:])
            if s[0].startswith('!series_matrix_table_begin'):break
        if need_expr:
            assert next(r)[1:]==h['!Sample_geo_accession'][0]
            n=len(h['!Sample_geo_accession'][0])
            for s in r:
                if not s or s[0].startswith('!series_matrix_table_end'):continue
                if s[0] not in probes and zlib.crc32(s[0].encode())%5:continue
                if len(s)!=n+1:raise ValueError('unexpected probe width')
                raw[s[0]]=np.asarray([x if x not in ('NA','null','') else 'nan' for x in s[1:]],dtype=np.float32)
    return h,raw

def chars(h):
    rows={}
    for a in h.get('!Sample_characteristics_ch1',[]):
        if a and all(': ' in x for x in a):
            name=a[0].split(': ',1)[0]
            if all(s.split(': ',1)[0]==name for s in a):
                rows[name]=[x.split(': ',1)[1] for x in a]
    return rows

def sourcekeys(h):
    out=[]
    for x in h['!Sample_title'][0]:
        y=re.match(r'((?:GEO-|NOGEOID_)\d+)',x)
        if not y:raise ValueError('invalid archived title schema')
        out.append(y[1])
    assert len(out)==len(set(out))
    return out

def scoreeval(s,t,e):
    s=np.asarray(s,dtype=float);t=np.asarray(t,dtype=float);e=np.asarray(e,dtype=bool)
    if len(s)<2:return {'n':len(s)}
    ok=np.isfinite(s)&np.isfinite(t)
    s,t,e=s[ok],t[ok],e[ok]
    comparable=(t[:,None]<t[None,:])&e[:,None]
    pair=(s[:,None]>s[None,:])+0.5*(s[:,None]==s[None,:])
    h=float(pair[comparable].mean()) if comparable.any() else None
    censor={}
    g=1.0
    for x in np.unique(t):
        censor[x]=g
        g*=1-np.count_nonzero((t==x)&~e)/np.count_nonzero(t>=x)
    def auc(x):
        ca=(t<=x)&e;co=t>x
        if not ca.any() or not co.any():return None
        w=np.array([1/censor[v] if censor[v]>0 else 0 for v in t[ca]])
        return float(np.average(pair[ca,:][:,co].mean(axis=1),weights=w)) if np.sum(w)>0 else None
    def logrank(threshold):
        a=s>threshold
        if len(set(a))!=2:return None
        z=0.;v=0.
        for x in np.unique(t[e]):
            risk=t>=x;d=(t==x)&e
            nn=np.count_nonzero(risk);n1=np.count_nonzero(risk&a);l=np.count_nonzero(d)
            z+=np.count_nonzero(d&a)-l*n1/nn
            if nn>1:v+=l*(n1/nn)*(1-n1/nn)*(nn-l)/(nn-1)
        return math.erfc(abs(z)/math.sqrt(2*v)) if v>0 else None
    return {'n':len(s),'events':int(sum(e)),'C_index_Harrell':h,'AUC_IPCW_1_3_5_years':[auc(x) for x in (365,1095,1825)],
            'median_score':float(np.median(s)),'median_logrank_p':logrank(np.median(s)),
            '117DPS_published_training_cutoff_1_0514_logrank_p':logrank(1.0514)}

def read_rna_flags(cache):
    a,_=matrix(cache/'GSE106291.matrix.gz');b,_=matrix(cache/'GSE146173.matrix.gz')
    aa=chars(a);bb=chars(b)
    ak=sourcekeys(a);bk=sourcekeys(b);ki={k:i for i,k in enumerate(ak)};kj={k:i for i,k in enumerate(bk)}
    ks=sorted(ki.keys()&kj.keys())
    match={}
    for n,x,y in [('age','age (years)','age_(years)'),('OS_days','overall survival (days)','overall_survival_(days)'),
                  ('status','life status','life_status'),('sex','gender','gender')]:
        match[n]=sum(aa[x][ki[k]]==bb[y][kj[k]] for k in ks)
    assert len(ks)==237 and len(ak)==250 and len(bk)==246 and set(match.values())=={237}
    out={'GSE106291_n':len(ak),'GSE146173_n':len(bk),'shared_patient_keys':len(ks),
         'union_record_keys':len(ki.keys()|kj.keys()),'clinical_match_counts_in_shared_keys':match,
         'GSM_intersection':len(set(a['!Sample_geo_accession'][0])&set(b['!Sample_geo_accession'][0])),
         'shared_by_trial':dict(Counter(bb['study'][kj[k]] for k in ks)),
         'GSE146173_all_by_trial':dict(Counter(bb['study'])),
         'GSE146173_age_at_least_60':sum(x.isdigit() and int(x)>=60 for x in bb['age_(years)']),
         'GSE146173_age_below_60':sum(x.isdigit() and int(x)<60 for x in bb['age_(years)'])}
    return out,(ak,bk,aa,bb,ks)

def sequencing_checks(cache,rr):
    ak,bk,aa,bb,ks=rr
    with (cache/'hgnc.tsv').open(encoding='utf-8-sig') as f:
        table=csv.DictReader(f,delimiter='\t')
        tosym={r['ensembl_gene_id']:r['symbol'] for r in table if r['ensembl_gene_id']}
    newer={}; lib_new=np.zeros(len(bk))
    with gzip.open(cache/'GSE146173-counts.gz','rt') as f:
        r=csv.reader(f,delimiter='\t')
        _,*header=next(r)
        order=[header.index(k) for k in bk]
        for gid,*v in r:
            x=np.asarray(v,dtype=np.float32)[order];lib_new+=x
            s=tosym.get(gid.split('.')[0])
            if s and s not in newer:newer[s]=x
    bv={k:i for i,k in enumerate(bk)}
    allold={}; l0={}; correlations=[]; equal_fractions=[]; coverage=[]
    with tarfile.open(cache/'GSE106291.raw.tar','r') as t:
        for z in t.getmembers():
            m=re.search(r'_(GEO-\d+)_',z.name)
            if not m:continue
            k=m[1]; c={}
            with gzip.open(t.extractfile(z),'rt') as f:
                for a in csv.reader(f,delimiter='\t'):
                    if len(a)==2 and not a[0].startswith('__'):
                        c[a[0]]=float(a[1])
            l0[k]=math.fsum(c.values())
            allold[k]={s:c[s] for s in PCD if s in c}
            if k not in bv:continue
            common=c.keys()&newer.keys()
            keys=sorted(common)
            x=np.array([c[s] for s in keys]);y=np.array([newer[s][bv[k]] for s in keys])
            equal_fractions.append(float(np.mean(np.isclose(x,y,atol=1e-6,rtol=1e-7))))
            correlations.append(float(np.corrcoef(np.log2(1+x),np.log2(1+y))[0,1]))
            coverage.append(len(keys))
    assert set(ak)==set(allold) and len(correlations)==len(ks)
    assert set(PCD)<=set(newer) and all(set(PCD)<=set(allold[k]) for k in ak)
    old=np.asarray([[allold[k][s] for k in ak] for s in PCD])
    new=np.asarray([newer[s] for s in PCD])
    score_a=np.asarray(list(PCD.values()))@np.log2(1+old*1e6/np.asarray([l0[k] for k in ak]))
    score_b=np.asarray(list(PCD.values()))@np.log2(1+new*1e6/lib_new)
    def test(ss,kk,cl,td,ed):
        ff={}
        for name,msk in [('all',np.ones(len(kk),dtype=bool)),('drop_shared',~np.isin(kk,ks)),('shared_only',np.isin(kk,ks))]:
            ff[name]=scoreeval(ss[msk],np.asarray(cl[td],dtype=float)[msk],(np.array(cl[ed])=='dead')[msk])
            ff[name].pop('117DPS_published_training_cutoff_1_0514_logrank_p',None)
        return ff
    return {'raw_count_shared_n':len(correlations),
            'exact_matching_counts_fraction_range':[min(equal_fractions),max(equal_fractions)],
            'exact_matching_counts_fraction_median':float(np.median(equal_fractions)),
            'log_count_pearson_range':[min(correlations),max(correlations)],
            'log_count_pearson_median':float(np.median(correlations)),
            'pairs_log_r_at_least_0_99':sum(r>=.99 for r in correlations),
            'common_HGNC_symbol_count_range':[min(coverage),max(coverage)],
            'Bao_PCD_score_fixed_log2CPM_sensitivity':
               {'GSE106291':test(score_a,ak,aa,'overall survival (days)','life status'),
                'GSE146173':test(score_b,bk,bb,'overall_survival_(days)','life_status')}}

def bmc_figure(cache):
    with ZipFile(cache/'12885_2025_13658_MOESM2_ESM.docx') as z:
        img=z.read('word/media/image1.tiff')
    im=Image.open(BytesIO(img))
    order={}
    for name,ng,*r in DIGITIZED:
        t,a,b,c,p=map(Decimal,r)
        assert abs((t+a+b+c)/4-p)<=Decimal('.001')
        assert abs((a+b+c)/3-p)>Decimal('.01')
        order[name]={'genes_reported':ng,'C_index_columns':[float(x) for x in (t,a,b,c)],
                     'printed_mean':float(p),'computed_all_four':float((t+a+b+c)/4),
                     'computed_external_three':float((a+b+c)/3),
                     'computed_two_branch_weight':float(((a+b)/2+c)/2)}
    return {'source_image_sha256':sha256(img).hexdigest(),'source_image_dimensions':im.size,
            'column_order':['TCGA_training','GSE106291','GSE146173','Beat_AML'],
            'four_models_transcribed':order,
            'rank_top_four_on_external_three_only':sorted(order,key=lambda k:-order[k]['computed_external_three']),
            'rank_top_four_external_GEO_one_branch_Beat_one_branch':sorted(order,key=lambda k:-order[k]['computed_two_branch_weight'])}

def beat(cache):
    matrices={}
    for y in [2018,2022]:
        u={}
        for ty in ['patient','sample']:
            with (cache/f'beat{y}-{ty}.txt').open() as f:
                u[ty]=list(csv.DictReader((x for x in f if not x.startswith('#')),delimiter='\t'))
        matrices[y]=u
    g0=matrices[2018];g1=matrices[2022]
    out={}
    for u,k in [('patient','PATIENT_ID'),('sample','SAMPLE_ID')]:
        a={r[k] for r in g0[u]};b={r[k] for r in g1[u]}
        out[u]={'v1':len(a),'v2':len(b),'exact_key_intersection':len(a&b)}
    w=load_workbook(cache/'beataml_wv1to4_clinical.xlsx',data_only=True,read_only=True)
    it=w['summary'].values;hdr=next(it)
    rec=[dict(zip(hdr,r)) for r in it]
    out['author_clinical_waves']={str(k):v for k,v in Counter(r['cohort'] for r in rec if r['used_manuscript_analyses']=='yes').items()}
    source_map=load_workbook(cache/'beataml_waves1to4_sample_mapping.xlsx',data_only=True,read_only=True)
    it=source_map['sample_map'].values; cols=next(it)
    mappings=[dict(zip(cols,z)) for z in it]
    strip=lambda v:re.sub(r'^aml_ohsu_20(?:18|22)_','',str(v))
    oldp={strip(z['PATIENT_ID']) for z in g0['patient']}
    newp={strip(z['PATIENT_ID']) for z in g1['patient']}
    out['mapped_common_patient_key_count']=len({str(r['patientId']) for r in mappings if str(r['patientId']) in oldp and str(r['dbgap_subject_id']) in newp})
    out['original_2018_age_reporting']={}
    ages=[]
    for row in g0['patient']:
        try: ages.append(float(row['AGE_AT_DIAGNOSIS']))
        except (ValueError,TypeError): pass
    out['original_2018_age_reporting']={'known':len(ages),'unknown':len(g0['patient'])-len(ages),
                                       'age_lt_18':sum(x<18 for x in ages),'age_at_least_60':sum(x>=60 for x in ages)}
    out['author_workbook_rows']=len(rec)
    out['author_workbook_unique_subjects']=len({r['dbgap_subject_id'] for r in rec})
    out['author_old_vs_new_cohort_labels']=dict(Counter(str(r['cohort']) for r in rec))
    return out

def probes_by_gene(path,genes):
    z=defaultdict(list)
    with gzip.open(path,'rt',encoding='utf-8-sig',errors='replace') as f:
        rr=csv.reader(f,delimiter='\t')
        for r in rr:
            if r and r[0]=='ID':cc=r.index('Gene symbol');break
        for r in rr:
            if len(r)>cc and r[cc] in genes:z[r[cc]].append(r[0])
    return dict(z)

def microarrays(cache,do_cel=False):
    pgs=probes_by_gene(cache/'GPL96.annot.gz',set().union(*STAT.values()))
    desired=set().union(*pgs.values())
    aa,ax=matrix(cache/'GSE12417-GPL96.matrix.gz',True,desired)
    bb,bx=matrix(cache/'GSE37642-GPL96.matrix.gz',True,desired)
    cc,_=matrix(cache/'GSE37642-GPL570.matrix.gz')
    xt=aa['!Sample_title'][0];yt=bb['!Sample_title'][0]
    assert len(xt)==163 and len(yt)==422
    probes=sorted(k for k in ax.keys()&bx.keys() if zlib.crc32(k.encode())%5==0 and
                  np.isfinite(ax[k]).all() and np.isfinite(bx[k]).all() and
                  ax[k].std()>0 and bx[k].std()>0)
    x=np.asarray([ax[k] for k in probes]);y=np.asarray([bx[k] for k in probes])
    def zs(m):
        m=(m-m.mean(axis=1,keepdims=True))/m.std(axis=1,keepdims=True)
        m-=m.mean(axis=0);m/=np.linalg.norm(m,axis=0)
        return m
    cl=zs(x).T@zs(y)
    j=cl.argmax(axis=1);i=cl.argmax(axis=0)
    pairs=[(a,int(b),float(cl[a,b])) for a,b in enumerate(j) if i[b]==a and cl[a,b]>.75]
    out={'GSE12417_GPL96_n':len(xt),'GSE37642_GPL96_n':len(yt),'GSE37642_GPL570_n':len(cc['!Sample_title'][0]),
         'common_probes_in_fixed_mod5_fingerprint':len(probes),
         'mutual_top_residual_candidates_r_ge_reported_cutoffs':{str(q):sum(r>=q for _,_,r in pairs) for q in (.75,.8,.85,.9,.95)},
         'independent_GSM_prefix_namespace_intersection':len(set(aa['!Sample_geo_accession'][0])&set(bb['!Sample_geo_accession'][0])),
         'GSE37642_GPL96_GPL570_display_title_intersection':len(set(yt)&set(cc['!Sample_title'][0]))}
    fields=aa['!Sample_characteristics_ch1'][0]
    m=[re.search(r'OS\s*=\s*(\d+) days; status \(0=alive/1=dead\):\s*([01])',c) for c in fields]
    assert all(m)
    t=np.asarray([int(p[1]) for p in m]);e=np.asarray([int(p[2]) for p in m])
    ta=chars(bb)
    tb=np.asarray([float(x) if x.isdigit() else np.nan for x in ta['overall survival (days)']])
    sb=np.array(ta['life status'])
    out['training_complete_OS_n']=int(sum(np.isfinite(tb)&np.isin(sb,['alive','dead'])))
    candidate_ix={a for a,_,_ in pairs}
    if do_cel:
        def hash_for(g):
            fn=cache/'cel'/g.rsplit('/',1)[-1]
            fetch(fn,g.replace('ftp:','https:'))
            with gzip.open(fn,'rb') as f:return sha256(f.read()).hexdigest()
        def test(p):
            x,y,_=p
            return hash_for(aa['!Sample_supplementary_file'][0][x])==hash_for(bb['!Sample_supplementary_file'][0][y])
        (cache/'cel').mkdir(exist_ok=True)
        with ThreadPoolExecutor(max_workers=8) as pool:
            matched=[p for p,h in zip(pairs,pool.map(test,pairs)) if h]
        strict_ix={a for a,_,_ in matched}
        out['whole_decoded_CELs_checked']=len(pairs)
        out['whole_decoded_CEL_exact_pairs']=len(matched)
        counts=Counter(); deltas=[];status=Counter()
        for ai,bi,_ in matched:
            if np.isfinite(tb[bi]):
                counts['compare_OS_days']+=1
                counts['matching_OS_days']+=t[ai]==tb[bi]
                deltas.append(float(tb[bi]-t[ai]))
            status[('dead' if e[ai] else 'alive')+'__'+str(sb[bi])]+=1
            if sb[bi] in ('alive','dead'):
                counts['compare_status']+=1
                counts['matching_status']+=bool(e[ai])==(sb[bi]=='dead')
        out['same_array_os_agreement']={k:int(v) for k,v in counts.items()}
        out['same_array_OS_day_diff_new_minus_old']={
          'positive':sum(x>0 for x in deltas),'negative':sum(x<0 for x in deltas),
          'zero':sum(x==0 for x in deltas),'minimum':int(min(deltas)),'maximum':int(max(deltas)),
          'median':float(np.median(deltas))}
        out['same_array_status_old_to_new']=dict(status)
    else:
        strict_ix=None
    res={}
    for name,gg in STAT.items():
        p={k:[z for z in pgs[k] if z in ax and np.isfinite(ax[z]).all()] for k in gg}
        assert all(p.values())
        s=np.asarray([gg[g] for g in p])@np.asarray([np.mean([ax[z] for z in pp],axis=0) for pp in p.values()])
        f={'full_original_GSE12417_GPL96':scoreeval(s,t,e)}
        mask=~np.isin(np.arange(len(e)),list(candidate_ix))
        f['drop_all_mutual_candidates']=scoreeval(s[mask],t[mask],e[mask])
        if strict_ix is not None:
            mask=~np.isin(np.arange(len(e)),list(strict_ix))
            f['drop_whole_CEL_identicals']=scoreeval(s[mask],t[mask],e[mask])
        res[name]={'probes':p,'metrics':f}
    out['publication_fixed_gene_score_sensitivities']=res
    return out

def main():
    p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,required=True);p.add_argument('--fetch',action='store_true')
    p.add_argument('--raw-cel',action='store_true',help='download and check direct candidate pair CEL files')
    p.add_argument('--skip-rna-counts',action='store_true',help='skip the larger counts comparison')
    a=p.parse_args()
    if a.fetch:
        a.cache.mkdir(parents=True,exist_ok=True)
        for f,u in INPUT.items():
            if a.skip_rna_counts and f in ('hgnc.tsv','GSE106291.raw.tar','GSE146173-counts.gz'):continue
            fetch(a.cache/f,u)
    rna,rr=read_rna_flags(a.cache)
    source={}
    for f,u in INPUT.items():
        fp=a.cache/f
        if fp.exists():
            source[f]={'url':u}
            if f not in ('dai-full.html',):source[f]['sha256']=file_sha(fp)
    out={'sources':source,'official_RNA_series_identity':rna,'Bao_S1_figure_printed_averages':bmc_figure(a.cache),
         'Beat_AML_two_public_versions':beat(a.cache),'official_Affymetrix_identity_and_sensitivity':microarrays(a.cache,a.raw_cel)}
    if not a.skip_rna_counts:out['public_RNA_raw_count_assay_check']=sequencing_checks(a.cache,rr)
    s=(a.cache/'dai-full.html').read_text()
    assert 'GSE146173' in s and 'GSE37642' in s and '0.82' in s and '0.78' in s
    out['domestic_Dai_2026_publisher_abstract']={'screening':['GSE146173','GSE37642'],'fit':'BeatAML','printed_1yr_3yr_AUC':[.82,.78]}
    print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False,allow_nan=False))

if __name__=='__main__':main()
