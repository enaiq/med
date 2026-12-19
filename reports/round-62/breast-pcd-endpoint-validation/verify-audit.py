#!/usr/bin/env python3
"""Aggregate audit of Jiang 2026 Fig. 4D/5 and Yang 2021's training/validation GEO roles."""
import argparse, collections, csv, gzip, hashlib, itertools, json, math, os, pathlib, re, subprocess
import numpy as np

N=(88770,42568,58644,103091,20711,21653,24450,58812,83937)
PR='https://ftp.ncbi.nlm.nih.gov/geo'
PUB='https://www.researchgate.net/publication/408459675_The_single-cell_atlas_of_programmed_cell_death_signature_A_machine_learning-based_prognostic_framework_in_breast_cancer/fulltext/6a5528b4c2aa16586482b4f4/The-single-cell-atlas-of-programmed-cell-death-signature-A-machine-learning-based-prognostic-framework-in-breast-cancer.pdf'
MBASE='https://media.githubusercontent.com/media/cBioPortal/datahub/45dcc57fb4007480207102cf48645c08c0c378ec/public/brca_metabric'
METAHEAD='metabric-expression-header.tsv'
SRC={f'GSE{n}.gz':f'{PR}/series/GSE{n//1000}nnn/GSE{n}/matrix/GSE{n}_series_matrix.txt.gz' for n in N}
SRC.update({
    'jiang-jbr.pdf':PUB,'GSE58644_readme.txt.gz':f'{PR}/series/GSE58nnn/GSE58644/suppl/GSE58644_readme.txt.gz',
    'hypoxia.xml':'https://pmc-oa-opendata.s3.amazonaws.com/PMC8386525.1/PMC8386525.1.xml',
    'metabric-clinical-patient.tsv':MBASE+'/data_clinical_patient.txt',
    'metabric-clinical-sample.tsv':MBASE+'/data_clinical_sample.txt',METAHEAD:MBASE+'/data_mrna_illumina_microarray.txt'})
for g in (570,6244,6947):
    SRC[f'GPL{g}.annot.gz']=f'{PR}/platforms/GPL{g//1000 if g>=1000 else ""}nnn/GPL{g}/annot/GPL{g}.annot.gz'

# The figure's columns in original order: ticks, high-risk row, low-risk row.
FIG={
 'A':('TCGA',[0,2000,4000,6000,8000],[261,35,4,1,1],[815,187,26,10,3]),
 'B':('58644',[0,1000,2000,3000,4000],[103,59,35,15,4],[209,147,100,52,11]),
 'C':('42568',[0,1000,2000,3000],[44,28,16,2],[60,53,42,1]),
 'D':('88770',[0,2000,4000,6000],[13,9,3,0],[104,90,31,1]),
 'E':('METABRIC',[0,2500,5000,7500,10000],[1164,719,355,82,3],[814,586,273,69,3]),
 'F':('103091',[0,1000,2000,3000,4000,5000],[77,59,36,17,7,1],[30,29,21,10,5,0]),
 'G':('20711',[0,1000,2000,3000,4000,5000],[34,30,18,8,3,1],[54,50,45,16,6,1]),
 'H':('21653',[0,2000,4000,6000],[43,9,2,0],[205,88,14,1]),
 'I':('24450',[0,1000,2000,3000,4000],[60,52,26,10,0],[123,121,71,24,0])}
# Entries on the plotted grid (3 d.p.) versus right-hand bars (4 d.p.):
F4={
 'Ridge':([.581,.727,.677,.681,.662],.6659),
 'Enet 0.1':([.579,.721,.679,.679,.657],.6632),
 'Enet 0.2':([.577,.719,.678,.680,.658],.6625),
 'Enet 0.3':([.576,.715,.682,.678,.652],.6608),
 'Enet 0.4':([.576,.714,.680,.677,.652],.6599),
 'Enet 0.5':([.575,.714,.681,.677,.651],.6596),
 'Enet 0.9':([.575,.710,.681,.676,.654],.6592),
 'Enet 0.7':([.575,.712,.680,.676,.652],.6591),
 'Enet 0.6':([.575,.713,.680,.676,.652],.6591),
 'CoxBoost':([.575,.711,.676,.675,.655],.6585),
 'Enet 0.8':([.574,.710,.681,.675,.652],.6585),
 'Lasso':([.574,.706,.683,.675,.652],.6580),
 'StepCox':([.571,.696,.682,.666,.647],.6524),
 'plsRcox':([.562,.719,.600,.646,.671],.6396)}
# Printed coefficient discussion spans pp. 8–9 (PDF pages 9–10).
W={'EIF4EBP1':.154,'EZR':.261,'MEG3':.199,'B4GALT3':.125,'MMP1':.074,'SLC7A5':.087,
   'SLC52A2':.187,'CD36':.088,'TCL1A':.096,'TMBIM1':.098,'IFI6':.057,'PNP':.098,'ADM':.004,
   'BHLHE41':-.053,'TNFRSF18':-.107,'APOD':-.043,'GZMA':-.085,'IER3':-.110,'VIM':-.141,
   'GZMB':-.121,'EGFR':-.103,'SOCS3':-.077,'KRT19':-.110,'PDIA4':-.241,'BCL2A1':-.188,'PKIB':-.167}
# (Name, original time and event fields, days per source time unit, exclude zeros)
PAIRS={
 88770:[('OS','os_or_last_contact_years','death',365.25,False),
        ('DSS','os_or_last_contact_years','death_disease_specific',365.25,False),
        ('DRFS','drfs_or_last_contact_years','drfs_event',365.25,False)],
 42568:[('OS','overall survival time_days','overall survival event',1,False),
        ('RFS','relapse free survival time_days','relapse free survival event',1,False)],
 58644:[('DMFS','time','event',365.25/12,True),('DMFS_zeros_retained','time','event',365.25/12,False)],
 103091:[('OS','os (days)','death',1,False),('MFS','mfs (days)','meta',1,False)],
 58812:[('OS','os (days)','death',1,False),('MFS','mfs (days)','meta',1,False)],
 83937:[('OS','os (days)','death',1,False),('MFS','mfs (days)','meta',1,False)],
 20711:[('OS','t.os','e.os',365.25,False),('RFS','t.rfs','e.rfs',365.25,False)],
 21653:[('DFS','dfs time (months)','dfs evt',365.25/12,True),('DFS_zeros_retained','dfs time (months)','dfs evt',365.25/12,False)],
 24450:[('Vital_status_followup','10years followup time (months)','10years vital status',365.25/12,False),
        ('Vital_status_followup_30_5d_month','10years followup time (months)','10years vital status',30.5,False),
        ('BDDM','bddm followup time (months)','bddm status',365.25/12,False)]
}
PANEL={int(x[0]):p for p,x in FIG.items() if x[0].isdigit()}
PANEL[58812]=PANEL[83937]='F'

def ensure(fetch):
    out={}
    for f,url in SRC.items():
        p=pathlib.Path(f)
        if not p.exists():
            if not fetch:raise FileNotFoundError(f'Missing public source: {p}. Use --fetch or provide the cache.')
            tmp=p.with_suffix(p.suffix+'.download')
            curl=['curl','-fLsS','--retry','2','--connect-timeout','15','--max-time','120']
            if f==METAHEAD:
                with subprocess.Popen(curl+['--range','0-65535',url],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL) as ps:
                    a=ps.stdout.readline();ps.stdout.close();status=ps.wait()
                if status not in (0,23) or not a.startswith(b'Hugo_Symbol\tEntrez_Gene_Id\t'):raise ValueError('Invalid METABRIC header')
                tmp.write_bytes(a)
            else:subprocess.run(curl+[url,'-o',str(tmp)],check=True)
            tmp.replace(p)
        x=hashlib.sha256()
        with p.open('rb') as a:
            for b in iter(lambda:a.read(2**20),b''):x.update(b)
        out[f]={'url':url,'sha256':x.hexdigest(),'bytes':p.stat().st_size,'scope':'first TSV line only' if f==METAHEAD else 'complete file'}
    return out

def header(n):
    h=collections.defaultdict(list)
    with gzip.open(f'GSE{n}.gz','rt') as f:
        for a in csv.reader(f,delimiter='\t'):
            if not a:continue
            if a[0]=='!series_matrix_table_begin':break
            if a[0].startswith('!'):h[a[0]].append(a[1:])
    cols=h['!Sample_geo_accession'][0]
    assert len(cols)==len(set(cols))
    m=[{} for _ in cols]
    for rs in h['!Sample_characteristics_ch1']:
        assert len(rs)==len(cols)
        for r,s in zip(m,rs):
            if ': ' in s:
                k,v=s.split(': ',1)
                r.setdefault(k.lower().strip(),v.lower().strip())
    return cols,m,h

def val(s):
    try:return float(s.removesuffix(' y'))
    except (ValueError,AttributeError):return math.nan

def stat(s):
    if not s:return -1
    v=s.lower().split(' ',1)[0].split(':',1)[0]
    if v in ('0','no'):return 0
    if v in ('1','2','yes'):return 1
    return -1

def risk(t,ticks):
    return np.count_nonzero(np.asarray(t)[:,None]>=np.asarray(ticks)[None,:],axis=0)

def endpoint(M, conf):
    name,tf,ef,unit,positive=conf
    t=np.asarray([val(m.get(tf,'')) for m in M]); e=np.asarray([stat(m.get(ef,'')) for m in M])
    ok=np.isfinite(t)&(e>=0)&(t>0 if positive else t>=0)
    return t[ok]*unit,e[ok].astype(bool),ok

def measure(t,e,z,k,ticks):
    pairs=(t[:,None]<t[None,:])&e[:,None]
    win=(z[:,None]>z[None,:])+.5*(z[:,None]==z[None,:])
    me=float(np.median(z))
    def grouping(g):
        oe=var=0
        for v in np.unique(t[e]):
            y=t>=v;d=(t==v)&e;m=d.sum();n=y.sum();z0=(y&g).sum()
            oe+=(d&g).sum()-m*z0/n
            if n>1:var+=m*(z0/n)*(1-z0/n)*(n-m)/(n-1)
        return {'high_at_risk':risk(t[g],ticks),'low_at_risk':risk(t[~g],ticks),
                'events_high_and_low':[int((e&g).sum()),int((e&~g).sum())],
                'logrank_p':math.erfc(abs(oe)/math.sqrt(2*var)) if var>0 else None,
                'cox':cox(t,e,g)}
    sorted_z=np.sort(z)[::-1]
    top=z>((sorted_z[k-1]+sorted_z[k])/2)
    alive=t>365.25; events=(t<=365.25)&e
    return {'n':len(t),'median_exact_ties':sum(z==me),'median_high_n':sum(z>me),
            'C_earlier_event_pairs':float(win[pairs].mean()),
            'fixed_published_high_group_size':k,'top_k_grouping':grouping(top),
            'one_year_unweighted_auc':float(win[events,:][:,alive].mean()) if events.any() and alive.any() else None}

def cox(t,e,g):
    beta=0.
    x=g.astype(float); ue=np.unique(t[e])
    for _ in range(30):
        w=np.exp(x*beta);u=0.;info=0.
        for j in ue:
            y=t>=j;d=(t==j)&e;n=int(d.sum())
            sr=w[y].sum(); sx=(x[y]*w[y]).sum()
            dr=w[d].sum();dx=(x[d]*w[d]).sum()
            u+=g[d].sum()
            for k in range(n):
                m=(sx-dx*k/n)/(sr-dr*k/n)
                u-=m;info+=m*(1-m)
        if info<=0:return None
        delta=u/info;beta+=delta
        if abs(beta)>10:return None
        if abs(delta)<1e-11:break
    se=1/math.sqrt(info)
    return {'HR':math.exp(beta),'CI95':[math.exp(beta-1.95996398454*se),math.exp(beta+1.95996398454*se)]}

def probe_map(p):
    r={}
    with gzip.open(f'{p}.annot.gz','rt',errors='replace') as f:
        csvr=csv.reader(f,delimiter='\t')
        for a in csvr:
            if a and a[0]=='ID':
                k=a.index('Gene symbol');j=a.index('Gene ID');break
        for a in csvr:
            if len(a)>j:
                # The two older-name non-matches are checked by their NCBI identifiers.
                g=a[k] if a[k] in W else {'64114':'TMBIM1','7430':'EZR'}.get(a[j])
                if g:r[a[0]]=g
    return r

def expr(n, want, compare_cols=()):
    z={}; cc={}
    with gzip.open(f'GSE{n}.gz','rt') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'):break
        h=next(csv.reader(f,delimiter='\t'))
        assert h[0]=='ID_REF'
        index={g:i+1 for i,g in enumerate(h[1:])}
        jj=[index[g] for g in compare_cols]
        for line in f:
            if line.startswith('!series_matrix_table_end'):break
            p=line.split('\t',1)[0].strip('"')
            if p in want or jj:
                a=next(csv.reader([line],delimiter='\t'))
                assert a[0]==p
                if p in want:z[p]=np.asarray([val(x) for x in a[1:]])
                if jj:cc[p]=np.asarray([val(a[j]) for j in jj])
    return h[1:], z, cc

def model_control(records):
    out={}
    for n in (88770,42568,58644,103091,20711,21653,24450):
        keys,m,h=records[n]
        p=h['!Sample_platform_id'][0][0]; ann=probe_map(p)
        axis,z,_=expr(n,ann)
        assert axis==keys
        G={g:np.asarray([z[k] for k in z if ann[k]==g]) for g in W}
        G={g:s for g,s in G.items() if len(s)}
        r={'missing_by_official_annotation':sorted(set(W)-set(G)),
           'probe_count_by_gene':{g:len(x) for g,x in sorted(G.items())},'primary_source_endpoint':{}}
        panel=PANEL[n];_,ticks,hg,lg=FIG[panel]
        t,e,ok=endpoint(m,PAIRS[n][0])
        for form in ('matrix_raw','log2p1_nonnegative','within_archive_gene_z'):
            x=[]
            for g,v in G.items():
                y=v.mean(axis=0)
                if form=='log2p1_nonnegative':y=np.log2(1+np.maximum(y,0))
                if form=='within_archive_gene_z':y=(y-y.mean())/y.std(ddof=1)
                x.append(y*W[g])
            st=measure(t,e,sum(x)[ok],hg[0],ticks)
            r['primary_source_endpoint'][form]=st
        out[n]=r
    return out

def parent_child(records):
    p, pm, ph = records[103091]; a, am, ah = records[58812]; b, bm, bh=records[83937]
    overlap=sorted(set(p)&set(a)); ix={v:i for i,v in enumerate(p)}; jx={v:i for i,v in enumerate(a)}
    _,_,d=expr(103091,{},overlap); _,_,e=expr(58812,{},overlap)
    ok=set(d)&set(e);assert len(ok)==len(d)==len(e)
    equal=np.ones(len(overlap),dtype=bool);negative=equal.copy()
    for x in ok:
        equal&=np.isclose(d[x],e[x],rtol=0,atol=0,equal_nan=True)
        negative&=np.isclose(d[x],np.roll(e[x],1),rtol=0,atol=0,equal_nan=True)
    pt,pe,pk=endpoint(pm,PAIRS[103091][0])
    return {'parent_GSM':len(p),'child1_GSM':len(a),'child2_GSM':len(b),
            'two_children_union_equals_parent':set(a)|set(b)==set(p),
            'child1_child2_overlap':len(set(a)&set(b)),
            'parent_OS_GSM_equals_first_child_all_GSM':set(np.asarray(p)[pk])==set(a),
            'shared_array_GSM_n':len(overlap),'shared_probes':len(ok),
            'identical_full_processed_expression_vectors':sum(equal),
            'rotated_nonmatching_GSM_control_full_vector_equality':sum(negative),
            'matched_public_OS_and_MFS_fields':sum(all(pm[ix[v]].get(k)==am[jx[v]].get(k) for k in ('os (days)','death','mfs (days)','meta')) for v in overlap)}

def metabric():
    def rd(f):
        with open(f) as z:return list(csv.DictReader((s for s in z if not s.startswith('#')), delimiter='\t'))
    with open(METAHEAD) as f: cols=next(csv.reader(f,delimiter='\t'))[2:]
    patients={x['PATIENT_ID']:x for x in rd('metabric-clinical-patient.tsv')}
    samples={x['SAMPLE_ID']:x['PATIENT_ID'] for x in rd('metabric-clinical-sample.tsv')}
    case=[patients[samples[x]] for x in cols]; _,t,hi,lo=FIG['E']
    r={}
    for name,k,e0 in [('OS','OS_MONTHS','OS_STATUS'),('RFS','RFS_MONTHS','RFS_STATUS')]:
        z=np.asarray([val(x[k]) for x in case]);e=np.asarray([stat(x[e0]) for x in case]);ok=np.isfinite(z)&(e>=0)
        r[name]={'all_complete_at_risk':risk(z[ok]*365.25/12,t),'complete_positive_time_at_risk':risk(z[ok&(z>0)]*365.25/12,t)}
    return {'source_expression_n':len(cols),'figure_total':np.add(hi,lo),'source_tables':r}

def nomogram_58644(M):
    ticks=[0,1000,2000,3000,4000]
    hi=[19,5,3,2,0]
    lo=[96,84,58,41,8]
    by={}
    filters={'stage_known':('stage',),'stage_and_age_known':('stage','age'),
             'stage_and_age_and_lymph_known':('stage','age','lymph')}
    for name,keys in filters.items():
        q=[r for r in M if all(r.get(k,'na') not in ('na','') for k in keys)]
        t,e,_=endpoint(q,PAIRS[58644][0])
        each=risk(t,ticks)
        by[name]={'n':len(t),'distant_metastatic_events':sum(e),'at_risk':each,
                  'matches_OS_labeled_panel':np.array_equal(each,np.add(hi,lo))}
    return {'figure':'6F','dataset':'GSE58644','vertical_axis_label':'Overall survival',
            'figure_ticks_days':ticks,'figure_high_at_risk':hi,'figure_low_at_risk':lo,
            'figure_total_at_risk':np.add(hi,lo),'public_source_DMFS_checked':by}

def fmt(x):
    if isinstance(x,(bool,np.bool_)):return bool(x)
    if isinstance(x,(int,np.integer)):return int(x)
    if isinstance(x,(float,np.floating)):return float(format(x,'.12g'))
    if isinstance(x,np.ndarray):return fmt(x.tolist())
    if isinstance(x,(list,tuple)):return [fmt(y) for y in x]
    if isinstance(x,dict):return {k:fmt(v) for k,v in x.items()}
    return x

def audit(fetch):
    s=ensure(fetch); ob={}; rec={n:header(n) for n in N}
    for n,(g,m,h) in rec.items():
        p=PANEL[n]; _,time,hi,lo=FIG[p]; total=np.add(hi,lo)
        by={}
        for config in PAIRS[n]:
            t,e,_=endpoint(m,config);c=risk(t,time)
            by[config[0]]={'time_field':config[1],'event_field':config[2],'days_per_source_unit':config[3],
                           'exclude_zero_times':config[4],'N':len(t),'events':sum(e),
                           'risk_table':c,'fig5_ticks_agree':sum(c==total),'all_match':np.array_equal(c,total),
                           'one_year_event_censored_and_control':[sum((t<=365.25)&e),sum((t<=365.25)&~e),sum(t>365.25)]}
        ob[n]={'series_kind':h['!Series_type'][0][0],'platform':sorted(set(h['!Sample_platform_id'][0])),
               'official_archive_GSM_n':len(g),'figure_panel':p,'outcomes':by}
    med={}
    for p in 'ABCD':
        label,t,hi,lo=FIG[p];k=hi[0];l=lo[0];n=k+l
        med[p]={'dataset':label,'printed_high':k,'printed_low':l,'minimum_exact_ties_for_above_own_median_rule':l-((n-1)//2)}
    f4={a:{'five_printed_C_index':q,'printed_summary':c,'mean_of_cells':np.mean(q),
            'mean_from_cells_excluding_METABRIC':np.mean(q[1:]),
            'mean_cells_excluding_METABRIC_and_GSE21653':np.mean(np.asarray(q)[[1,2,4]])}
        for a,(q,c) in F4.items()}
    primary_gh=[58644,42568,88770]; validation_gh=[103091,20711,21653,24450]
    other={f'{a}_{b}':len(set(rec[a][0])&set(rec[b][0])) for a in primary_gh for b in validation_gh}
    note=gzip.open('GSE58644_readme.txt.gz','rt').read()
    assert 'Distant Metastasis Free Survival (DMFS) in months' in note
    jbr={'DOI':'10.7555/JBR.40.20260038','fig5_source_derived_record_groups':ob,
         'GSE20711_one_year_bootstrap_n88_probability_resamples_with_no_early_event':(87/88)**88,
         'figure_4D_columns':['METABRIC','GSE24450','GSE103091','GSE21653','GSE20711'],
         'figure_4D_model_selection':f4,'figure_5_risk_table':FIG,'figure_5_median_conditional':med,
         'published_Ridge_formula':W,'public_array_probe_score_sensitivity':model_control(rec),
         'named_GEO_development_vs_external_archive_GSM_overlap':other,'METABRIC_public_OS_RFS_control':metabric(),
         'figure_6F_GSE58644_nomogram':nomogram_58644(rec[58644][1])}
    return {'public_objects':s,'Jiang2026':jbr,
            'Yang2021_DOI':'10.18632/aging.203360','GSE103091_parent_GSE58812_child_lineage':parent_child(rec)}

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--cache',type=pathlib.Path,default=pathlib.Path('.'))
    ap.add_argument('--fetch',action='store_true')
    a=ap.parse_args()
    if a.fetch:a.cache.mkdir(parents=True,exist_ok=True)
    os.chdir(a.cache)
    print(json.dumps(fmt(audit(a.fetch)),indent=2,sort_keys=True,allow_nan=False,ensure_ascii=False))
