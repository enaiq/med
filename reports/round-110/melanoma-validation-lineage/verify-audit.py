#!/usr/bin/env python3
"""Independent aggregate checks for shared source arrays, ranking and risk-table endpoints."""
import argparse,csv,gzip,hashlib,io,json,math,re
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
HOME=Path(__file__).resolve().parent

def hash_bytes(b):return hashlib.sha256(b).hexdigest()
def checked(path,h):
    b=path.read_bytes()
    if hash_bytes(b)!=h:raise ValueError('Source edition mismatch: '+path.name)
    return b
def rows(b):
    return csv.reader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(b)),encoding='utf8',errors='replace'),delimiter='\t')

def load_matrix(b, selected=None, read_expression=True):
    m=defaultdict(list);z={};sid=[]
    for q in rows(b):
        if not q:continue
        if q[0].startswith('!Sample_') and len(q)>1:m[q[0]].append(q[1:])
        if q[0]=='ID_REF':
            sid=q[1:]
            if not read_expression:break
        if sid and (selected is None and q[0].startswith('ILMN_') or selected is not None and q[0] in selected):
            z[q[0]]=[float(x) if x not in ('NA','null','') else float('nan') for x in q[1:]]
    return m,z,sid

def ch(m):
    return {x[0].split(':',1)[0].lower():[p.split(':',1)[1].strip().lower() for p in x]
      for x in m['!Sample_characteristics_ch1'] if ':'in x[0]}

def pairm(a,b):
    import numpy as np
    ma,ga,ida=a;mb,gb,idb=b
    titles=[]
    for m in ma,mb:
        titles.append([re.search(r'tumou?r\s*[_-]?id[\s_-]*([0-9]+)',v,re.I).group(1).lstrip('0')or'0'
                        for v in m['!Sample_title'][0]])
    keys=sorted(set(titles[0])&set(titles[1]))
    ii=[[p.index(k)for k in keys]for p in titles]
    probes=sorted(ga.keys()&gb.keys())
    A=np.array([ga[k]for k in probes]);B=np.array([gb[k]for k in probes])
    xa,xb=A[:,ii[0]],B[:,ii[1]]
    cor=np.corrcoef(xa.T,xb.T)[:len(keys),len(keys):]
    md=[{hash_bytes(np.ascontiguousarray(x[:,k]).tobytes()):k for k in range(x.shape[1])}for x in (A,B)]
    kk=sorted(md[0].keys()&md[1].keys()); jk=[[z[k]for k in kk]for z in md]
    xx,yy=A[:,jk[0]],B[:,jk[1]]
    od=cor[~np.eye(len(keys),dtype=bool)]
    cc,dd=ch(ma),ch(mb)
    st=[(cc['patient last status'][i],dd['patient last status'][j])for i,j in zip(*jk)]
    stage='survival from stage iii tumour banked (months)'
    dt=[abs(float(cc[stage][i])-float(dd[stage][j]))for i,j in zip(*jk)]
    common=np.corrcoef(A.T,B.T)[:A.shape[1],A.shape[1]:]
    return {'n':[len(ida),len(idb)],'official_sample_ids_intersection':len(set(ida)&set(idb)),
     'common_probes':len(probes),'title_key_exact_alignment_pairs':len(keys),
     'title_key_exact_numeric_cells':int((xa==xb).sum()),'exact_vector_pairs_all_columns':len(kk),
     'exact_vector_numeric_cells':int((xx==yy).sum()),
     'exact_vector_pairs_with_same_title_key':sum(titles[0][i]==titles[1][j]for i,j in zip(*jk)),
     'exact_vector_pairs_mutual_best_correlation':sum(common[i,:].argmax()==j and common[:,j].argmax()==i for i,j in zip(*jk)),
     'different_title_key_negative_control_correlation_max_title_aligned':round(float(od.max()),8),
     'published_status_edition_known_melanoma_class_changes':sum((a=='dead melanoma')!=(b=='dead melanoma')for a,b in st),
     'published_status_edition_any_death_flag_changes':sum(a.startswith('dead')!=b.startswith('dead') for a,b in st),
     'banking_start_times_change_gt_one_month':sum(t>1 for t in dt)}

def lmm_time_sets(g,m,years):
    x=ch(m)
    if g=='GSE65904':
        pairs={'DSS':('disease specific survival in days','disease specific survival (1=death, 0=alive)'),
        'DMFS':('distant metastasis free survival in days','distant metastasis free survival (1=death, 0=alive)')}
    else:
        z='staus dead or alive'
        pairs={'time_after_metastasis':('days lived since metastasis',z),'initial_diagnosis_field':('days since initial diagnosis',z)}
    out={}
    for k,(u,v)in pairs.items():
        d=[(float(t),int(e))for t,e in zip(x[u],x[v])if e in ('0','1') and re.fullmatch(r'(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)',t)]
        out[k]={'complete':len(d),'events':sum(e for _,e in d),
            'all_groups_combined_365_25_days_per_year':[sum(t>=j*365.25 for t,_ in d)for j in years]}
    return out

def check_source_files(p, x, raw=False):
    ss=x['series_sha256'];m={}
    for g,s in ss.items():
        z=checked(p/(g+'_series_matrix.txt.gz'),s)
        m[g]=load_matrix(z,read_expression=g in ('GSE53118','GSE54467'))
    p0=pairm(m['GSE53118'],m['GSE54467'])
    assert p0==x['source_pair']
    for g,j in x['li_fig5'].items():
        assert lmm_time_sets(g,m[g][0],j['years'])==j['public_endpoints']
    if raw:
        b=[checked(p/(k+'_RAW.tar'),x['raw_archive']['sha256'])
           for k in ('GSE53118','GSE54467')]
        assert len(b[0])==len(b[1])==x['raw_archive']['n_bytes_each'] and b[0]==b[1]

def lmm_logrank(T,E,M):
    import numpy as np
    u=v=0.
    for d in sorted(set(T[E==1])):
        at=T>=d; n=int(at.sum());ne=int(np.sum((T==d)&(E==1)));hx=int((at&M).sum())
        u+=int(np.sum((T==d)&(E==1)&M))-ne*hx/n
        if n>1:v+=ne*(n-ne)*hx*(n-hx)/(n*(n-1)*n)
    return math.erfc(abs(u)/math.sqrt(2*v)) if v>0 else 1.0

def verify_lmm_source(x,p):
    import numpy as np
    o={}
    genes=('LCP2','GPR143','TSPAN13','ACOX2')
    for g,j in x['li_score_reconstruction'].items():
        b=checked(p/(g+'_series_matrix.txt.gz'),x['series_sha256'][g])
        probes=j['probes']; ks={k for v in probes.values()for k in v}
        mt,pv,_=load_matrix(b,selected=ks); meta=ch(mt)
        M=np.array([np.array([pv[k] for k in probes[gene]]).mean(0)for gene in genes])
        for mode in ('as_deposited','within_cohort_z'):
            A=M if mode=='as_deposited' else (M-M.mean(1)[:,None])/M.std(1)[:,None]
            S=np.array([-.178,.06,.009,-.101])@A
            ff=x['li_fig5'][g]; fig=np.array(list(zip(ff['printed_high'],ff['printed_low'])))
            if g=='GSE65904':
                cols={k:(prefix+' in days',prefix+' (1=death, 0=alive)')for k,prefix in
                      (('DSS','disease specific survival'),('DMFS','distant metastasis free survival'))}
            else:
                cols={'time_after_metastasis':('days lived since metastasis','staus dead or alive'),
                      'initial_diagnosis_field':('days since initial diagnosis','staus dead or alive')}
            for name,(tc,ec)in cols.items():
                keep=[i for i,(t,e)in enumerate(zip(meta[tc],meta[ec]))if e in ('0','1') and
                      re.fullmatch(r'(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)',t)]
                T=np.array([float(meta[tc][i])for i in keep]);E=np.array([int(meta[ec][i])for i in keep]);Y=S[keep]
                comp=((T[:,None]<T)|((T[:,None]==T)&(E<E[:,None])))&E[:,None].astype(bool)
                C=(np.sum((Y[:,None]>Y)&comp)+.5*np.sum((Y[:,None]==Y)&comp))/comp.sum()
                M0=Y>np.median(Y);M1=np.zeros(len(E),dtype=bool)
                M1[np.argsort(-Y,kind='stable')[:fig[0,0]]]=True
                rr=np.array([[np.sum(M1 & (T>=t*365.25)),np.sum((~M1)&(T>=t*365.25))] for t in ff['years']])
                o[g+':'+name+':'+mode]={'n':len(E),'events':int(E.sum()),'Harrell_c':round(float(C),9),
                    'median_split_logrank_p':round(lmm_logrank(T,E,M0),9),
                    'fixed_published_high_group_size_sensitivity_logrank_p':round(lmm_logrank(T,E,M1),9),
                    'split_cell_hits_with_figure_at_365_25_days_per_year':int((rr==fig).sum())}
    assert o==x['li_lmm_score_summary']


def mean(a):return sum(a)/len(a)
def outn(v):return round(float(v),9)
def rerank(x):
    def score(a):
        z=[F(v)for v in a]
        return {'six_equal':mean(z),
             'five_keep_GSE54467':mean(z[:2]+z[3:]),
             'five_keep_GSE53118':mean(z[:3]+z[4:]),
             'five_Australian_editions_mean':mean(z[:2]+[mean(z[2:4])]+z[4:])}
    sx={k:score(v)for k,v in x.items()}
    each=F(1,2000)
    res={}
    for k,s in sx.items():
        z={j:outn(v)for j,v in s.items()}
        if k!='GBM':
            z['margin_over_GBM_upper_lower_rounding']={}
            for c,n in s.items():
                d=n-sx['GBM'][c]
                z['margin_over_GBM_upper_lower_rounding'][c]={'nominal':outn(d),'lower':outn(d-2*each),'upper':outn(d+2*each)}
        res[k]=z
    return res

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--source-dir',type=Path,help='optional directory of four official matrices')
    ap.add_argument('--check-raw-archives',action='store_true',help='compare two local official archives without extracting records')
    p=ap.parse_args()
    x=json.loads((HOME/'source-values.json').read_text())
    if p.source_dir:
        check_source_files(p.source_dir,x,p.check_raw_archives)
        verify_lmm_source(x,p.source_dir)
    elif p.check_raw_archives:ap.error('--check-raw-archives requires --source-dir')
    ex={}; rank=rerank(x['peng_fig3_c_index'])
    for k,j in x['li_fig5'].items():
        s=[a+b for a,b in zip(j['printed_high'],j['printed_low'])]
        ex[k]={'figure_risk_sum':s,'year_positions':j['years'],'source_comparisons':{}}
        for z,c in j['public_endpoints'].items():
            v=c['all_groups_combined_365_25_days_per_year']
            ex[k]['source_comparisons'][z]=c|{'matches':sum(a==b for a,b in zip(s,v))}
    a=x['wan']; room=a['public_array_rows'];s=a['reported_people']; base=sum(room)
    cap=a['Australia_unique_people']+a['NY_unique_people']+a['Lund_max_unique_people']
    r={'sum_source_measurements':base,'reported_pooled_number':s,
       'minimum_omitted_measurements_if_standard_pool':base-s,
       'maximum_distinct_people':cap,'minimum_records_over_person_cap':s-cap,
       'minimum_both_Australian_record_pairs_if_reported_rows':a['Australia_unique_people']-(base-s)}
    print(json.dumps({'lineage':x['source_pair'],'raw_archive':x['raw_archive'],'peng_same_cohort_one_vote':rank,
          'wan_person_count_bound':r,'li_fig5_risk_table':ex,
          'li_lmm_fixed_score_sensitivity':x['li_lmm_score_summary'],'li_fig5k_printed':x['li_fig5k']},indent=2,sort_keys=True))
if __name__=='__main__':main()
