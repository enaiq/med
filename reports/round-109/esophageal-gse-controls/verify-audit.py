#!/usr/bin/env python3
"""Public summary checks. Local matrix reads keep all individual keys in process memory."""
import argparse, csv, gzip, io, json, re, math, statistics, hashlib
from collections import Counter, defaultdict
from pathlib import Path
HOME=Path(__file__).resolve().parent

def ll(source):
    return io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(source)),encoding='utf8',errors='replace')

def sha(b):
    return hashlib.sha256(b).hexdigest()

def assrt(b, expect):
    if sha(b) != expect: raise ValueError('Input file edition does not match the published manifest.')

def groups(g,meta):
    out=defaultdict(list); pid=defaultdict(list)
    cats={26886:{"Barrett's esophagus":"BE","esophageal adenocarcinoma":"EAC",
                 "esophageal squamous epithelium":"NE","esophageal squamous cell carcinoma":"ESCC"},
          92396:{"esophageal tumor":"EAC","normal esophageal tissue":"NE","pooled normal esophageal tissue":"POOL"}}
    for i,(x,y) in enumerate(zip(meta['!Sample_title'],meta['!Sample_source_name_ch1'])):
        n=None
        if g==1420:
            k,n=re.search(r'\((N|B|ADC)(\d+)\)',x).groups(); key={'N':'NE','B':'BE','ADC':'EAC'}[k]
        elif g==13898:
            k,n=re.match(r'^(ESO_ST|BARRETT|EAC)_(\d+)',x).groups()
            key={'ESO_ST':'NE','BARRETT':'BE','EAC':'EAC'}[k]
        else:
            key=cats[g][y]
        out[key].append(i)
        if n is not None:pid[key,n].append(i)
    return out,pid

def matrix(b):
    m={}; rows={}
    with ll(b) as f:
        for q in csv.reader(f,delimiter='\t'):
            if not q:continue
            if q[0] in ('!Sample_title','!Sample_source_name_ch1'):m[q[0]]=q[1:]
            elif q[0] and q[0][0]!='!' and q[0]!='ID_REF' and m and len(q)>2:
                rows[q[0]]=list(q[1:])
    return m,rows

def gene_annot(b):
    mapping={}; seen=False
    with ll(b) as f:
        for l in f:
            if l.lower().startswith('!platform_table_begin'):seen=True;continue
            if l.lower().startswith('!platform_table_end'):break
            if not seen:continue
            q=l.rstrip('\r\n').split('\t')
            if q[0]=='ID':
                i0=q.index('ID'); ig=next(i for i,x in enumerate(q) if x.lower() in ('gene symbol','symbol','gene_symbol'));continue
            if len(q)>max(i0,ig) and q[ig].strip():mapping[q[i0]]=q[ig].strip()
    return mapping

def stats(a,b,cut=None):
    win=sum(x>y for x in a for y in b); tie=sum(x==y for x in a for y in b)
    ua=[sum((x>y)+.5*(x==y) for y in b)/len(b) for x in a]
    ub=[sum((x>y)+.5*(x==y) for x in a)/len(a) for y in b]
    def at(v):return [sum(x>=v for x in a),sum(y<v for y in b)]
    xx=sorted([(x,1) for x in a]+[(x,0) for x in b],reverse=True)
    seq=[]; p=n=0
    for x,k in xx:
        p+=k;n+=1-k
        if seq and seq[-1][0]==x:seq[-1]=(x,p,n)
        else:seq.append((x,p,n))
    grid=[[p,n]for _,p,n in seq]
    eq=sum(p==len(a) and n==0 for p,n in grid)
    return {'n':[len(a),len(b)],'strict_wins':win,'ties':tie,
            'case_v_variance':round(statistics.variance(ua),12),
            'control_v_variance':round(statistics.variance(ub),12),
            'means':[round(statistics.mean(x),8)for x in (a,b)],
            'max_youden':round(max([0.0]+[p/len(a)-n/len(b) for p,n in grid]),10),
            'perfect_thresholds':eq,'threshold_ge_positive_lt_control':None if cut is None else at(cut)}

def get_array_data(d,x,official=False):
    got={}; s={}
    for sk, cfg in x['series'].items():
        g=int(sk[3:]); p=cfg['platform']
        if official:
            b=(d/(sk+'_series_matrix.txt.gz')).read_bytes()
            assrt(b,cfg['sha']);meta,rows=matrix(b)
            probes={k:rows[k] for k in x['probe_symbols'].get(sk,{})}
        else:
            fx=json.loads((d/(sk+'.reduced.local.json')).read_text())
            if fx['sha']!=cfg['sha']:raise ValueError(sk+' matrix mismatched')
            meta=fx['metadata']
            probes={k:v['value'] for k,v in fx['probes'].items()}
        cs,pid=groups(g,meta)
        got[sk]={'source_columns':sum(map(len,cs.values())),'classes':{k:len(v) for k,v in sorted(cs.items())}}
        if g==1420:
            sets=[{a for k,a in pid if k==j} for j in ('NE','BE','EAC')]
            got[sk]['all_three_tissue_donor_n']=len(set.intersection(*sets))
        if g==13898:
            got[sk]['EAC_arrays_per_donor_distribution']=dict(sorted(Counter(len(v) for k,v in pid.items() if k[0]=='EAC').items()))
        for key,gene in x['probe_symbols'].get(sk,{}).items():
            val=list(map(float,probes[key]))
            cas={j:[val[i]for i in ix] for j,ix in cs.items()}
            for a,b in x['contrasts'][sk][gene]:
                c=f'{sk}:{gene}:{key}:{a}/{b}'
                s[c]=stats(cas[a],cas[b],cut=6.540 if sk=='GSE13898' else None)
                if sk=='GSE13898' and a=='EAC':
                    m=[statistics.mean(val[i]for i in group) for k,group in sorted(pid.items()) if k[0]=='EAC']
                    s[c+':one_mean_per_eac_donor']=stats(m,cas[b],cut=6.540)
    return json.loads(json.dumps({'cohorts':got,'sufficient_statistics':s},sort_keys=True))

def fingerprint(g, annotated, mat, supp):
    import numpy as np
    cs, p=groups(g,mat[0]); ids=list(mat[1]); x=np.asarray([[float(z) if z not in ('','NA','NaN','null') else np.nan for z in mat[1][pid]] for pid in ids])
    if g==13898:
        pp=sorted(v for k,v in p.items() if k[0]=='EAC')
        collection={'all_75_arrays':x[:,cs['EAC']], 'first_64_donors':x[:,[v[0]for v in pp]],
            'last_64_donors':x[:,[v[-1]for v in pp]], 'mean_64_donors':np.array([x[:,v].mean(axis=1)for v in pp]).T,
            '53_singleton_donors':x[:,[v[0]for v in pp if len(v)==1]], 'barrett_15':x[:,cs['BE']]}
    else:
        collection={k:x[:,cs[k]] for k in ('EAC','BE','ESCC')}
    index=defaultdict(list)
    for i,k in enumerate(ids):
        if k in annotated:index[annotated[k]].append(i)
    control=x[:,cs['NE']]; qs={}
    ts=[.0001,.0005,.001,.005]
    for k,C in collection.items():
        a,b=C.mean(1),control.mean(1)
        av=(a*C.shape[1]+b*control.shape[1])/(C.shape[1]+control.shape[1]);fc=a-b
        dist=[]; unique=[]
        for s,d,z in supp:
            ii=index.get(s,[])
            if not ii:continue
            h,j=fc[ii],av[ii]
            u=float(np.maximum(np.abs(h-d),np.abs(j-z)).min())
            v=float(max(abs(h.mean()-d),abs(j.mean()-z)))
            if np.isfinite(u) and np.isfinite(v):dist.append([u,v])
            if len(ii)==1 and np.isfinite(d) and np.isfinite(z) and np.isfinite(b[ii[0]]):unique.append([d,z-b[ii[0]]])
        w=np.array(dist);q=np.array(unique)
        slope=float(np.sum(q[:,0]*q[:,1])/np.sum(q[:,0]**2))
        qs[k]={'n':[C.shape[1],control.shape[1]], 'mappable_rows':len(dist),'single_probe_rows':len(q),
               'single_probe_implied_case_fraction_through_origin':round(slope,9),
               'single_probe_implied_case_n_given_public_control_n':round(control.shape[1]*slope/(1-slope),9),
               'median_max_abs_error_probe_vs_mean':[round(float(z),9) for z in np.median(w,0)],
               'count_probe_both_at_tolerance':[int((w[:,0]<r).sum())for r in ts],
               'count_mean_both_at_tolerance':[int((w[:,1]<r).sum())for r in ts]}
    return {'tolerance':ts,'printed_rows':len(supp),'unique_printed_gene_symbols':len(set(s for s,_,_ in supp)),'hypotheses':qs}

def verify_supplement(d,w,expected,input_vals):
    import xlrd
    b=w.read_bytes();assrt(b,input_vals['mao_supplement_sha256'])
    book=xlrd.open_workbook(file_contents=b,on_demand=True)
    out={}
    for g,idx in (('GSE13898',0),('GSE26886',1)):
        j=input_vals['series'][g];p=j['platform']
        mb=(d/(g+'_series_matrix.txt.gz')).read_bytes();ab=(d/(p+'.annot.gz')).read_bytes()
        assrt(mb,j['sha']);assrt(ab,j['annotation_sha'])
        sheet=book.sheet_by_index(idx)
        values=[(str(a),float(b),float(c))for a,b,c,*_ in (sheet.row_values(i) for i in range(2,sheet.nrows))]
        out[g[3:]]=fingerprint(int(g[3:]),gene_annot(ab),matrix(mb),values)
    if out!=expected:raise ValueError('Supplement summary mismatch')

def analyse(x):
    source=x['matrix_aggregate']
    m={}
    for k,v in source['sufficient_statistics'].items():
        a,b=v['n']
        u=(v['strict_wins']+.5*v['ties'])/(a*b)
        se=math.sqrt(v['case_v_variance']/a+v['control_v_variance']/b)
        ci=[u-1.95996398454*se,u+1.95996398454*se]
        rr=lambda x:round(float(x),8)
        st=v['threshold_ge_positive_lt_control']
        m[k]={'n':v['n'],'auc_fixed_higher_direction':rr(u),'auc_delong_normal_ci':list(map(rr,ci)),
              'mean_difference':rr(v['means'][0]-v['means'][1]),
              'max_youden':v['max_youden'],'perfect_thresholds':v['perfect_thresholds'],
              'sensitivity_specificity_at_6_540':None if st is None else [rr(st[0]/a),rr(st[1]/b)]}
    print_rows=[]
    for gene,probe,s,d,a,k in x['lv_figure4_and5']:
        candidates={j.split(':')[2]:v['auc_fixed_higher_direction'] for j,v in m.items()
                    if j.startswith(f'{s}:{gene}:') and j.endswith(':'+d)}
        assert candidates
        print_rows.append({'series':s,'gene':gene,'figure':k,'contrast':d,'printed_auc':a,'chosen_common_probe':probe,
                           'all_probes_auc':candidates,'exact_published_auc_matches_at_three_decimals':sum(format(v,'.3f')==format(a,'.3f')for v in candidates.values())})
    return {'assay_checks':m,'public_cohort_sizes':source['cohorts'],'lv_figure_crosscheck':print_rows,
            'mao_two_statistic_source_fingerprints':x['mao_fingerprints'],'chen_dataset_wording':x['chen_wording']}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--reduced-dir',type=Path,help='optional, local non-deliverable reduced fixtures')
    ap.add_argument('--raw-dir',type=Path,help='optional directory with the public source matrix and platform editions obtained from their project pages')
    ap.add_argument('--supplement',type=Path,help='optional original published aggregate .xls from Mao; requires --raw-dir')
    ap.add_argument('--read-local-sufficient',action='store_true',help=argparse.SUPPRESS)
    aa=ap.parse_args()
    x=json.loads((HOME/'source-values.json').read_text())
    if aa.read_local_sufficient:
        print(json.dumps(get_array_data(aa.reduced_dir,x),indent=2,sort_keys=True));return
    if aa.reduced_dir and get_array_data(aa.reduced_dir,x)!=x['matrix_aggregate']:raise ValueError('Reduced aggregate mismatch')
    if aa.raw_dir and get_array_data(aa.raw_dir,x,official=True)!=x['matrix_aggregate']:raise ValueError('Original GEO matrix aggregate mismatch')
    if aa.supplement:
        if not aa.raw_dir:ap.error('--supplement requires --raw-dir')
        verify_supplement(aa.raw_dir,aa.supplement,x['mao_fingerprints'],x)
    print(json.dumps(analyse(x),indent=2,sort_keys=True))

if __name__=='__main__':main()
