#!/usr/bin/env python3
"""Recount published ROC vertices, KM steps, and public series without producing individual rows."""
import argparse,csv,gzip,hashlib,io,json,math,re,statistics as st,unicodedata
from collections import Counter,defaultdict
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent

def sha(b): return hashlib.sha256(b).hexdigest()
def source(paths, name, sig):
    b=(paths/name).read_bytes()
    if sha(b)!=sig: raise ValueError("Source edition mismatch: "+name)
    return b

def fmt(n,d,printed):
    per=F(100*n,d);p=F(printed)
    h=F(1,2*10**(len(printed.split('.')[1])if'.'in printed else 0))
    return p-h<=per<p+h

def auc_counts(nodes):
    w=sum((x2-x1)*(y1+y2)for (x1,y1),(x2,y2)in zip(nodes,nodes[1:]))
    n=nodes[-1]
    return {'half_pair_numerator':w,'half_pair_denominator':2*n[0]*n[1],'auc':round(w/(2*n[0]*n[1]),10)}

def fit_grids(observed,axes,n):
    x0,x1,y0,y1=axes
    fit={}
    for case in range(1,n):
        control=n-case
        errors=[]
        for x,y in observed:
            ex=abs((x-x0)-round((x-x0)*control/(x1-x0))*(x1-x0)/control)
            ey=abs((y0-y)-round((y0-y)*case/(y0-y1))*(y0-y1)/case)
            errors.extend((ex,ey))
        fit[case]=(max(errors),math.sqrt(sum(t*t for t in errors)/len(errors)))
    return {'grid_count_with_max_3px':sum(m<=3 for m,_ in fit.values()),
            'best_fits':[[k,n-k,round(maxerr,5),round(rms,5)]for k,(maxerr,rms)in sorted(fit.items(),key=lambda q:q[1])[:4]]}

def logrank(nh,nl,dh,dl):
    nh,nl=int(nh),int(nl);U=V=F(0)
    for a,b in zip(dh,dl):
        nt=nh+nl;e=a+b
        U+=a-F(nh*e,nt);V+=F(nh*nl*e*(nt-e),nt*nt*(nt-1));nh-=a;nl-=b
    chi=float(U*U/V)
    return {'remaining_high_low':[nh,nl],'logrank_chi2':round(chi,10),'logrank_p':round(math.erfc(math.sqrt(chi/2)),12),
            'all_deaths_in_each_cluster':[a+b for a,b in zip(dh,dl)]}

def rgb(b): 
    import numpy as np
    from PIL import Image
    return np.asarray(Image.open(io.BytesIO(b)).convert('RGB'),dtype='int16')

def probes_z(a,axes,counts):
    import numpy as np
    x0,x1,y0,y1=axes
    r,g,b=a.transpose(2,0,1)
    mask=[(b-r>=22)&(b-g>=12)&(g-r>=10),(r-g>=30)&(b-g>=15)&(r-b>=12),(g-r>=25)&(g-b>=20)]
    ans=[]
    for m,(tp,tn,case,control)in zip(mask,counts):
        fpr=1-tn/control; xp=x0+(x1-x0)*fpr
        rr,cc=np.where(m); yy=rr[(abs(cc-xp)<=4)&(rr>=y1-2)&(rr<=y0+2)]
        miny,maxy=int(min(yy)),int(max(yy))
        lo=(y0-maxy-2)/(y0-y1);hi=(y0-miny+2)/(y0-y1)
        ans.append({'pixel_window_y':[miny,maxy],'conservative_tpr_range': [round(lo,8),round(hi,8)],
          'operating_point_tpr':round(tp/case,8),'operating_point_fpr':round(fpr,8),
          'gap_to_figure_tpr_upper': round(tp/case-hi,8)})
    return ans

def check_gu_pdf(b,rows):
    import fitz,numpy as np
    doc=fitz.open(stream=b,filetype='pdf')
    for k,v in rows.items():
        xref=v['xref']; assert sha(doc.xref_stream_raw(xref))==v['xref_raw_sha256']
        p=fitz.Pixmap(fitz.csRGB,fitz.Pixmap(doc,xref))
        a=np.frombuffer(p.samples,dtype=np.uint8).reshape(p.height,p.width,3).astype('int16')
        r,g,b=a.transpose(2,0,1)
        rr,cc=np.where((b-r>25)&(b-g>10))
        miss=[]
        for x,y in v['observed_nodes_px']:
            dist2=int(((rr-y)**2+(cc-x)**2).min())
            if dist2>36: miss.append((x,y,dist2))
        assert not miss,(k,miss)

def check_km_figure(b,v):
    import numpy as np
    a=rgb(b); r,g,b=a.transpose(2,0,1)
    morph=[(b-r>=15)&(b-g>=10),(r-g>=20)&(b-g>=8)]
    for line,(mask,ds,n) in enumerate(zip(morph,[v['deaths_high'],v['deaths_low']],v['n_high_low'])):
        y0,y1=v['axes_y']
        for i,(x,loss) in enumerate(zip(v['plateau_x'],[0]+list(sum(ds[:i])for i in range(1,len(ds)+1)))):
            yi=y1+(y0-y1)*loss/n
            yy,xx=np.where(mask[:,x-3:x+4])
            if line==0 and i==0 and not len(yy):
                continue # first level equals the separately verified low-expression line
            assert len(yy) and min(abs(yi-yy))<=3.5,(x,yi)

def read_matrix(b):
    text=gzip.decompress(b).decode('utf8')
    m=defaultdict(list);z={};nr=0
    for a in csv.reader(io.StringIO(text),delimiter='\t'):
        if not a:continue
        if a[0].startswith('!Sample_'): m[a[0]].append(a[1:])
        elif a[0]=='ID_REF':nr=len(a)-1
        elif nr and len(a)==nr+1:z[a[0]]=tuple(a[1:])
    return m,z,nr

def platform(b):
    lines=b.decode('utf8',errors='replace').splitlines()
    start=next(i for i,l in enumerate(lines) if l.startswith('!platform_table_begin'))
    end=next(i for i,l in enumerate(lines) if l.startswith('!platform_table_end'))
    return list(csv.DictReader(lines[start+1:end],delimiter='\t'))

def flags(k,m):
    labs=m['!Sample_title'][0]
    r={'GSE69002':r'TCa patient','GSE113956':r'^OSCC patient','GSE124566':r'^Tongue_cancer_'}[k]
    return [bool(re.search(r,x,re.I)) for x in labs]

def cv(b,key,query):
    return next([t.split(':',1)[1].strip()for t in l]for l in b[key]if l[0].split(':',1)[0].lower()==query)

def val(s):
    return float(s)if s not in ('null','NA','','NaN')else float('nan')

def exact_u_p(a,b):
    # Conditional permutation over ranks, counting all group assignments including ties.
    from itertools import combinations
    x=list(a)+list(b); v=sorted(enumerate(x),key=lambda t:t[1]);r=[0]*len(x); i=0
    while i<len(v):
        j=i+1
        while j<len(v)and v[j][1]==v[i][1]: j+=1
        for k in range(i,j): r[v[k][0]]=i+j+1
        i=j
    n=len(a); mid=n*(len(x)+1);rad=abs(sum(r[:n])-mid)
    if math.comb(len(x),n)>1_000_000: return None
    return round(sum(abs(sum(c)-mid)>=rad for c in combinations(r,n))/math.comb(len(x),n),10)

def measurement(z,lab,names):
    rows=[z[k]for k in names if k in z]
    vals=[]
    for j in range(len(lab)):
        q=[val(k[j])for k in rows if math.isfinite(val(k[j]))]
        vals.append(st.mean(q)if q else float('nan'))
    aa=[y for x,y in zip(lab,vals)if x and math.isfinite(y)]
    bb=[y for x,y in zip(lab,vals)if not x and math.isfinite(y)]
    if not aa or not bb:return {'n_features':len(rows),'finite_counts':[len(aa),len(bb)]}
    more=sum(a>b for a in aa for b in bb); tie=sum(a==b for a in aa for b in bb)
    ll=len(aa)*len(bb);p=2*more+tie
    return {'n_features':len(rows),'finite_counts':[len(aa),len(bb)],
        'cases_mean':round(st.mean(aa),9),'controls_mean':round(st.mean(bb),9),
        'auc_high':round(p/(2*ll),10),'auc_low':round(1-p/(2*ll),10),
        'cross_pairs_case_higher_lower_tied':[more,ll-more-tie,tie],
        'same_rank_two_sided_permutation_p':exact_u_p(aa,bb)}

def zhao_pdf_table(b):
    import fitz
    doc=fitz.open(stream=b,filetype='pdf')
    l=[q.strip() for q in unicodedata.normalize('NFKC',doc[2].get_text()).splitlines()if q.strip()]
    return [[q,l[i+3]] for i,q in enumerate(l[:-3]) if re.fullmatch(r'hsa-(miR|let)-[-a-zA-Z0-9]+',q)
             and re.fullmatch(r'-?\d+\.\d+',l[i+3])]

def cross_zhao(v,p,t,yy):
    ann=defaultdict(list)
    for r in p:
        if r['Human_miRNA']:ann[r['Human_miRNA']].append(r['ID'])
    res=[]
    for name,vp in t:
        ids=[j for j in ann[name]if j in v]
        for k in ids:
            xs=[val(q)for q in v[k]]
            if not all(x>0 and math.isfinite(x)for x in xs): continue
            d=st.mean(math.log2(x)for x,y in zip(xs,yy)if y)-st.mean(math.log2(x)for x,y in zip(xs,yy)if not y)
            d0=float(vp);h=0.5*10**(-len(vp.split('.')[1]))
            res.append({'marker':name,'printed':vp,'case_minus_control':round(d,10),'matching_opposite_direction':abs(d+d0)<=h+1e-12,
               'matching_printed_direction':abs(d-d0)<=h+1e-12})
    return {'printed_rows':len(t),'all_candidate_probes_tried':len(res),'all_match_opposite':sum(q['matching_opposite_direction'] for q in res),
           'all_match_printed':sum(q['matching_printed_direction'] for q in res),'rows':res}

def geo(paths,g,verify_publisher_pdf=True):
    D={k:read_matrix(source(paths,k+'_series_matrix.txt.gz',v))for k,v in g['matrices'].items()}
    P={k:platform(source(paths,k+'.soft.txt',v))for k,v in g['annotations'].items()}
    if verify_publisher_pdf:
        ans_z=zhao_pdf_table(source(paths,'zhao.pdf',g['zhao_pdf_sha256']))
        assert ans_z==g['zhao_printed_log2fc']
    ans={'series_sizes':{},'markers':{}}
    for k,(m,z,n)in D.items():
        if k=='GSE176077':
            t=m['!Sample_title'][0]; stem=lambda x:re.split(r'\s*\[',x)[0].strip()
            c=Counter(stem(x)for x in t);a=[x for x in t if 'Microbial reads'not in x];b=[x for x in t if 'Microbial reads'in x]
            ans['series_sizes'][k]={'records':n,'distinct_subject_title_keys':len(c),'all_keys_two_records':all(v==2 for v in c.values()),
              'patient_healthy_subjects':[sum(x.startswith('Patient Sample')for x in c),sum(x.startswith('Healthy cohort')for x in c)],
              'exact_title_key_intersection_between_human_and_microbial_part':len(set(map(stem,a))&set(map(stem,b))),'matrix_expression_rows':len(z)}
            continue
        y=flags(k,m);keys=g['target_markers'][k]
        tissue=cv(m,'!Sample_characteristics_ch1',{'GSE69002':'biomaterial','GSE113956':'tissue','GSE124566':'tissue'}[k])
        ss={'case_control_counts':[sum(y),len(y)-sum(y)],'expression_feature_rows':len(z),'material_labels_counts':dict(sorted(Counter(tissue).items()))}
        if k=='GSE124566':
            co=Counter(cv(m,'!Sample_characteristics_ch1','patient id'));ss['paired_source_people']=len(co);ss['complete_doublets']=sum(v==2 for v in co.values())
            vector=z['hsa-miR-548c-3p']; same={j for j,v in z.items()if v==vector}
            xx=[float(x)for x in vector]; mins=[min(val(q[i])for q in z.values()if math.isfinite(val(q[i])))for i in range(n)]
            ss['miR548c_exact_profile_other_rows']=len(same)-1
            ss['miR548c_profile_same_as_named_blank']=z.get('Blank')==vector
            ss['miR548c_profile_equal_to_column_global_minimum']=sum(u==v for u,v in zip(xx,mins))
            ss['miR548c_profile_same_as_675_and_626']=all(j in same for j in ('hsa-miR-675-5p','hsa-miR-626'))
            pairs=[(sum(x<=v and f for x,f in zip(xx,y)),sum(x>v and not f for x,f in zip(xx,y)))for v in set(xx)]
            ss['miR548c_raw_cut_with_8_of_10_and_6_of_10']=any(p==(8,6)for p in pairs)
        ans['series_sizes'][k]=ss; ans['markers'][k]={}
        for h in keys:
            ids=[h]if k=='GSE124566' else [a['ID']for a in P['GPL18044'if k=='GSE69002'else 'GPL18058']if a['miRNA_ID'if k=='GSE69002'else 'Human_miRNA']==h]
            ans['markers'][k][h]=measurement(z,y,ids)
    m,z,_=D['GSE113956']; ans['zhao_table1_2_against_serum']=cross_zhao(z,P['GPL18058'],g['zhao_printed_log2fc'],flags('GSE113956',m))
    return ans

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--source-dir',type=Path);ap.add_argument('--checks',default='gu,zhang,geo'); a=ap.parse_args()
    d=json.loads((HERE/'aggregate-inputs.json').read_text())
    g=d['gu'];n=sum(g['table3_cases_low_other']); rates=g['cut_se_sp_percent']
    solutions=[[p,n-p,t,s]for p in range(1,n)for t in range(p+1)if fmt(t,p,rates[0])
                     for s in range(n-p+1)if fmt(s,n-p,rates[1])]
    zr=d['zhang']; Z=[]
    for item,(se,sp)in zip(zr['table3'], [r['se_sp_percent']for r in zr['table3']]):
        c,k=zr['case_control_n'];t=[v for v in range(c+1)if fmt(v,c,se)];s=[v for v in range(k+1)if fmt(v,k,sp)]
        assert len(t)==len(s)==1
        Z.append([t[0],s[0],c,k])
    images=d['image_measurements'];   p=(a.source_dir is not None)
    if p and 'gu' in a.checks.split(','):check_gu_pdf(source(a.source_dir,'gu.pdf',g['pdf_sha256']),g['roc'])
    if p and 'zhang' in a.checks.split(','):
        z=probes_z(rgb(source(a.source_dir,'f2.jpg',zr['f2_sha256'])),zr['axes_roc'],Z)
        assert z==images['zhang_f2']
        for k,v in zr['km'].items():check_km_figure(source(a.source_dir,k+'.jpg',v['sha256']),v)
    G=d['geo_aggregate_from_originals']
    if p and 'geo' in a.checks.split(','): assert geo(a.source_dir,d['geo_sources'])==G
    out={'gu':{'n64_integer_solutions':[dict(zip(('case_n','control_n','TP','TN'),v))for v in solutions],
            'possible_matching_numerators_with_table3_denominators':[[k for k in range(x+1)if fmt(k,x,q)] for x,q in zip(g['table3_cases_low_other'],rates)],
            'roc':{k:{**auc_counts(v['fpr_tpr_counts']),**fit_grids(v['observed_nodes_px'],v['axes'],n)}for k,v in g['roc'].items()}},
          'zhang':{'table3_points_TP_TN_case_n_control_n':Z,'figure2':images['zhang_f2'],
           'km':{k:logrank(*v['n_high_low'],v['deaths_high'],v['deaths_low']) for k,v in zr['km'].items()}},
         'geo':G}
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))

if __name__=='__main__': main()
