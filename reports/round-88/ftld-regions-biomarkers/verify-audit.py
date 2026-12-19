#!/usr/bin/env python3
"""Only aggregates of public matrices and publication graphics are emitted."""
import argparse
import collections as co
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess

import fitz
import numpy as np
from lxml import etree, html
from scipy.stats import f_oneway, kruskal, pearsonr, spearmanr, t, tukey_hsd

H=Path(__file__).resolve().parent
G1=('Control','Sporadic','Progranulin')
WANTED_CAO={'PYGM','PYGB','PYGL','GYS1'}
WANTED_HOU={'SNAP25','SYT1','SLC12A5','GRIN2A','GAD1','GABRG2','GABRD','PVALB','GABRB2','FN1'}

def file_for(path,row,offline):
    f=path/row['file']
    if not f.is_file():
        if offline: raise FileNotFoundError(f)
        subprocess.run(['curl','-fLsS','--retry','2','--max-time','120',row['url'],'-o',str(f)+'.part'],check=True)
        Path(str(f)+'.part').replace(f)
    if not row.get('dynamic') and hashlib.file_digest(f.open('rb'),'sha256').hexdigest()!=row['sha256']:
        raise ValueError('source mismatch: '+str(f.name))
    return f

def exp_num(s):
    try: return float(s.strip('"'))
    except ValueError: return np.nan

def geo(path, keys, probes=()):
    m={}; D={}
    with gzip.open(path,'rt') as r:
        for line in r:
            if line.startswith('!series_matrix_table_begin'):break
            if not line.startswith(('!Sample_title','!Sample_characteristics_ch1','!Sample_source_name_ch1',
                                    '!Sample_geo_accession','!Series_title')):
                continue
            k,*v=next(csv.reader([line],delimiter=chr(9)))
            if k in keys:m[k]=v
            if k.endswith('_ch1'):
                for i,sample in enumerate(v):
                    q,p,value=sample.partition(': ')
                    if p and q.lower() in keys:
                        m.setdefault(q.lower(),[None]*len(v))[i]=value
        header=next(csv.reader([next(r)],delimiter=chr(9)))
        if probes:
            for line in r:
                if line.startswith('!'):break
                a,_,values=line.rstrip(chr(10)).partition(chr(9)); name=a.strip('"')
                if name in probes:
                    D[name]=np.array([exp_num(v) for v in values.split(chr(9))])
                    assert len(D[name])==len(header)-1
    return m,D

def annotate(f, gene_col, wanted):
    out=co.defaultdict(list)
    with gzip.open(f,'rt',errors='strict') as g:
        for line in g:
            if '_table_begin' in line and line.startswith('!'):
                names=next(g).rstrip(chr(10)).split(chr(9));break
        i=names.index(gene_col)
        j=names.index('ID')
        for line in g:
            if '_table_end' in line and line.startswith('!'):break
            v=line.rstrip(chr(10)).split(chr(9))
            if len(v)>i and v[i] in wanted:out[v[i]].append(v[j])
    return dict(out)

def norm(s): return ' '.join(s.split())

def group_out(X):
    n=[len(v) for v in X]
    k=tukey_hsd(*X)
    return {'n':n,'means':[float(np.mean(v)) for v in X],
            'SEM':[float(np.std(v,ddof=1)/np.sqrt(len(v))) for v in X],
            'anova_p':float(f_oneway(*X).pvalue),
            'differences_vs_control':[float(np.mean(v)-np.mean(X[0])) for v in X[1:]],
            'tukey_vs_control':[float(k.pvalue[0,i]) for i in (1,2)]}

def crop_pixel(p):
    doc=fitz.open(p); pg=doc[6]
    im=pg.get_images()
    assert len(im)==1
    pix=fitz.Pixmap(doc,im[0][0]); assert (pix.width,pix.height,pix.n)==(1992,2092,3)
    a=np.frombuffer(pix.samples,dtype=np.uint8).reshape(pix.height,pix.width,3)
    assert a[1477+89,1450+220].max()<30 and a[1477+378,1450+220].max()<30
    # Axis tick baselines and the midpoint of printed bar top strokes.
    ref_y=[378,320,262,204.5,146.5,89]
    line=np.polyfit(ref_y,[5,6,7,8,9,10],1)
    cut=a[1477:2092,1450:1980].astype(float)
    # Fixed graphical reading windows, oriented to the printed bar strokes.
    ys=[]; caps=[]
    for xa,xb,ya,yb,cya,cyb in ((250,284,272,277,259,265),
                                    (306,344,208,213,197,206),
                                    (365,401,216,221,203,210)):
        j=cut[ya:yb,xa:xb].mean(axis=(1,2)); ys.append(ya+int(np.argmin(j)))
        j=cut[cya:cyb,xa+5:xb-5].mean(axis=(1,2)); caps.append(cya+int(np.argmin(j)))
    agg=np.polyval(line,ys)
    return {'embedded_xy_size':[1992,2092],'human_panel_xyxy':[1450,1477,1980,2092],
            'relative_tick_rows':ref_y,'relative_bar_stroke_rows':ys,
            'relative_upper_error_rows_descriptive':caps,
            'bar_y_units_approx':agg.tolist(),
            'relative_error_segments_in_axis_units':(np.polyval(line,caps)-agg).tolist()}

def cao(a,b,c,supp):
    sy=annotate(b,'Gene symbol',WANTED_CAO)
    assert all(len(sy[z])==1 for z in WANTED_CAO)
    m,D=geo(a,{'!Sample_title'},set(sum(sy.values(),[])))
    st=norm(''.join(etree.parse(str(c)).getroot().itertext()))
    assert 'n = 15' in st and 'n = 24' in st and 'n = 17' in st
    src=norm(' '.join(pg.get_text() for pg in fitz.open(supp) if pg.number in (2,3)))
    assert 'GSE13162 dataset' in src and 'Tukey' in src
    p=[]
    for x in m['!Sample_title']:
        match=re.fullmatch(r'([NPS][0-9]+)([ABC]) (.+)',x)
        d,r,tail=match.groups(); label={'N':'Control','S':'Sporadic','P':'Progranulin'}[d[0]]
        region={'A':'frontal','B':'cerebellum','C':'hippocampus'}[r]
        assert tail.lower().replace('cerebelum','cerebellum').endswith(region)
        p.append((label,region,d))
    membership={g:{r:sum(1 for name,loc,d in p if name==g and loc==r) for r in ('frontal','cerebellum','hippocampus')}
                for g in G1}
    allnames=co.Counter(h for g,r,h in p)
    n_donor=[len({h for g,r,h in p if g==label}) for label in G1]
    assert n_donor==[11,10,6] and len(p)==56
    findings={}
    for name in sorted(WANTED_CAO):
        probe=sy[name][0]; exp=D[probe]
        obj={}
        for reg in ('original_all_56','frontal','cerebellum','hippocampus','mean_by_27_donors'):
            groups=[]
            for g in G1:
                if reg=='mean_by_27_donors':
                    by=co.defaultdict(list)
                    for i,(l,r,k) in enumerate(p):
                        if l==g:by[k].append(exp[i])
                    X=[float(np.mean(v)) for v in by.values()]
                else:
                    X=[exp[i] for i,(l,r,k) in enumerate(p) if l==g and (reg=='original_all_56' or reg==r)]
                groups.append(X)
            obj[reg]=group_out(groups)
        findings[name]={'GPL571_probe':probe,'comparisons':obj}
    return {'group_order':list(G1),'region_matrix':membership,'n_donors':n_donor,'n_arrays':len(p),
            'donors_by_number_of_regions':dict(co.Counter(allnames.values())),
            'findings':findings}

def raw_p(n,r):
    return float(2*t.sf(abs(r)*np.sqrt((n-2)/(1-r*r)),n-2))

def hou(gse,platform,record):
    h=norm(' '.join(html.parse(str(record)).getroot().itertext()))
    assert re.search(r'0\.354\D+0\.283\D+0\.310',h)
    genes=annotate(platform,'GeneSymbol',WANTED_HOU)
    m,D=geo(gse,{'braak stage','amyloid-beta 42 levels'},set(sum(genes.values(),[])))
    y=np.array([exp_num(x) for x in m['amyloid-beta 42 levels']])
    b=np.array([int(x) for x in m['braak stage']])
    assert len(y)==60 and np.isfinite(y).sum()==55 and min(y[np.isfinite(y)])>0
    res={}
    for name in sorted(genes):
        pr=[q for q in genes[name] if q in D]
        assert len(pr)==1
        x=D[pr[0]]; mask=np.isfinite(y)&np.isfinite(x)
        stage={}
        for mod,z in [('archived',x),('log2_archived',np.log2(x))]:
            stage[mod]={'anova_p':float(f_oneway(*(z[b==i] for i in range(7))).pvalue),
                        'group_means':[float(np.mean(z[b==i])) for i in range(7)]}
        stage['kruskal_p']=float(kruskal(*(x[b==i] for i in range(7))).pvalue)
        proc={}
        for x_nm,u in [('archived',x),('log2',np.log2(x))]:
            for y_nm,v in [('archived',y),('log2',np.log2(y))]:
                rr=pearsonr(u[mask],v[mask])
                proc[x_nm+' expression + '+y_nm+' amyloid']=[float(rr.statistic),float(rr.pvalue)]
        sr=spearmanr(x[mask],y[mask]); proc['spearman_raw']=[float(sr.statistic),float(sr.pvalue)]
        sub={}
        for lower in (1,3,4):
            idx=mask&(b>=lower)
            r=pearsonr(x[idx],y[idx])
            sub[str(lower)]={'n':int(idx.sum()),'r':float(r.statistic),'p':float(r.pvalue)}
        # Strip seven-stage mean for each variable, then account for covariate df in partial Pearson.
        e,f=np.log2(x[mask]),np.log2(y[mask])
        for z in (e,f):
            for phase in range(7):
                show=b[mask]==phase
                z[show]-=np.mean(z[show])
        rr=float(pearsonr(e,f).statistic)
        res[name]={'archive_probe':pr[0],'stage_tests':stage,'corr_Pearson_four_variants_and_Spearman':proc,
                   'cases_with_stage_at_or_above':sub,
                   'partial_log2_pearson_controlling_categorical_Braak':{'r':rr,'p':raw_p(int(mask.sum())-6,rr)}}
    ps={'SNAP25':-.354,'SYT1':-.283,'SLC12A5':-.310}
    for g,n in ps.items():
        res[g]['published_r']=n
        allp=[round(v[0],3) for z,v in res[g]['corr_Pearson_four_variants_and_Spearman'].items() if z!='spearman_raw']
        assert n not in allp
    return {'n_total':len(y),'n_Braak_all':dict(co.Counter(int(i) for i in b)),
            'n_with_biochemical_observation':int(np.isfinite(y).sum()),
            'n_by_Braak_among_amyloid_observed':dict(co.Counter(int(i) for i in b[np.isfinite(y)])),
            'gene_tests':res}

GEO_CLR={(1.,.514,1.):'GSE131617',(1.,.573,.537):'GSE44580',(.510,.718,1.):'GSE5281',(0.,.839,.361):'GSE84422'}
TYPE_CLR={(.827,.729,0.):'AD',(0.,.855,.878):'Ctrl'}

def jin_fig(pdf,jats,liver,alt,alt2):
    p=fitz.open(pdf); assert len(p)==1
    page=p[0]
    plot=page.read_contents().decode('latin1')
    from_legend={r[4] for r in page.get_text('words') if r[4].startswith('GSE')}
    assert from_legend==set(GEO_CLR.values())
    bands={}
    heat=co.Counter()
    for line in plot.splitlines():
        a=line.split()
        if len(a)==4 and a[-1]=='scn':
            rgb=tuple(map(float,a[:3]))
        if len(a)!=6 or a[-2:]!=['re','f']:continue
        x,y,w,h=map(float,a[:4])
        if not (54<x<368 and .9<w<2):continue
        if h==10. and y in (692.,704.): bands.setdefault(y,{})[x]=rgb
        if .9<h<1.2 and y<690:heat[y]+=1
    se,di=bands[692.],bands[704.]
    assert se.keys()==di.keys() and len(se)==213
    vals={g:{label:0 for label in TYPE_CLR.values()} for g in GEO_CLR.values()}
    for x in se: vals[GEO_CLR[se[x]]][TYPE_CLR[di[x]]]+=1
    tt={k:sum(v[k] for v in vals.values()) for k in TYPE_CLR.values()}
    assert tt=={'AD':86,'Ctrl':127} and vals['GSE44580']=={'AD':20,'Ctrl':49}
    h=norm(''.join(etree.parse(str(jats)).getroot().itertext()))
    assert '87 AD patients and 125 control subjects' in h and 'GSE48350' in h and 'GSE44768' in h and 'GSE44770' in h
    l,_=geo(liver,{'!Series_title','!Sample_title'})
    assert len(l['!Sample_title'])==8 and 'hepatocytes' in l['!Series_title'][0]
    b,_=geo(alt,{'!Sample_title','brain region'})
    src_type={'AD':0,'Ctrl':0}
    for t,r in zip(b['!Sample_title'],b['brain region']):
        if 'frontal' not in r.lower():continue
        src_type['AD' if re.search(r'(?:^|_)AD(?:_|$)',t) else 'Ctrl']+=1
    assert src_type=={'AD':21,'Ctrl':48}
    q,_=geo(alt2,{'!Sample_source_name_ch1','disease state'})
    src_type2={'AD':0,'Ctrl':0}
    for a,b in zip(q['!Sample_source_name_ch1'],q['disease state']):
        if 'superior frontal' not in a.lower():continue
        src_type2['AD' if 'alzheimer' in b.lower() else 'Ctrl']+=1
    assert src_type2=={'AD':23,'Ctrl':11}
    return {'plotted_column_count':len(se),'expression_cells_n_per_row_distribution':dict(co.Counter(heat.values())),
            'two_color_band_pdf_y':[692,704],'disease_column_totals':tt,'cohort_and_disease':vals,
            'official_GSE44580_n':8,'official_GSE44580_material':l['!Series_title'][0],
            'printed_methods_disease_counts':{'AD':87,'Ctrl':125},
            'official_GSE48350_frontal_disease_counts':src_type, 'official_GSE5281_superior_frontal_disease_counts':src_type2}

def regional(qq):
    groups={}
    for n,f in qq.items():
        m,_=geo(f,{'!Sample_title','!Sample_geo_accession'})
        title=m['!Sample_title']; suf={'GSE44768':'CR','GSE44770':'PFC','GSE44771':'VC'}[n]
        ids=[]
        for x in title:
            r=re.fullmatch(r'([0-9]+)_'+suf,x); ids.append(r.group(1))
        assert len(set(ids))==len(ids)==230
        groups[n]=(set(ids),set(m['!Sample_geo_accession']))
    pairs={}
    for a in groups:
        for b in groups:
            if a>=b:continue
            pairs[a+' + '+b]={'same_public_numeric_donor_index':len(groups[a][0]&groups[b][0]),
                               'same_GSM':len(groups[a][1]&groups[b][1])}
    assert all(v['same_public_numeric_donor_index']==230 and v['same_GSM']==0 for v in pairs.values())
    return {'parent_series':'GSE44772','each_region_items':230,'comparisons':pairs,
            'cohort_slots_remaining_in_PFC_after_exclusion_of_all_candidate_filter_donors_in_CR':0}

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path,default=H/'.inputs')
    p.add_argument('--offline',action='store_true')
    a=p.parse_args(); 
    if not a.offline:a.cache.mkdir(parents=True,exist_ok=True)
    ss=json.loads((H/'source-links.json').read_text())
    I={row['file']:file_for(a.cache,row,a.offline) for row in ss}
    x=cao(I['GSE13162.gz'],I['GPL571.annot.gz'],I['Cao.xml'],I['Cao-S2.pdf'])
    q=crop_pixel(I['Cao.pdf'])
    y=x['findings']['PYGM']['comparisons']['original_all_56']['means']
    delta=max(abs(u-v) for u,v in zip(y,q['bar_y_units_approx']))
    assert delta<.04
    q['max_absolute_matrix_mean_delta']=delta
    a=hou(I['GSE106241.gz'],I['GPL24170.soft.gz'],I['Hou-abs.html'])
    out={'Cao_FTLD_U_molecular_comparisons':x,'Cao_Fig1H_pixel_coordinates':q,
         'Hou_Braak_and_amyloid':a,
         'Jin_Supplement_1_counts':jin_fig(I['Jin-S1.pdf'],I['Jin.xml'],I['GSE44580.gz'],I['GSE48350.gz'],I['GSE5281.gz']),
         'Jin_known_ancestor_new_model_stage_link':regional({f'GSE{g}':I[f'GSE{g}.gz'] for g in (44768,44770,44771)})}
    print(json.dumps(out,indent=2,sort_keys=True,allow_nan=False,ensure_ascii=False))

if __name__=='__main__':
    main()
