#!/usr/bin/env python3
"""Reconstruct source lineage, published panels and blood effect estimates. Output aggregates only."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import csv
import gzip
import json
import os
import re
import subprocess
from zipfile import ZipFile

import numpy as np
from scipy import optimize, special, stats
from PIL import Image, ImageOps

BASE=Path(__file__).resolve().parent

def get(p, u, offline=False):
    if not p.exists():
        if offline:
            raise FileNotFoundError(p)
        p.parent.mkdir(parents=True,exist_ok=True)
        q=p.with_suffix(p.suffix+'.part')
        subprocess.run(['curl','-fLsS','--max-time','100','--retry','2',u,'-o',str(q)],check=True)
        q.replace(p)

def records(p, want=()):
    fields=defaultdict(list)
    values={}
    with gzip.open(p,'rt',newline='') as f:
        it=csv.reader(f,delimiter='\t')
        for z in it:
            if z and z[0]=='!series_matrix_table_begin':
                break
            if z and z[0].startswith('!Sample_'):
                fields[z[0][8:]].append(z[1:])
        if want:
            assert next(it)[1:]==fields['geo_accession'][0]
            for z in it:
                if z and z[0] in want:
                    values[z[0]]=np.asarray(z[1:],dtype=float)
            assert set(values)==set(want)
    return fields,values

def normalized_name(t):
    assert (m:=re.fullmatch(r'(HD|P|N)(\d+)(?: Codelink)?',t))
    return m[1],int(m[2])

def blood(c):
    out=[]
    keys=[]
    vals=[]
    compare=[]
    A=records(c/'GSE1751.matrix.gz',['208374_s_at'])
    B=records(c/'GSE1767.matrix.gz',['NM_006135.1_PROBE1'])
    for (d,v),pid in zip((A,B),('GPL96','GPL1449')):
        assert set(d['platform_id'][0])=={pid}
        k=[normalized_name(x) for x in d['title'][0]]
        assert len(k)==len(set(k))==31
        g=np.asarray([x[0] for x in k])
        x=np.log2(next(iter(v.values())))
        compare.append((d['geo_accession'][0],d['source_name_ch1'][0],d['molecule_ch1'][0]))
        keys.append(k); vals.append(x)
        stats_by={}
        for name in ('HD','P'):
            q,r=x[g==name],x[g=='N']
            stats_by[name]={'log2_difference':float(np.mean(q)-np.mean(r)),
                            'two_sided_Welch_p':float(stats.ttest_ind(q,r,equal_var=False).pvalue),
                            'group_sizes':[len(q),len(r)]}
        out.append({'platform':pid,'sample_count':len(k),'conditions':dict(Counter(g)),
                    'probe':next(iter(v)),'comparison_against_control':stats_by})
    assert keys[0]==keys[1] and not set(compare[0][0])&set(compare[1][0])
    assert compare[0][1:]==compare[1][1:]
    r_all=float(np.corrcoef(vals)[0,1])
    nmask=[i for i,k in enumerate(keys[0]) if k[0]=='N']
    p_mask=[i for i,k in enumerate(keys[0]) if k[0]=='P']
    return {'archive_platforms':out,'same_label_tissue_source_and_RNA':len(keys[0]),
            'CAPZA1_cross_platform_probe_signal_Pearson_on_log2_values':{
                'all_31':r_all,'controls_14':float(np.corrcoef([v[nmask] for v in vals])[0,1]),
                'presymptomatic_5':float(np.corrcoef([v[p_mask] for v in vals])[0,1])}}

def family(path):
    q={}
    out=[]
    stream=gzip.open(path,'rt') if path.suffix=='.gz' else open(path)
    with stream as f:
        for ln in f:
            ln=ln.strip()
            if ln.startswith('^SAMPLE = '):
                q={}; out.append(q)
            elif ln.startswith('!Sample_') and q is not None:
                a,b=ln.split(' = ',1)
                if a.endswith('characteristics_ch1'):
                    i,j=b.split(':',1)
                    q[i.strip().split(' [')[0]]=j.strip()
                else:
                    q[a[8:]]=b
    return out

def regress(y,x,k):
    x=np.asarray(x,dtype=float)
    b=np.linalg.lstsq(x,y,rcond=None)[0]
    e=y-x@b
    d=x.shape[0]-np.linalg.matrix_rank(x)
    v=np.sum(e*e,axis=0)/d
    t=np.linalg.inv(x.T@x)[k,k]**.5
    return b[k],v,d,t

def prior_variance(v,d):
    # Equal residual degrees of freedom; default, no trend or robust adjustment.
    # Ref.: limma 3.62.1 fitFDist, squeezeVar and eBayes (see sources.json).
    x=np.log(np.maximum(v,np.median(v)*1e-5))+np.log(d/2)-special.digamma(d/2)
    excess=np.var(x,ddof=1)-special.polygamma(1,d/2)
    if excess<=0:
        return np.full_like(v,v.mean()),float(len(v)*d)
    nu=2*optimize.brentq(lambda m:special.polygamma(1,m)-excess,1e-6,1e8)
    s0=np.exp(x.mean()-np.log(nu/2)+special.digamma(nu/2))
    return (d*v+nu*s0)/(d+nu),min(d+nu,len(v)*d)

def model(y,x,k,j=None):
    b,v,d,t=regress(y,x,k)
    if j is None:
        se=float(t*np.sqrt(v)); coeff=float(b)
        p=float(2*stats.t.sf(abs(coeff/se),d))
        return {'coef':coeff,'se':se,'df':int(d),'p':p}
    vv,nu=prior_variance(v,d)
    se=float(t*np.sqrt(vv[j])); coeff=float(b[j])
    p=float(2*stats.t.sf(abs(coeff/se),nu))
    lo,hi=(coeff+x*se for x in stats.t.ppf([.025,.975],nu))
    return {'coef':coeff,'ordinary_p':float(2*stats.t.sf(abs(coeff)/(t*np.sqrt(v[j])),d)),
            'moderated_p':p,'moderated_95_interval':[float(lo),float(hi)]}

def external(c):
    meta=family(c/'GSE51799_family.soft.gz')
    key={int(q['description'].split('.')[-1]):q for q in meta}
    assert len(key)==124
    counts=defaultdict(Counter)
    for n,q in key.items():
        q.update(age=float(q['age']),gender=float(q['gender']),motor=float(q['motor_score']),
                Hb=float(q['hb_percentage']),platform=int(q['platform_id']=='GPL11154'))
        q['group']='Control' if q['mutation_carrier_status']=='control' else ('PreHD' if q['motor']<=5 else 'Manifest')
        counts[q['instrument_model']].update([q['group']])
    assert sum(x['Control'] for x in counts.values())==33 and sum(x['PreHD'] for x in counts.values())==27
    eligible=sorted(n for n,q in key.items() if q['group'] in ('Control','PreHD'))
    cols=[key[n] for n in eligible]
    with gzip.open(c/'51799-norm.txt.gz','rt') as f:
        h=next(f).strip().split('\t')[1:]
        assert {int(n.split()[-1]) for n in h}==set(key)
        pick=[h.index('Sample '+str(n)) for n in eligible]
        rows=[]
        j=None
        for line in f:
            en,v=line.rstrip().split('\t',1)
            a=np.fromstring(v,sep='\t')
            assert len(a)==len(key)
            if en=='ENSG00000116489':
                assert j is None
                j=len(rows)
            rows.append(a[pick])
    y=np.array(rows).T
    assert y.shape==(60,16657) and j is not None
    def f(q,terms):
        g=int(q['group']=='PreHD')
        return [1,g]+[g*q['platform'] if t=='g*platform' else q[t] for t in terms]
    spec={'age_sex':['age','gender'],
          'age_sex_Hb':['age','gender','Hb'],
          'age_sex_platform':['age','gender','platform'],
          'age_sex_platform_Hb':['age','gender','platform','Hb'],
          'age_sex_platform_interaction':['age','gender','platform','g*platform'],
          'age_sex_platform_interaction_Hb':['age','gender','platform','g*platform','Hb']}
    results={}
    for tag,terms in spec.items():
        X=[f(q,terms) for q in cols]
        results[tag]=model(y,X,1,j)
        if 'g*platform' in terms:
            results[tag]['interaction']=model(y,X,2+terms.index('g*platform'),j)
    rr=results['age_sex']
    assert round(rr['coef'],3)==.297 and round(rr['moderated_p'],4)==.0377
    for platform in (0,1):
        take=[i for i,q in enumerate(cols) if q['platform']==platform]
        arr=[f(cols[i],['age','gender']) for i in take]
        name='GAIIx' if platform==0 else 'HiSeq2000'
        results[name+'_subset_ordinary']=model(y[take,j],arr,1)
        results[name+'_subset_ordinary']['PreHD_and_control_n']=[sum(a[1] for a in arr),sum(not a[1] for a in arr)]
    return {'registered_seq_groups_per_instrument':counts,'discovery_completed_total':len(key),
            'models_n':int(y.shape[0]),'fit_gene_count':y.shape[1],'models':results}

def track(c):
    afford=[]
    with gzip.open(c/'GPL570.annot.gz','rt') as f:
        for ln in f:
            q=ln.split('\t')
            if len(q)>3 and q[2]=='CAPZA1':
                afford.append(q[0])
    assert afford==['208374_s_at','241275_at']
    h,v=records(c/'GSE135589.matrix.gz',afford)
    a={k[0].split(':',1)[0].lower():np.array([t.split(':',1)[1].strip() for t in k])
       for k in h['characteristics_ch1']}
    yy,stage=a['year'],a['disease stage']
    age=a['age at year 1'].astype(float)
    sex=a['sex']=='Female'
    loc=a['location']=='london'
    ctl=stage=='Control'
    p=np.char.startswith(stage,'preHD')
    both=defaultdict(dict)
    for yr in ('1','3'):
        mask=(p|ctl)&(yy==yr)
        X=np.column_stack((np.ones(sum(mask)),p[mask],age[mask],sex[mask],loc[mask]))
        for probe,x in list(v.items())+[('two_probe_mean',np.mean(list(v.values()),axis=0))]:
            both[yr][probe]=model(x[mask],X,1)
        both[yr]['PreHD_and_control_n']=[int(sum(p&mask)),int(sum(ctl&mask))]
    return {'time_specific_Capza1':both, 'records_by_year':dict(Counter(yy))}

def brain(c):
    bags=[]
    for n in ('96','97'):
        f,_=records(c/f'GSE3790-GPL{n}.matrix.gz')
        key={}
        for title,reg,ch in zip(f['title'][0],f['source_name_ch1'][0],f['characteristics_ch1'][0],strict=True):
            k=title.rsplit(' ',1)[0]
            phenotype='Control' if 'control' in ch.lower() else 'HD' if ' hd ' in ch.lower() else ''
            assert phenotype and k not in key
            key[k]=(reg,phenotype,ch.split('Genotype',1)[1])
        bags.append(key)
    a,b=bags; same=set(a)&set(b)
    assert len(a)==len(same)==201 and len(b)==203 and all(a[i]==b[i] for i in same)
    hd,_=records(c/'GSE26927.matrix.gz')
    # By the Downstream paper's disease tissue only: HD case or its own anatomical controls.
    hd_n=Counter()
    for title,reg in zip(hd['title'][0],hd['source_name_ch1'][0],strict=True):
        if 'caudate' in reg.lower() and '_HD_' in title:
            hd_n.update(['Control' if '_Control_' in title else 'HD'])
    assert hd_n=={'Control':10,'HD':10}
    cnt=[Counter(d[1] for d in z.values()) for z in bags]
    total=cnt[0]+cnt[1]+hd_n
    assert total=={'HD':238,'Control':186}
    ext=Counter(re.findall(r"(?m)^!Sample_characteristics_ch2 = disease status: ([^\n]+)$",
                         (c/'GSE33000-metadata.soft').read_text()))
    assert ext=={"Alzheimer's disease":310,"Huntington's disease":157,"non-demented":157}
    return {'same_tissue_across_platforms':len(same),
            'distinct_public_tissue_keys':len(set(a)|set(b)),'two_platform_counts':cnt,
            'GSE26927_HD_tissue_selected_counts':hd_n,'pooled_archived_records':total,
            'pooled_archived_record_total':sum(total.values()),
            'dash_pdf_section3_3_printed':[426,238,186,339,87],
            'dash_supplement_figure_S2':dash_s2(c),
            'dash_GSE33000_source_diagnosis_counts':ext,
            'dash_GSE33000_excluding_AD_public_total':ext["Huntington's disease"]+ext["non-demented"]}

def dash_s2(c):
    with TemporaryDirectory() as d:
        d=Path(d)
        with ZipFile(c/'dash-supp.zip') as z:
            p=d/'dash-supp.pdf'
            p.write_bytes(z.read('applsci-3677276-supplementary.pdf'))
        stem=d/'page3'
        subprocess.run(['pdfimages','-f','3','-l','3','-j',str(p),str(stem)],check=True)
        original=d/'page3-000.jpg'
        hh=sha256(original.read_bytes()).hexdigest()
        im=np.asarray(Image.open(original).convert('RGB'))
    assert im.shape==(1103,857,3)
    # Plot zero and 200 grid positions visually align with the horizontal axis.
    pix=np.where(np.max(im[:,799],axis=1)<70)[0]
    top=int(pix[abs(pix-50).argmin()]); bottom=int(pix[abs(pix-825).argmin()])
    xs=[309,433,615,736]
    y=[]
    for col,is_blue in zip(xs,[False,True,False,True],strict=True):
        r,g,b=im[:,:,0].astype('int16'),im[:,:,1].astype('int16'),im[:,:,2].astype('int16')
        ink=(b[:,col]-r[:,col]>80)&(g[:,col]>85) if is_blue else ((r[:,col]-b[:,col]>120)&(r[:,col]>190))
        y.append(int(np.flatnonzero(ink & (np.arange(len(ink))<bottom))[0]))
    estimates=[200*(bottom-n)/(bottom-top) for n in y]
    counts=list(map(round,estimates))
    assert counts==[190,149,48,37]
    return {'native_jpeg_sha256':hh,'native_wh':[857,1103],'y_axis_at_0_and_200':[bottom,top],
            'bar_sequence':['train_HD','train_Control','test_HD','test_Control'],
            'x_and_top_y':list(zip(xs,y,strict=True)),'raw_count_estimation_from_pixels':estimates,
            'nearest_integer_counts':counts,'sum_train_and_test':[sum(counts[:2]),sum(counts[2:])]}

def figure(c):
    slices={'A':(40,0,510,43),'E':(42,449,505,495),
          'Jleft_label':(1060,974,1475,1015),'Jright_label':(1590,974,1953,1015),
          'Jleft_n':(1200,1155,1260,1200),'Jright_n':(1728,1155,1784,1203),
          'O':(510,2290,752,2340),'K':(533,1565,653,1635)}
    o={}
    with TemporaryDirectory() as d:
        pic=Path(d)/'fig'
        subprocess.run(['pdfimages','-f','5','-l','5','-j',str(c/'mao.pdf'),str(pic)],check=True)
        paths=sorted(Path(d).glob('fig-*.jpg'))
        assert len(paths)==3
        hh={sha256(f.read_bytes()).hexdigest() for f in paths}
        assert hh=={'a04110d8d2fa4c653ec16b601ebc927c4012498d413aacf98c4c7624543647cf'}
        img=Image.open(paths[0])
        assert img.size==(2031,2821)
        for k,box in slices.items():
            q=ImageOps.autocontrast(ImageOps.grayscale(img.crop(box)))
            q=q.resize((q.width*4,q.height*4))
            io=BytesIO(); q.save(io,format='PNG')
            o[k]=subprocess.run(['tesseract','stdin','stdout','--psm','6'],
                    input=io.getvalue(),stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,check=True,
                    env=dict(os.environ,OMP_THREAD_LIMIT='1')).stdout.decode().strip()
    assert re.search(r'GSE1751: HD vs N\s+Upregulated: 229 Downregulated: 18',o['A'])
    assert re.search(r'GSE1767: HD vs N\s+Upregulated: 90 Downregulated: 41',o['E'])
    assert o['Jleft_label']=='GSE1751-Downregulated' and o['Jleft_n']=='41'
    assert o['Jright_label']=='GSE1767-Downregulated' and o['Jright_n']=='18'
    assert '0.0377' in o['O'] and '0.297' in o['O'] and 'CAPZA1' in o['K']
    mao=' '.join(subprocess.check_output(['pdftotext','-layout',str(c/'mao.pdf'),'-'],text=True).split())
    assert '两个独立队列（GSE1751、' in mao and '两个独立人群数据集中' in mao
    dash=' '.join(subprocess.check_output(['pdftotext','-layout',str(c/'dash-mdpi.pdf'),'-'],text=True).split())
    assert 'total of 426 samples, containing 238 normal and 186 HD' in dash
    return {'native_image_wh':[2031,2821],'published_figure_panels':o,'native_OCR_xyxy':slices}

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path,default=Path('cache'))
    p.add_argument('--out',type=Path,default=Path('results.json'))
    p.add_argument('--offline',action='store_true')
    a=p.parse_args()
    sources=json.loads((BASE/'sources.json').read_text())['files']
    def verify(z):
        n,w=z
        q=a.cache/n; get(q,w['url'],a.offline)
        with q.open('rb') as f: h=sha256(f.read()).hexdigest()
        assert h==w['sha256'],n+' file changed'
    with ThreadPoolExecutor(8) as t:list(t.map(verify,sources.items()))
    output={'mao_figure':figure(a.cache),'blood_repeated_measures':blood(a.cache),
            'GSE51799_independent_RNA_seq':external(a.cache),
            'TRACK_HD_check':track(a.cache),'brain_comparator':brain(a.cache)}
    a.out.write_text(json.dumps(output,ensure_ascii=False,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':
    main()
