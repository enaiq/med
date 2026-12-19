#!/usr/bin/env python3
"""Reproduce aggregate provenance and public-result checks. Never emits patient rows."""
import argparse, itertools, json, math, re, subprocess, warnings
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
from lxml import etree, html
from openpyxl import load_workbook
import numpy as np
from scipy import stats

MANIFEST = Path(__file__).with_name('sources.json')
def clean(s): return str(s).strip().replace('\u00a0',' ')
def plain(n): return ' '.join(' '.join(n.itertext()).split())
def roundp(x): return float(f'{float(x):.11g}')
def rows(f,s): return list(load_workbook(f,data_only=True,read_only=True)[s].values)
def info_group(rr):
    data=defaultdict(list); g='unassigned'
    for row in rr[2:]:
        if row[0]: g=clean(row[0])
        if isinstance(row[1],int): data[g].append(row)
    return data
def summarize(rows_dict, dims):
    return {g:{'n':len(v),**{key:dict(Counter(clean(r[j]) for r in v)) for key,j in dims.items()}} for g,v in rows_dict.items()}
def median_ratios(p,q):
    return roundp(np.exp(np.median(np.log(np.asarray(p)/np.asarray(q)))))
def bh(p):
    o=np.argsort(p); x=p[o]; v=np.empty(len(x))
    v[o]=np.clip(np.minimum.accumulate((x*len(x)/np.arange(1,len(x)+1))[::-1])[::-1],0,1)
    return v
def proteomics(c):
    e=etree.parse(str(c/'PMC9198347.1.xml')); body=plain(e.xpath('//body')[0])
    assert '754 differentially expressed proteins' in body and 'PXD022798' in plain(e.getroot())
    s1=rows(c/'CAC2-42-558-s004.xlsx','Table S1')
    s2=rows(c/'CAC2-42-558-s004.xlsx','Table S2')
    s3=rows(c/'CAC2-42-558-s004.xlsx','Table S3')
    tt=rows(c/'CAC2-42-558-s004.xlsx','Table S4')
    i1=rows(c/'ip-samples.xlsx','Supplementary Table 1-1')
    i2=rows(c/'ip-samples.xlsx','Supplementary Table 1-2')
    i3=rows(c/'ip-samples.xlsx','Supplementary Table 1-3')
    mf=summarize(info_group(s1),{'sex':2,'stage':6,'classification':5})
    healthy=summarize(info_group(s2),{'sex':2,'operation':5,'site':6})
    inflammation=summarize(info_group(s3),{'diagnosis':5})
    ipmf=summarize(info_group(i1),{'sex':2,'stage':6,'classification':5})
    iph=summarize(info_group(i2),{'sex':2,'operation':5,'site':6})
    ipb=summarize(info_group(i3),{'diagnosis':5})
    assert healthy==iph
    pg='For proteomics experiments'
    pp=info_group(s1)[pg]; rawpp=info_group(i1)[pg]
    joint_keys=(1,2,3,6,13,14,15,16,17,19)
    uk=lambda r:(clean(r[6]),clean(r[1]))
    gtext=lambda r,k:clean(r[k])
    pub_by_key={uk(x):x for x in pp}; archive_by_key={uk(x):x for x in rawpp}
    assert len(pub_by_key)==len(archive_by_key)==14 and set(pub_by_key)==set(archive_by_key)
    field_concordance={str(j):sum(gtext(pub_by_key[k],j)==gtext(archive_by_key[k],j) for k in pub_by_key) for j in joint_keys}
    klass_change=Counter((gtext(archive_by_key[k],5),gtext(pub_by_key[k],5),gtext(archive_by_key[k],6)) for k in pub_by_key if gtext(pub_by_key[k],5)!=gtext(archive_by_key[k],5))
    assert field_concordance['6']==14 and sorted(k[0] for k in klass_change)==['GMF','SS']
    sx=list(info_group(s2).values())[1]
    assert len(sx)==9 and sum(clean(r[2])=='female' and clean(r[6])=='prepuce' for r in sx)==4
    with ZipFile(c/'CAC2-42-558-s003.docx') as z:
        doc=etree.fromstring(z.read('word/document.xml'))
    text=' '.join(''.join(n.xpath('.//*[local-name()="t"]/text()')) for n in doc.xpath('//*[local-name()="p"]'))
    tags=['foreskin tissues from the healthy controls were obtained through circumcision','simultaneously identified in all samples','Benjamini-Hochberg','4456 proteins','3827, 3693, and 4380 proteins']
    assert all(t in text for t in tags)
    meta=etree.parse(str(c/'px.xml'))
    file_names=meta.xpath('//*[local-name()="DatasetFile"]/@name')
    g=Counter()
    for fname in file_names:
        if re.search(r'-DIA\.raw$',fname,re.I):
            g[re.sub(r'-Sample\d+-DIA\.raw$','',fname,flags=re.I)]+=1
        elif re.match(r'DDA_PF_\d+\.raw$',fname,re.I): g['DDA_PF']+=1
    assert sum(g[k] for k in g if k!='DDA_PF')==31 and g['DDA_PF']==10
    r=rows(c/'ip-proteins.xlsx','Supplementary Table S2')
    assert r[1][1].startswith('Healthy') and r[1][12].startswith('Early-stage') and r[1][16].startswith('MF advanced') and r[1][26].startswith('Inflammation')
    ids=[x[0] for x in r[3:] if x[0]]
    tab={x[1]:(x[6],x[7],x[8]) for x in tt[4:] if isinstance(x[6],(float,int)) and isinstance(x[7],(float,int))}
    assert len(ids)==len(set(ids)) and len(tab)==764 and len(tt)==768 and set(tab)<=set(ids)
    a=np.array([x[1:32] for x in r[3:] if x[0]],dtype=float); fin=np.isfinite(a)
    assert np.min(a[fin])>0
    valid=fin[:,:25].all(1)
    hit=[fin[:,l:h].any(1) for l,h in ((0,11),(11,15),(15,25),(25,31))]
    idsN=np.array(ids,dtype=object); cut=((0,11),(11,15),(15,25),(25,31))
    assert [int(x.sum()) for x in hit]==[3827,3693,4380,4046] and int(valid.sum())==1439
    variants={}
    for name,sub,gs,log in (
         ('specified_log2_three_complete',valid,(0,1,2),True),
         ('linear_three_complete',valid,(0,1,2),False),
         ('log2_four_complete',fin.all(1),(0,1,2,3),True),
         ('log2_present_per_group_three',hit[0]&hit[1]&hit[2],(0,1,2),True)):
        mat=np.log2(a[sub]) if log else a[sub]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            p=stats.f_oneway(*[mat[:,cut[j][0]:cut[j][1]] for j in gs],axis=1,nan_policy='omit').pvalue
        avail=np.isfinite(p)
        pp=p[avail]; qq=bh(pp); kk=idsN[sub][avail]; detected=set(kk[qq<.05]); lookup=dict(zip(kk,zip(pp,qq)))
        shared=sorted(set(tab)&set(lookup)); seen=np.asarray([(*lookup[k],*tab[k][:2]) for k in shared])
        variants[name]=dict(eligible_rows=int(sub.sum()),tested=int(avail.sum()),passing=int((qq<.05).sum()),also_in_published_S4=len(detected&set(tab)),
          comparison_n=len(shared),median_p_ratio=median_ratios(seen[:,0],seen[:,2]),median_q_ratio=median_ratios(seen[:,1],seen[:,3]),
          max_abs_p_difference=roundp(np.max(np.abs(seen[:,0]-seen[:,2]))),
          max_abs_q_difference=roundp(np.max(np.abs(seen[:,1]-seen[:,3]))))
    assert variants['specified_log2_three_complete']['also_in_published_S4']==764
    # Keep the original 1,439 tests fixed for case-label exclusion sensitivity.
    ranges={'early':range(12,16),'advanced':range(16,26)}
    bmark={}
    for stage,jj in ranges.items():
        dictionary={str(j):int(j) for j in range(1,len(jj)+1)}
        for col in jj:
            n=re.fullmatch(r'NO\.(\d+)',clean(r[2][col]))
            assert n is not None and n[1] in dictionary
            case=archive_by_key.get((stage,n[1]))
            assert case is not None
            bmark[col-1]=clean(case[5])
    sens={}
    original=set(tab)
    for labs in (('SS',),('SS','GMF')):
        allcols=[list(range(11)),list(range(11,15)),list(range(15,25))]
        keep=[[j for j in col if bmark.get(j,'MF') not in labs] for col in allcols]
        mat=np.log2(a[valid]); p=stats.f_oneway(*[mat[:,col] for col in keep],axis=1).pvalue; q=bh(p)
        detections=set(idsN[valid][q<.05])
        sens['exclude_'+('_'.join(labs))]=dict(n=[len(col) for col in keep],m=len(p),nq_under_05=len(detections),shared_with_primary=len(original&detections),lost=len(original-detections),new=len(detections-original))
    return dict(main_text_positive_count=754, original_S4_significant_distinct_protein_groups=len(tab), group=mf, iProX_mf_rows=ipmf, case_aggregate_link_concordance_zero_based_column=field_concordance, changed_classification_aggregate={','.join(k):v for k,v in klass_change.items()}, case_label_exclusion_sensitivity=sens, healthy=healthy,
      iProX_healthy_aggregate_matches_publisher=healthy==iph, inflammation_journal=inflammation,inflammation_iProX=ipb,
      all_circumcision_wording_in_supplement=True, validation_female_rows_labelled_prepuce=4,
      table_clusters=dict(sorted(Counter(d[2] for d in tab.values()).items())), all_published_q_under_05=all(d[1]<.05 for d in tab.values()),
      raw_runs=g,protein_matrix_accession_group_rows=len(ids), detection_any_signal_by_group=list(map(lambda x:int(x.sum()),hit)),
      main_three_group_union=int(np.count_nonzero(hit[0]|hit[1]|hit[2])),main_three_group_intersection=int(np.count_nonzero(hit[0]&hit[1]&hit[2])),variants=variants)
def cd103(c):
    d=html.parse(str(c/'cd103-html')); a=' '.join(d.xpath('//meta[@name="citation_abstract"]/@content'))
    assert '10.35541/cjd.20250389' in d.xpath('//meta[@name="citation_doi"]/@content') 
    for tok in ('Tukey','8.91','6.82','124.13','122.39','110.24','109.15','0.042','0.005','0.017','0.013','HMF'):
        assert tok in a
    def test(n,m,s,i,j):
        k=len(n); df=sum(n)-k; avg=np.average(m,weights=n)
        mse=sum((q-1)*w*w for q,w in zip(n,s))/df
        f=sum(q*(t-avg)**2 for q,t in zip(n,m))/(k-1)/mse
        def Tukey(diff,var):
            return stats.studentized_range.sf(diff/math.sqrt(var/2*(1/n[i]+1/n[j])),k,df)
        diff=abs(m[i]-m[j]); low=sum((q-1)*(w-.005)**2 for q,w in zip(n,s))/df
        high=sum((q-1)*(w+.005)**2 for q,w in zip(n,s))/df
        return dict(df2=df,F=roundp(f),omnibus_P=roundp(stats.f.sf(f,k-1,df)),Tukey_P=roundp(Tukey(diff,mse)), Tukey_rounding_range=[roundp(Tukey(diff+.01,low)),roundp(Tukey(max(0,diff-.01),high))],
                    t_Welch=roundp(stats.ttest_ind_from_stats(m[i],s[i],n[i],m[j],s[j],n[j],equal_var=False).pvalue),
                    t_pooled=roundp(stats.ttest_ind_from_stats(m[i],s[i],n[i],m[j],s[j],n[j],equal_var=True).pvalue))
    r={}
    for label,n,m,s,pairs in (
       ('subtype_CD103_counts',[8,20,8],[8.91,124.13,110.24],[6.82,122.39,109.15],[(0,1,'HMF_classic','<.001'),(0,2,'HMF_FMF','.005')]),
       ('subtype_CD103_CD45RO_ratio',[8,20,8],[.03,.26,.34],[.02,.22,.21],[(0,1,'HMF_classic','.002'),(0,2,'HMF_FMF','<.001')]),
       ('clinical_lesion_stage_ratio',[9,8,3],[.12,.41,.30],[.08,.20,.35],[(0,1,'patch_plaque','.013')])):
        r[label]=dict(n=n,mean=m,SD=s,contrasts={name:dict(published_P=p,**test(n,m,s,i,j)) for i,j,name,p in pairs})
    return r

def inputs(args):
    c=args.cache_dir; c.mkdir(parents=True,exist_ok=True)
    sources=json.loads(MANIFEST.read_text(encoding='utf8'))
    def one(item):
        name,d=item; p=c/name
        if not p.exists():
            if args.offline: raise FileNotFoundError(p)
            tmp=p.with_suffix(p.suffix+'.partial')
            subprocess.run(['curl','-fLsS','--max-time','90','--retry','1','-A','Mozilla/5.0',d['url'],'-o',str(tmp)],check=True)
            tmp.replace(p)
        got=sha256(p.read_bytes()).hexdigest()
        if got!=d['sha256'] and not d['may_change']: raise RuntimeError(f'hash mismatch {p.name}: {got}')
    with ThreadPoolExecutor(12) as pool: list(pool.map(one,sources.items()))
    return c

def visual_check(cdir):
    import cv2 as c, fitz
    from PIL import Image
    c.setNumThreads(1); c.setRNGSeed(530899)
    import itertools
    def cut(image, ref, box):
        ah,aw=image.shape[:2]
        k=tuple(round(v*d/b) for v,d,b in zip(box,[aw,ah,aw,ah],[ref[0],ref[1],ref[0],ref[1]]))
        x,y,z,t=k
        return image[y:t,x:z],{'box':k,'source_size':[aw,ah]}
    def chan(im,mode):
     if mode=='blue':g=im[:,:,2]
     else:g=c.cvtColor(im,c.COLOR_RGB2GRAY)
     s=310/max(g.shape);g=c.resize(g,None,fx=s,fy=s,interpolation=c.INTER_AREA if s<1 else c.INTER_CUBIC); return c.createCLAHE(2.0,(8,8)).apply(g)
    def features(g):
     sift=c.SIFT_create(nfeatures=460,contrastThreshold=.019)
     k,d=sift.detectAndCompute(g,None);return np.array([x.pt for x in k],np.float32),d
    def align(a,b,fa,fb):
     ka,da=fa;kb,db=fb
     if da is None or db is None or len(da)<2 or len(db)<2:return None
     bf=c.BFMatcher(); mm=[m for m,n in bf.knnMatch(da,db,k=2) if m.distance<.75*n.distance]
     if len(mm)<6:return [len(mm),0,None,None,None,None]
     ps=np.array([ka[m.queryIdx] for m in mm]); qs=np.array([kb[m.trainIdx] for m in mm])
     A,inliers=c.estimateAffinePartial2D(ps,qs,method=c.RANSAC,ransacReprojThreshold=2.5,confidence=.995,maxIters=1500)
     if A is None:return [len(mm),0,None,None,None,None]
     i=inliers.ravel().astype(bool); n=int(i.sum()); size=(b.shape[1],b.shape[0])
     ab=c.warpAffine(a,A,size); valid=c.warpAffine(np.ones_like(a),A,size)>0; valid=c.erode(valid.astype('uint8'),np.ones((7,7),np.uint8)).astype(bool);
     h1=ab.astype('float32')-c.GaussianBlur(ab.astype('float32'),(0,0),2); h2=b.astype('float32')-c.GaussianBlur(b.astype('float32'),(0,0),2)
     overlap=valid.sum()/min(a.size,b.size)
     r=float(np.corrcoef(h1[valid],h2[valid])[0,1]) if valid.sum()>50 and h1[valid].std()>1 and h2[valid].std()>1 else 0
     hull=max(abs(c.contourArea(c.convexHull(ps[i]))),1)/a.size if n>=3 else 0
     return [len(mm),n,round(r,6),round(float(overlap),6),round(float(hull),6),np.round(A,5).tolist()]
    def check(a,b,flip=False):
        A=chan(a,'gray'); B=chan(b[:,::-1].copy() if flip else b,'gray')
        return align(A,B,features(A),features(B))
    im=np.asarray(Image.open(cdir/'qiu-f2.response').convert('RGB'))
    targets={n:cut(im,(990,554),box) for n,box in dict(A=(4,4,328,235),B=(341,4,637,235),C=(675,4,958,235),D=(6,273,468,524),E=(508,274,957,521)).items()}
    z=html.parse(str(cdir/'qiu-html'))
    qs=' '.join(z.xpath('//meta[@name="citation_title"]/@content'))
    assert '早期蕈样肉芽肿' in qs
    tests={f'{a}--{b}':check(targets[a][0],targets[b][0]) for a,b in itertools.combinations(targets,2)}
    assert tests['B--C'][1]>=30 and tests['B--C'][2]>.65
    jpg=np.asarray(Image.open(cdir/'CAC2-42-558-g001.jpg').convert('RGB'))
    pdf=fitz.open(cdir/'PMC9198347.1.pdf')
    obj=pdf.extract_image(3); assert obj['width']==2000 and obj['height']==2673
    hi=np.asarray(Image.open(BytesIO(obj['image'])).convert('RGB'))
    boxes={'D-healthy':(394,24,456,86),'D-early':(459,24,522,86),'D-advanced':(525,24,588,86),'G-early':(329,692,378,736)}
    x={n:cut(jpg,(599,800),b) for n,b in boxes.items()}
    y={n:cut(hi,(599,800),b) for n,b in boxes.items()}
    pos={n:check(x[n][0],y[n][0]) for n in x}
    neg={f'{a}--{b}':check(y[a][0],y[b][0]) for a,b in itertools.combinations(x.keys(),2)}
    return dict(tuple_description=['ratio_matches','geometric_inliers','highpass_r','valid_pixels_div_smallest_area','keypoint_hull_fraction','transform_at_310px'],
      Qiu_source='qiu-f2.response',Qiu_boxes={n:v[1] for n,v in targets.items()},Qiu_pairs=tests,
      Leng_same_panel_pdf_vs_pmc_JPG=pos,Leng_distinct_label_pdf_internal_pairs=neg,Leng_pdf_boxes={n:v[1] for n,v in y.items()},Leng_jpg_boxes={n:v[1] for n,v in x.items()})


if __name__=='__main__':
    p=argparse.ArgumentParser(__doc__)
    p.add_argument('--cache-dir',type=Path,required=True);p.add_argument('--offline',action='store_true');p.add_argument('--out',type=Path,required=True)
    args=p.parse_args(); c=inputs(args)
    result=dict(Leng=proteomics(c),Li_CD103=cd103(c),native_images=visual_check(c))
    args.out.write_text(json.dumps(result,sort_keys=True,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
