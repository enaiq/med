#!/usr/bin/env python3
'''Check public primary-source aggregates. Never exports participant-level rows.'''
import argparse, json, os, re, math, subprocess
from pathlib import Path
from datetime import date
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
from zipfile import ZipFile
from lxml import etree, html
import numpy as np
import fitz
from scipy import stats
from scipy.optimize import minimize

def data(path):
    D=fitz.open(stream=path,filetype="pdf") if isinstance(path,bytes) else fitz.open(path)
    points=[49.0,78.0,108,132,164,194,222,251,379,412,451,498,536,561,588,616,643,672,708]
    items=[]
    for pi in range(13,34):
        p=D[pi]; ws=p.get_text('words')
        vv=[(z.x,z.y,w[4]) for w in ws for z in [fitz.Point((w[0]+w[2])/2,(w[1]+w[3])/2)*p.rotation_matrix]]
        leads=sorted((y,int(v)) for x,y,v in vv if abs(x-49)<5 and re.fullmatch('[0-9]{1,3}',v) and y>70)
        for y,rid in leads:
            out=[]
            for xc in points:
                hit=[(abs(yy-y),abs(x-xc),v) for x,yy,v in vv if abs(yy-y)<5 and abs(x-xc)<(20 if xc==78 else 10)]
                try: a=sorted(hit)[0][2]
                except IndexError:a=''
                out.append(a)
            if rid!=int(out[0]):raise ValueError('row geometric mismatch')
            items.append(out)
    return items

def survdiff(t,e,g):
   score=var=0.;g=np.asarray(g).astype(bool)
   for u in sorted(set(t[e==1])):
    at=t>=u; fail=(t==u)&(e==1); ar=at.sum(); n1=(at&g).sum(); f=fail.sum(); d1=(fail&g).sum()
    score+=d1-n1*f/ar
    if ar>1:var+=f*(ar-f)*n1*(ar-n1)/ar**2/(ar-1)
   chi=score**2/var
   return chi,stats.chi2.sf(chi,1)
def partial(X,t,e,method):
    moments=[(X[t>=u],X[(t==u)&(e==1)]) for u in np.unique(t[e==1])]
    dims=X.shape[1]
    def fun(beta):
      ell=0.;grad=np.zeros(dims); h=np.zeros((dims,dims))
      for m,E in moments:
        num=len(E); a=np.exp(m@beta); ae=np.exp(E@beta)
        s0=np.sum(a);s1=m.T@a;s2=(m.T*a)@m
        e0=np.sum(ae);e1=E.T@ae;e2=(E.T*ae)@E
        ell+=np.sum(E@beta);grad+=E.sum(0)
        for k in range(num):
          w=(k/num) if method=='efron' else 0.
          d0=s0-w*e0;d1=(s1-w*e1)/d0;d2=(s2-w*e2)/d0
          ell-=np.log(d0);grad-=d1;h-=d2-np.outer(d1,d1)
      return ell,grad,h
    o=minimize(lambda b:-fun(b)[0],np.zeros(dims),jac=lambda b:-fun(b)[1],hess=lambda b:-fun(b)[2],method='trust-exact',options={'gtol':1e-9})
    b=o.x;l,g,h=fun(b);v=np.linalg.inv(-h);s=np.sqrt(v.diagonal())
    return b,np.c_[b-1.95996398454*s,b+1.95996398454*s],2*stats.norm.sf(abs(b/s)),stats.chi2.sf(2*(l-fun(np.zeros(dims))[0]),dims)

def sf(t,e):
    s=1.; var=0.; med=None; o=[]
    for u in sorted(set(t[e==1])):
       event=np.count_nonzero((t==u)&(e==1)); at=np.count_nonzero(t>=u)
       f=1-event/at
       s*=f; var+=event/(at*(at-event)) if event!=at else np.inf
       if med is None and s<=.5:med=u
       o.append((u,s,var,at,event))
    return o, med
def pp(o,q):
  a=[r for r in o if r[0]<=q]
  if not a:return [1,1,1]
  _,s,v,at,e=a[-1];se=s*np.sqrt(v)
  return np.round([s,max(0.,s-1.96*se),min(1.,s+1.96*se)],6).tolist()

from PIL import Image
from io import BytesIO
from zipfile import ZipFile
from itertools import combinations
from collections import Counter
import numpy as np, cv2 as cv, fitz
def readpdf(f,x):
 p=fitz.open(f); z=fitz.Pixmap(p,x)
 if z.colorspace.n!=3: z=fitz.Pixmap(fitz.csRGB,z)
 return np.asarray(Image.open(BytesIO(z.tobytes('png'))).convert('RGB'))
def panels_input(c):
 q={}
 def add(key,im,w,h,rows):
  H,W=im.shape[:2]
  for tag,group,pos in rows:
   box=tuple(round(a*x/z) for a,x,z in zip(pos,(W,H,W,H),(w,h,w,h)))
   a,b,d,e=box; q[f'{key}-{tag}']=(im[b:e,a:d],dict(source=key,group=group,source_size=[W,H],box=box))
 def grid(zz,xx,yy,group):
  return [(k,group,(a,u,b,v)) for row,(u,v) in zip(zz,yy) for k,(a,b) in zip(row,xx) if k]
 add('m20230517-xref4',readpdf(c/'m20230517.pdf',4),895,559,
     grid([['2A','2B','2C','2D']],[(3,213),(229,438),(454,664),(681,890)],[(231,392)],'HKU-Shenzhen'))
 add('m20240318-xref7',readpdf(c/'m20240318.pdf',7),808,755,
     grid([['','4a','4b','4c'],['5a','5b','5c','5d'],['5e','','','']],[(4,191),(206,391),(410,595),(613,799)],[(204,345),(381,533),(577,730)],'Shenzhen-University'))
 for z,group in ((2,'Guangzhou-case-a'),(3,'Guangzhou-case-b')):
  a=np.asarray(Image.open(c/f'sjtu{z}.png').convert('RGB'))
  add(f'sjtu{z}',a,895,671,grid([['A','B','C'],['D','E','F'],['G','H','I']],[(4,288),(304,588),(602,887)],[(4,206),(230,432),(454,650)],group))
 return q
def prep(a,flip=False):
 if flip:a=a[:,::-1].copy()
 g=cv.cvtColor(a,cv.COLOR_RGB2GRAY);size=245/max(g.shape)
 return cv.createCLAHE(2.,(8,8)).apply(cv.resize(g,None,fx=size,fy=size,interpolation=cv.INTER_AREA if size<1 else cv.INTER_CUBIC))
def kp(g):
 s=cv.SIFT_create(nfeatures=230,contrastThreshold=.02)
 k,d=s.detectAndCompute(g,None)
 return np.array([x.pt for x in k],np.float32),d
def compare(a,b,af,bf):
 p,ad=af;q,bd=bf
 if ad is None or bd is None or ad.shape[0]<2 or bd.shape[0]<2: return (0,0,None,None)
 m=[x for x,y in cv.BFMatcher().knnMatch(ad,bd,k=2) if x.distance<.75*y.distance]
 if len(m)<5:return (len(m),0,None,None)
 x=np.asarray([p[z.queryIdx] for z in m]);y=np.asarray([q[z.trainIdx] for z in m])
 A,i=cv.estimateAffinePartial2D(x,y,method=cv.RANSAC,ransacReprojThreshold=2.3,maxIters=900)
 if A is None or not .14<=math.hypot(A[0,0],A[1,0])<=8:return (len(m),0,None,None)
 n=int(i.sum())
 def highpass(a):
  a=a.astype('float32');return a-cv.GaussianBlur(a,(0,0),1.9)
 sh=(b.shape[1],b.shape[0]); Aimg=cv.warpAffine(a,A,sh)
 valid=cv.erode(cv.warpAffine(np.ones_like(a),A,sh),np.ones((7,7),np.uint8)).astype(bool)
 ha=highpass(Aimg)[valid];hb=highpass(b)[valid]
 r=float(np.corrcoef(ha,hb)[0,1]) if ha.size>50 and ha.std()>1 and hb.std()>1 else 0.
 return (len(m),n,round(r,6),np.round(A,5).tolist())
def scan(c):
 cv.setNumThreads(1);cv.setRNGSeed(6619)
 x=panels_input(c); gs={};fs={}
 for k,(a,_) in x.items():
  for flip in (False,True):
   g=prep(a,flip);gs[k,flip]=g;fs[k,flip]=kp(g)
 allpairs=[]
 for a,b in combinations(x,2):
  for mirror in (False,True):
   m=compare(gs[a,False],gs[b,mirror],fs[a,False],fs[b,mirror])
   allpairs.append((a,b,mirror,*m))
 pos={}
 for z in ('m20230517-xref4-2B','m20240318-xref7-4b','sjtu2-D','sjtu3-I'):
  a=np.array(x[z][0]);h,w=a.shape[:2]
  # known within-panel mirror + crop + JPEG; not a second biological preparation
  bb=a[h//12:h-h//13,w//11:w-w//16][:,::-1].copy()
  temp=BytesIO();Image.fromarray(bb).save(temp,format='JPEG',quality=77)
  g=prep(np.array(Image.open(BytesIO(temp.getvalue())).convert('RGB')),True)
  pp=compare(gs[z,False],g,fs[z,False],kp(g));pos[z]=pp
 cand=sorted(allpairs,key=lambda m:(-m[4],-(m[5] or 0),m[0],m[1],m[2]))[:12]
 cross=[m for m in allpairs if x[m[0]][1]['group']!=x[m[1]][1]['group']]
 qual=[m for m in cross if m[4]>=14 and (m[5] or 0)>.59]
 return dict(number_of_panels=len(x),panel_pairs=len(allpairs)//2,orientation_comparisons=len(allpairs),
  cross_declared_groups=len(cross),max_cross_group_inliers=max(m[4] for m in cross),candidate_screen=cand, qualifying_cross_group=qual,
  coordinates_and_source={k:j for k,(_,j) in x.items()},known_image_transform_positive_controls=pos)

def rnd(x):return float(f'{float(x):.10g}')
def text(n): return ' '.join(' '.join(n.itertext()).split())
def clean_doi(d): return d.strip().lower()
def tags(txt, checks):
    for t in checks: assert t in txt, t
def bounds(t,e):
    o,m=sf(t,e); return dict(n=len(t), events=int(e.sum()), followup_min_max_median=[rnd(x) for x in np.quantile(t,[0,1,.5])],
      med_OS_months=None if m is None else rnd(m), surv_and_normal_Greenwood_CI_by_month={str(z):pp(o,z) for z in (12,24,36)})
def model(t,e,x,tie):
    if x.ndim==1:x=x[:,None]
    b,ci,p,lr=partial(x.astype(float),t,e,tie)
    return dict(n=len(t),events=int(e.sum()),HR=np.round(np.exp(b),9).tolist(),log_Wald_CI=np.round(np.exp(ci),9).tolist(),Wald_P=[rnd(z) for z in p], LR_P_vs_no_predictors=rnd(lr))
def main(c):
    doc=etree.parse(str(c/'PMC9265388.1.xml'))
    ab=text(doc.xpath('//abstract')[0]); bd=text(doc.xpath('//body')[0])
    tags(ab,['128 patients','50 (46.3%)']); tags(bd,['57 patients (44.5%)','8.9–50.1','118 reported patients','120 reported patients'])
    published_rows={}
    for r in doc.xpath('//table-wrap[label="Table 3"]//tr'):
       a=[text(x) for x in r]
       if a and a[0] in ('T2','T3','T4a','T4b','Sex (female as reference)','Age (every 1-year increment)','T category (T1 as reference)'):
           published_rows[a[0]]=a[1:]
    assert published_rows['T4b']==['1.869','1.030–3.390','0.013','1.952','1.134–3.358','0.017']
    pdf=fitz.open(c/'PMC9265388.1.pdf')
    compact=lambda p: ' '.join(p.get_text().split()).replace(' – ','–')
    tags(compact(pdf[0]),['50 (46.3%)'])
    tags(compact(pdf[8]),['1.952','1.134–3.358','1.869','1.030–3.390'])
    for pg,oid,dims in ((6,146,(771,535)),(7,187,(794,548))):
        assert (fitz.Pixmap(pdf,oid).width, fitz.Pixmap(pdf,oid).height)==dims
        assert oid in [f[0] for f in pdf[pg].get_images()]
    # Human transcription of the pixel-bound labels in the two original PDF objects;
    # x axis every 12 months. For a sex stratum after its last shown zero risk,
    # carry the terminal censored count forward at later plotted time coordinates.
    combined_risk_label=[128,82,46,29,19,14,11,8,6,3,2,1,1,0]
    combined_censor_label=[0,28,45,54,63,67,69,70,71,71,72,73,73,74]
    female_censor_label=[0,10,17,21,21,24,26,27,27,27,28,29,29,30]
    male_censor_label=[0,18,28,34,39,40,40,40,41,41,41,41,41,41]
    with ZipFile(c/'cancers-14-03285-s001.zip') as z:
        name='cancers-1783227-supplementary.pdf'; raw=z.read(name)
    sup=fitz.open(stream=raw,filetype='pdf')
    tags(' '.join(sup[13].get_text().split()),['Table S2.','128 patients','1=dead','2=died of','0=alive'])
    d=np.array(data(raw),dtype=object)
    ids=d[:,0].astype(int); assert sorted(ids.tolist())==list(range(1,129))
    time=d[:,17].astype(float); event=d[:,16].astype(int); disease=d[:,18]; sex=1-d[:,4].astype(int); stage=d[:,5]
    dev=stage=='4b'; t1=stage=='1'; a=np.array([float(r) if re.fullmatch(r'\d+(?:\.\d+)?',r) else np.nan for r in d[:,3]])
    assert event.sum()==57 and (event[ids<=120].sum(),event[ids>120].sum())==(55,2)
    fx=Counter((s,int(v)) for s,v in zip(stage,event))
    stage_info={x:dict(events=int(fx[x,1]),censored=int(fx[x,0])) for x in ('1','2','3','4a','4b')}
    assert stage_info['1']=={'events':0,'censored':5}
    kmp={k:bounds(time[fl],event[fl]) for k,fl in dict(total=np.ones(128,dtype=bool),literature=ids<=120,local=ids>120,T4b=dev,other_T=~dev,male=sex==1,female=sex==0).items()}
    ties={}
    for k,g in [('T4b_binary',dev),('sex',sex),('source_local',ids>120)]:
        chi,p=survdiff(time,event,g); ties[k]={'chi2':rnd(chi),'p':rnd(p)}
    models={}
    for tie in ('breslow','efron'):
        models[tie]={
         'T4b_single':model(time,event,dev,tie),
         'T4b_and_sex_only':model(time,event,np.c_[dev,sex],tie),
         'sex_single':model(time,event,sex,tie),
         'age_single_complete':model(time[np.isfinite(a)],event[np.isfinite(a)],a[np.isfinite(a)],tie)}
    m=models['breslow']['T4b_single'];w=lambda q:float(f'{q:.3f}')
    assert [w(m['HR'][0]),*[w(z) for z in m['log_Wald_CI'][0]],w(m['LR_P_vs_no_predictors'])]==[1.952,1.134,3.358,.017]
    contradiction=(event==0)&(disease=='2'); assert int(contradiction.sum())==5
    alternate=event.copy(); alternate[contradiction]=1
    sensitivity={'recoding_just_as_reported_disease_deaths':bounds(time,alternate),'excluding_just_conflicting_5':bounds(time[~contradiction],event[~contradiction]),
      'recoded_T4b_only_cox':model(time,alternate,dev,'breslow'), 'excluded_T4b_only_cox':model(time[~contradiction],event[~contradiction],dev[~contradiction],'breslow')}
    months=list(range(0,157,12))
    risk_series=[len(time)] + [int(np.count_nonzero(time>z)) for z in months[1:]]
    cens_series=[int(np.count_nonzero((time<=z)&(event==0))) for z in months]
    nc_sex=[x+y for x,y in zip(female_censor_label,male_censor_label)]
    assert risk_series==combined_risk_label and cens_series==nc_sex
    fig=dict(pdf_objects=[146,187],physical_pages=[7,8],original_pixel_sizes=[[771,535],[794,548]],main_bottom_rows_crop_y_start_fraction=.85,
      months=months,overall_original_at_risk=combined_risk_label,overall_reproduced_at_risk=risk_series,
      overall_original_censored=combined_censor_label,overall_S2_reproduced_censored=cens_series,
      sex_panel_as_printed_sex_sum=nc_sex,fig2A_minus_S2_censored=[x-y for x,y in zip(combined_censor_label,cens_series)])
    outcomes={str(k):dict(Counter(disease[event==k])) for k in (0,1)}
    return dict(supplement_page_numbers_one_based='14–34',supplement_member=name,supplement_pdf_sha256=sha256(raw).hexdigest(),
      article_abstract={'reported_deaths':50,'reported_percent':46.3,'implied_integer_denominator_for_percent_to_1dp':[i for i in range(50,129) if round(100*50/i,1)==46.3]},
      article_body={'deaths':57,'pct_died':44.5,'hist_local_followup_range_months':[8.9,50.1],'one_literature_count':118,'other_literature_count':120},
      internal_status_versus_cause_crosstab=outcomes,alive_status_but_death_of_disease_count=int(contradiction.sum()),
      cohort_KM=kmp,logrank=ties,cox_published_rows=published_rows,cox_from_S2=models,
      total_events_n_with_a_T1_at_risk=int(np.sum((event==1)&(time<=np.max(time[t1])))),
      stage_aggregate=stage_info,status_sensitivity=sensitivity,fig2_risk_annotations=fig)
def domestic(c):
    yang=html.parse(str(c/'yang2023.html'))
    v=' '.join(yang.xpath('//body//text()'))
    tags(v,['30例存活病例','33%(10例)','37%(11例)','115个月','202322370'])
    yp=fitz.open(c/'m20230517.pdf'); assert len(yp)==3
    pat=lambda s: re.sub(r'\s+','',s)
    pd=''.join(pat(x.get_text()) for x in yp)
    assert all(z in pd for z in ('３０例存活病例','１１５个月')) or all(z in pd for z in ('30例存活病例','115个月'))
    ag=etree.parse(str(c/'PMC5354087.1.xml')); agtext=text(ag.xpath('//body')[0])
    tags(agtext,['Follow-up data was available for 30 patients','17 of 30 (56%) patients had died','Only 9 patients'])
    tab=ag.xpath('//table-wrap[label="Table 1"]//tr')
    outcomes=Counter()
    for row in tab[1:]:
       v=text(row.xpath('./td')[-1])
       if v.startswith('DOD'):k='died_of_disease'
       elif v.startswith('Died'):k='died_other_or_unclear'
       elif v.startswith('NED'):k='alive_without_disease'
       elif 'AWD' in v:k='alive_with_disease'
       elif v.startswith('Unknown'):k='unknown'
       else:raise ValueError('unrecognized original follow-up category')
       outcomes[k]+=1
    assert dict(outcomes)==dict(died_of_disease=17,died_other_or_unclear=1,alive_without_disease=9,alive_with_disease=3,unknown=9)
    xw=html.parse(str(c/'xuanwu.html')); wa=' '.join(xw.xpath('//meta[@name="citation_abstract"]/@content'))
    xr=etree.parse(str(c/'xuanwu-xml'))
    xt=' '.join(xr.xpath('//AbstractText//text()'))
    tags(wa,['2019年1月','2024年12月','130个月','1例复发病例'])
    tags(xt,['2019年1月','2024年12月','130个月'])
    xd=xw.xpath('//meta[@name="citation_publication_date"]/@content')[0]; assert xd.replace('/','-')=='2025-12-08'
    st=date(2019,1,1);fn=date(2025,12,8)
    md=(fn.year-st.year)*12+fn.month-st.month-int(fn.day<st.day)
    tm=fn.year*12+fn.month-1-130
    inferred=date(tm//12,tm%12+1,fn.day)
    yan=html.parse(str(c/'yan-tongren.html')); wj=html.parse(str(c/'wang-tongren.html'))
    yt=' '.join(yan.xpath('//meta[@name="citation_abstract"]/@content')); wjt=' '.join(wj.xpath('//meta[@name="citation_abstract"]/@content'))
    tags(yt,['16例','2016年1月','2021年11月','0.183']);tags(wjt,['16例','2016年1月','2020年9月'])
    pear=lambda r:2*stats.t.sf(abs(r)*math.sqrt(12/(1-r*r)),12)
    return dict(Agaimy_original_outcomes=outcomes,Agaimy_eligible_followup=30,
       Chinese_citation_reports_survivors=30,original_recurrence_denominator=30,original_local_recurrences=10,original_distant_metastasis=11,
       Xuanwu={'diagnosis_window':['2019-01','2024-12'],'publication_date':fn.isoformat(),'observed_months_print':130,
          'max_complete_months_if_first_diagnosis_origin':md,'max_elapsed_days':(fn-st).days,
          'latest_start_if_130_months_at_publication':inferred.isoformat(),'term_recurrence_explicit':True},
       Tongren_scope_control={'pathology_cases':16,'radiology_cases':16,'pathology_window':['2016-01','2020-09'],
          'radiology_window':['2016-01','2021-11'],'inclusion_overlap_must_be_verified_individually':True,
          'Pearson_two_sided_P_using_printed_rounded_abs_r_.38':rnd(pear(.38)),
          'possible_P_after_r_rounding':[rnd(pear(.385)),rnd(pear(.375))],'reported_P':.183})
def load_sources(cache,off):
    sources=json.loads(Path(__file__).with_name('sources.json').read_text())
    cache.mkdir(parents=True,exist_ok=True)
    def check(q):
        name,info=q;p=cache/name
        if not p.exists():
            if off:raise FileNotFoundError(p)
            tmp=cache/(name+'.partial')
            subprocess.run(['curl','-fLsS','--max-time','80','--retry','1','-A','Mozilla/5.0',info['url'],'-o',str(tmp)],check=True)
            tmp.replace(p)
        digest=sha256(p.read_bytes()).hexdigest()
        if digest!=info['sha256'] and not info.get('web_snapshot'): raise RuntimeError(f'{name}: {digest}')
    with ThreadPoolExecutor(12) as pool: list(pool.map(check,sources.items()))
if __name__=='__main__':
    p=argparse.ArgumentParser(__doc__);p.add_argument('--cache-dir',required=True,type=Path);p.add_argument('--offline',action='store_true');p.add_argument('--out',required=True,type=Path)
    a=p.parse_args();load_sources(a.cache_dir,a.offline)
    o=dict(Lee=main(a.cache_dir),domestic=domestic(a.cache_dir),native_image_screen=scan(a.cache_dir))
    a.out.write_text(json.dumps(o,ensure_ascii=False,sort_keys=True,indent=2)+'\n')
