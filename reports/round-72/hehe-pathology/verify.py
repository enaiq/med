#!/usr/bin/env python3
"""Recompute published aggregate values and register native pathology figure crops."""
import argparse, hashlib, itertools, json, math, re, subprocess
from collections import Counter
from pathlib import Path
from lxml import etree
from scipy import stats
import cv2 as cv
import fitz
import numpy as np

HERE=Path(__file__).resolve().parent
def text(n):return ' '.join(''.join(n.itertext()).split())
def xml(c,stem):return etree.parse(str(c/(stem+'.1.xml')))
def table(e,tid):return e.xpath(f'.//table-wrap[@id="{tid}"]')[0]
def rows(t,which='tbody'):return [[text(x) for x in r] for r in t.xpath(f'table/{which}/tr')]
def first(a,key):return next(x for x in a if x[0].startswith(key))
def num(s):return int(re.search(r'\d+',s)[0])
def pc(x,n):return round(100*x/n,1)
def rv(v):return round(float(v),8)
def page(c,stem,n):
 u=c/(stem+'.1.pdf')
 return ' '.join(subprocess.check_output(['pdftotext','-layout','-f',str(n),'-l',str(n),str(u),'-']).decode().split())

def pdf_marker_counts(c,stem,head):
 result={k:Counter() for k in head[1:]}
 rr=0
 for pg in (14,15):
  path=c/(stem+'.1.pdf')
  ls=subprocess.check_output(['pdftotext','-layout','-f',str(pg),'-l',str(pg),str(path),'-']).decode().splitlines()
  header=next(l for l in ls if 'Case' in l and 'FLI-1' in l)
  js=[];start=0
  for k in head:
   pos=header.index(k,start);js.append(pos);start=pos+len(k)
  for l in ls:
   if not re.match(r'^ {24,27}\d+ {2,}',l):continue
   rr+=1
   for k,a,b in zip(head[1:],js[1:],js[2:]+[len(l)]):
    token=l[a:b].strip();assert token in ('+','–','N/A','')
    result[k][token]+=1
 assert rr==51
 return result

def feng(c):
 z='PMC10435877';e=xml(c,z)
 p={i:page(c,z,i) for i in (4,5,6,14,15)}
 assert 'Contrast-enhanced CT was performed in 39 patients.' in p[4]
 assert 'enhanced CT,' in p[5] and 'n = 37' in p[5]
 assert 'D2-40' in p[14] and 'D2-40' in p[15]
 q=table(e,'T2'); h=rows(q,'thead');assert 'n = 37' in h[1][2]
 ct={}
 for r in rows(q):
  m=re.match(r'(\d+) \(([\d.]+)%\)',r[3])
  if m:
   k,a=int(m[1]),float(m[2])
   ct[r[0]]={'count':k,'printed_pct':a,'of_37':pc(k,37),'of_39':pc(k,39),
             'candidate_denominators_up_to_51':[n for n in range(k,52) if pc(k,n)==a]}
 assert Counter(a['candidate_denominators_up_to_51'][0] for a in ct.values())=={37:1,39:6}
 ctq=rows(table(e,'T3')); grading={}
 for label in ['Child–Pugh A/B','Child–Pugh C']:
  r=first(ctq,label);z0=[num(s) for s in r[1:]]
  grading[label]=dict(strata=z0[:4],strata_sum=sum(z0[:4]),printed_all=z0[4],surveillance_pct_reported=float(re.search(r'\(([\d.]+)%',r[4])[1]),surveillance_pct_recalc=pc(z0[3],12))
 assert [(a['strata_sum'],a['printed_all']) for a in grading.values()]==[(48,44),(3,4)]
 assert [sum(num(r[col]) for r in ctq[:3]) for col in range(1,6)]==[32,2,5,12,51]
 q=table(e,'T4'); h=rows(q,'thead')[0]; d=rows(q)
 assert len(d)==51 and len(h)==17 and all(len(x)==17 for x in d)
 pdf_tally=pdf_marker_counts(c,z,h)
 def ck(k):
  s=Counter(r[h.index(k)] for r in d); assert set(s)<= {'+','–','N/A',''} and s==pdf_tally[k]
  return dict(plus=s['+'],minus=s['–'],NA=s['N/A'],blank=s[''],positive_over_measured=[s['+'],s['+']+s['–']])
 body={'D2-40':[2,7],'EMA':[3,36],'FLI-1':[12,14]}
 for v in body.values(): assert '/'.join(map(str,v)) in p[6]
 markers={k:dict(body=body[k],**ck(k)) for k in body}
 assert [x['positive_over_measured'] for x in markers.values()]==[[2,10],[4,36],[12,13]]
 positive={k:ck(k)['positive_over_measured'] for k in ('CAMTA1','TFE3','WWTR-CAMTA1','CD31','CD34','FVIII','CK7')}
 assert list(positive.values())==[[23,26],[3,28],[6,6],[49,49],[51,51],[26,29],[9,17]]
 return dict(enhanced_CT_methods_n=39,enhanced_CT_table_n=37,CT_rows=ct,Child_Pugh=grading,whole_cohort_lesion_group_positive_control=[32,2,5,12,51],marker_conflicts=markers,PDF_JATS_Table4_count_agreement=True,IHC_agreement_controls=positive,IHC_uncategorised_ERG=ck('ERG'))

def tcheck(n,a,s,b,printed):
 n1,n2=n;v1,v2=s
 d=abs(a[0]-a[1])
 def scale(x,y,equal):
  if equal:return math.sqrt((((n1-1)*x*x+(n2-1)*y*y)/(n1+n2-2))*(1/n1+1/n2))
  return math.sqrt(x*x/n1+y*y/n2)
 def df(equal):
  x=v1*v1/n1;y=v2*v2/n2
  return n1+n2-2 if equal else (x+y)**2/(x*x/(n1-1)+y*y/(n2-1))
 def calc(equal):
  dfmax=n1+n2-2;dfmin=dfmax if equal else min(n1-1,n2-1)
  lo=2*stats.t.sf((d+.1)/scale(v1-.05,v2-.05,equal),dfmax)
  hi=2*stats.t.sf(max(0,d-.1)/scale(v1+.05,v2+.05,equal),dfmin)
  pp=2*stats.t.sf(d/scale(v1,v2,equal),df(equal))
  return dict(plugin=rv(pp),conservative_rounding_interval=[rv(lo),rv(hi)],printed_rounding_overlap=bool(printed+.0005>=lo and printed-.0005<=hi))
 # b is the test label; reported p compares with its own 3-decimal interval
 return dict(groups=n,mean=a,sd=s,label=b,printed=printed,student=calc(True),welch=calc(False))

def liu(c):
 k='PMC11481724';e=xml(c,k);t1=rows(table(e,'Tab1'));t3=rows(table(e,'Tab3'))
 p={i:page(c,k,i) for i in (2,3,4)}
 assert '59 (31.1)' in p[3] and 'parisons made via independent t tests.' in p[2]
 full=[t1[i][5] for i in range(3)];a=list(map(num,full));assert a==[12,59,157]
 ix=next(i for i,r in enumerate(t3) if r[0]=='Number of lesions')
 stratum=[[num(r[i]) for r in t3[ix+1:ix+4]] for i in (1,2)]
 assert list(map(sum,stratum))==[49,171]
 rest=[n-x-y for n,x,y in zip(a,*stratum)];assert rest==[0,1,7]
 assert '40.2 ± 13.6 years vs 42.2 ± 12.3 years, P = 0.116' in p[3]
 assert '44.8 ± 9.1 years vs 41.1 ± 13.0 years, P = 0.208' in p[4]
 pp=[text(x) for x in e.xpath('.//body//p')]
 assert any('independent' in x.lower() and re.search(r't[ -]+tests?',x,re.I) for x in pp)
 t=tcheck([112,116],[40.2,42.2],[13.6,12.3],'extrahepatic metastatic/non-metastatic age',.116)
 s=tcheck([8,220],[44.8,41.1],[9.1,13.0],'LT/non-LT age',.208)
 for z in (t,s):assert all(not z[a]['printed_rounding_overlap'] for a in ('student','welch'))
 v=stats.chi2_contingency([[14,35],[96,75]],correction=False).pvalue
 assert round(v,3)==.001
 x=tcheck([112,116],[4.9,5.1],[3.3,3.5],'largest lesion by metastatic status',.535)
 assert all(x[a]['printed_rounding_overlap'] for a in ('student','welch'))
 return dict(lesions_printed=full,lesions_counts=a,total=sum(a),pct_from_counts=[pc(n,228) for n in a],excluded_8_lesion_strata=rest,full_cohort_age=t,subcohort_age=s,rounding_compatible_sibling_largest_lesion=x,positive_control_for_Table3_extrahepatic_pearson=rv(v))

def controls(c,m):
 e=xml(c,'PMC10067783');p=' '.join(map(text,e.xpath('.//body//p')))
 assert 'All 57 patients' in p and re.search(r'\b23\b.{0,35}(?:patients|included)',p)
 assert '740 lesions' in p and '135' in p and '93' in p
 assert '10.1186/s13244-022-01213-8' in (c/'PMC10067783.1.xml').read_text()
 e57=xml(c,'PMC8982790')
 assert any('57' in text(tr) for tr in table(e57,'Tab3').xpath('table/thead/tr'))
 b=(c/'navy11.html').read_bytes().decode('utf-8',errors='replace')
 assert '78' in b and '11' in b and 'hjjydxxb-44-6-759-2.jpg' in b
 r=m['publisher_aggregate_snapshots']
 yy=r['Lu2024']; aa=sum(yy['subcapsular_lesions']);bb=sum(yy['retracted_subcapsular_lesions'])
 lu={'prose_lesion_pct':83.4,'patients_numer_denom':yy['subcapsular_patients_retraction_numer_denom'],'patients_pct_for_that_patient_unit':pc(*yy['subcapsular_patients_retraction_numer_denom']),'lesions_numer_denom':[bb,aa],'lesions_pct_for_that_lesion_unit':pc(bb,aa),'subcapsular_nodular_pct_printed':63.2,'subcapsular_nodular_pct_recalc':pc(yy['subcapsular_lesions'][0],yy['nodular_lesions']),'within_nodular_subcapsular_retraction_positive':pc(yy['retracted_subcapsular_lesions'][0],yy['subcapsular_lesions'][0])}
 rr=r['Sui2025']; sm=float(rr['age_sum']); ss=float(rr['age_sum_of_squares']); nn=rr['cohort_n']
 su=dict(cohort_n=nn,prose_supraclavicular=rr['prose_supraclavicular'],table_supraclavicular=rr['table_supraclavicular'],table_mediastinum=rr['table_mediastinum'],printed_age_abstract=47.17,printed_age_discussion=47.5,aggregate_age_mean=rv(sm/nn),aggregate_age_sample_sd=rv(math.sqrt((ss-sm*sm/nn)/(nn-1))))
 return dict(Tan_CT_sample_flow={'screened':135,'excluded_by_reason':[25,10,5,2],'analyzed':93,'lesions_selected':740,'already_disclosed_earlier_MRI_people_in_screening':57,'already_disclosed_earlier_MRI_people_in_analyzed':23},Lu_publisher_transcription_math=lu,Sui_publisher_transcription_math=su)
def prep(a,flip=False):
 if flip:a=a[:,::-1].copy()
 g=cv.cvtColor(a,cv.COLOR_BGR2GRAY);size=245/max(g.shape)
 return cv.createCLAHE(2.,(8,8)).apply(cv.resize(g,None,fx=size,fy=size,interpolation=cv.INTER_AREA if size<1 else cv.INTER_CUBIC))
def kp(g):
 s=cv.SIFT_create(nfeatures=450,contrastThreshold=.02)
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
def screens(c,m):
 cv.setNumThreads(1);cv.setRNGSeed(0)
 q={};prev=None
 for name,fn,pg,xr,w,h,box in m['histology_windows']:
  if prev!=(fn,pg,xr):
   if prev is not None:del ar
   if pg:
    f=fitz.open(c/fn);assert len(f[pg-1].get_image_rects(xr))==1
    if fn=='PMC10435877.1.pdf':assert f'FIGURE {8 if pg==12 else 9}' in f[pg-1].get_text()
    if fn=='PMC5500074.1.pdf':assert 'Figure 2.' in f[pg-1].get_text()
    raw=f.extract_image(xr)['image'];f.close()
   else:raw=(c/fn).read_bytes()
   ar=cv.imdecode(np.frombuffer(raw,'uint8'),cv.IMREAD_COLOR);del raw
   assert ar.shape[:2]==(h,w);prev=(fn,pg,xr)
  x,y,X,Y=box;q[name]=ar[y:Y,x:X].copy()
 del ar
 def pre(x):
  a,b=prep(x),prep(x,True); return [(a,kp(a)),(b,kp(b))]
 def comp(A,B):
  options=[]
  for i,(a,ak) in enumerate(A):
   b,bk=B[0];n,j,r,H=compare(a,b,ak,bk)
   options.append(dict(flip=bool(i),matches=n,inliers=j,highpass_r=r))
  return max(options,key=lambda a:(a['inliers'],a['highpass_r'] or -1))
 temp={k:pre(v) for k,v in q.items()}
 pairs=[dict(i=i,j=j,**comp(temp[i],temp[j])) for i,j in itertools.combinations(temp,2)]
 def rule(a):return a['inliers']>=14 and (a['highpass_r'] or 0)>=.59
 pos=[]
 for name in m['synthetic_positive_panels']:
  x=q[name];h,w=x.shape[:2]
  u=cv.resize(x[h//12:h*9//10,w//11:w*9//10][:,::-1],None,fx=.82,fy=.82,interpolation=cv.INTER_AREA)
  z=comp(temp[name],pre(cv.imdecode(cv.imencode('.jpg',u,[cv.IMWRITE_JPEG_QUALITY,77])[1],cv.IMREAD_COLOR)))
  pos.append(dict(source=name,**z,passes=rule(z)))
 return dict(panels_in_scope=list(q),tested_pairs=len(pairs),registration_threshold={'inliers':14,'highpass_r':.59},hits=[p for p in pairs if rule(p)],top10=sorted(pairs,key=lambda x:(x['inliers'],x['highpass_r'] or -1),reverse=True)[:10],synthetic_controls=pos)
def main():
 p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=HERE/'cache');p.add_argument('--offline',action='store_true');p.add_argument('--out',type=Path,default=HERE/'results.json')
 o=p.parse_args();m=json.loads((HERE/'sources.json').read_text())
 o.cache.mkdir(parents=True,exist_ok=True)
 for z in m['hash_locked_downloads']:
  f=o.cache/z['name']
  if not f.exists():
   if o.offline:raise FileNotFoundError(f)
   subprocess.run(['curl','-fsSL','--retry','2',z['url'],'-o',str(f)],check=True)
  a=f.read_bytes()
  assert len(a)==z['bytes'] and hashlib.sha256(a).hexdigest()==z['sha256'],z['name'];del a
 ans={'Feng51_PDF_JATS':feng(o.cache),'Liu228_PDF_JATS':liu(o.cache),'positive_controls_and_locators':controls(o.cache,m),'image_registration':screens(o.cache,m)}
 o.out.write_text(json.dumps(ans,indent=2,sort_keys=True,ensure_ascii=False)+'\n')
if __name__=='__main__':main()
