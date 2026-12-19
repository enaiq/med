#!/usr/bin/env python3
"""Reproduce published aggregates; no patient-row output."""
import argparse, hashlib, itertools, json, math, re, subprocess
from collections import Counter
from datetime import date
from pathlib import Path
from lxml import etree, html
import cv2 as cv
import fitz
import numpy as np
from scipy import stats

HERE=Path(__file__).resolve().parent
def txt(n):return ' '.join(''.join(n.itertext()).split())
def xml(c,s):return etree.parse(str(c/(s+'.1.xml')))
def lines(c,s,pg):
 p=c/(s+'.1.pdf')
 return subprocess.check_output(['pdftotext','-layout','-f',str(pg),'-l',str(pg),str(p),'-']).decode()
def tab(e,k):return e.xpath(f'.//table-wrap[@id="{k}"]')[0]
def tr(t):return [[txt(x) for x in r] for r in t.xpath('./table/tbody/tr')]
def two(t,prefix):
 r=tr(t);a=next(i for i,l in enumerate(r) if l[0].casefold().startswith(prefix.casefold()))
 y,n=r[a+1:a+3];assert [y[0],n[0]]==['Yes','No']
 return [[int(v) for v in y[1:3]],[int(v) for v in n[1:3]]],float(y[3])
def rr(v):return round(float(v),9)
def mstat(m,stated):
 z=stats.chi2_contingency(m,correction=False)
 met={'Pearson':z.pvalue,'Yates':stats.chi2_contingency(m,correction=True).pvalue,'Fisher_2sided':stats.fisher_exact(m).pvalue}
 return dict(counts=m,total=sum(map(sum,m)),marker_positive_negative_margins=[sum(x) for x in zip(*m)],printed_P=stated,recomputed_P={k:rr(v) for k,v in met.items()},methods_matching_at_3_decimals=[k for k,v in met.items() if round(v,3)==stated],minimum_expected=rr(z.expected_freq.min()))
def ncc(c):
 d='PMC12150475';e=xml(c,d); pp=[txt(v) for v in e.xpath('.//body//p')]
 pdf='\n'.join(lines(c,d,i) for i in (5,6,7,8))
 assert re.search(r'Yes\s+10\s+16\s+0\.149',pdf) and re.search(r'No\s+1\s+5(?:\s{3,}|$)',pdf,re.M)
 assert any('55.2% (16/29)' in x for x in pp) and any('were available for 22 (75.9%)' in x and '27 (93.1%)' in x for x in pp)
 fields=('High FIGO','Deep stromal','lymphovascular','lymph node')
 a={f:mstat(*two(tab(e,'Tab3'),f)) for f in fields}
 b={f:mstat(*two(tab(e,'Tab2'),f)) for f in fields}
 for f in fields:
  assert 'Pearson' in b[f]['methods_matching_at_3_decimals']
 for f in (fields[0],fields[1],fields[3]):
  assert 'Fisher_2sided' in a[f]['methods_matching_at_3_decimals']
 suspect=a[fields[2]]
 assert suspect['counts']==[[10,16],[1,5]] and suspect['total']==32
 repairs=[]
 for i,j in itertools.product(range(2),repeat=2):
  m=[r[:] for r in suspect['counts']];m[i][j]+=22-suspect['total']
  if min(itertools.chain.from_iterable(m))<0:continue
  if any(v>lim for v,lim in zip(map(sum,zip(*m)),(16,13))):continue
  r=mstat(m,suspect['printed_P']);r['edits']=[{'row_index_0':i,'column_index_0':j,'from':suspect['counts'][i][j],'to':m[i][j]}];repairs.append(r)
 assert len(repairs)==1 and repairs[0]['methods_matching_at_3_decimals']==['Fisher_2sided'] and repairs[0]['counts']==[[10,6],[1,5]]
 return dict(PDL1_whole_cohort_margins=[16,13],PDL1_LVSI_prose_available_n=22,PDL1_Table3=a,PDL1_LVSI_unique_one_cell_reconciliation=repairs[0],p53_Table2=b)

def pumc(c):
 d='PMC12839000';e=xml(c,d); t=tr(tab(e,'cancers-18-00320-t001'))
 pp=[txt(v) for v in e.xpath('.//body//p')]
 assert any('approximately 60%' in x and 'showed intraepithelial lesion or malignancy according to TCT' in x for x in pp)
 pdf='\n'.join(lines(c,d,i) for i in (4,5,6))
 assert re.search(r'NILM\s+80/135\s+59\.26%',pdf) and re.search(r'73/139\s+52\.52%',pdf) and re.search(r'67/139\s+48\.20%',pdf)
 fields=['Adenocarcinoma','ASC/LSIL/HSIL','AGC','NILM']
 kv={q[0]:q[1] for q in t if q[0] in fields}
 def frac(s):return list(map(int,s.split('/')))
 cc={k:frac(kv[k]) for k in fields}
 pos=sum(cc[k][0] for k in fields[:3])
 assert [x[0] for x in cc.values()]==[6,25,24,80] and sum(x[0] for x in cc.values())==135
 cut=[frac(next(q[1] for q in t if q[0]==k)) for k in ('<3 cm','≥3 cm')]
 cs=[frac(next(q[1] for q in t if q[0]==k)) for k in ('<2/3','≥2/3')]
 assert cut==[[73,139],[67,139]] and cs==[[54,139],[85,139]]
 return dict(TCT_table_categories=cc,TCT_non_NILM_count=pos,TCT_non_NILM_pct=rr(100*pos/135),TCT_NILM_pct=rr(100*80/135),diameter_rows=cut,diameter_count_sum=sum(x[0] for x in cut),same_139_stromal_depth_positive_control=cs)

def km(n,events,tau):
 surv=1.;p=0;steps=[];area=0.
 for i,t in enumerate(events):
  area+=(t-p)*surv; n_i=n-i;surv*=1-1/n_i
  steps.append((n_i,t,surv));p=t
 area+=(tau-p)*surv
 var=0.
 for i,(r,t,s) in enumerate(steps):
  tail=sum((b-a)*si for (_,a,si),b in zip(steps[i:],events[i+1:]+[tau]));var+=tail**2/(r*(r-1))
 return area,math.sqrt(var),steps

def tianjin(c,m):
 t=html.parse(str(c/'cn-abs.html'))
 lookup=[x for x in t.xpath('//table') if '确诊标本' in txt(x) and '随访终点' in txt(x)]
 tree=min(lookup,key=lambda x:len(txt(x)))
 # The enclosing document may repeat the table as a navigation caption.
 vals=[]
 for row in tree.xpath('.//tr'):
  cells=[txt(x) for x in row.xpath('./td')]
  if len(cells)<3:continue
  found=re.fullmatch(r'(DOD|ND|NED)\s*[（(]\s*(\d+)\s*[)）]',cells[-1])
  if found:vals.append((found[1],int(found[2])))
 assert len(vals)==9 and Counter(x for x,_ in vals)=={'DOD':2,'ND':1,'NED':6}
 pp=[subprocess.check_output(['pdftotext','-layout','-f',str(page),'-l',str(page),str(c/'tianjin-native.pdf'),'-']).decode() for page in (1,2,4)]
 assert all(x in pp[0] for x in ('以疾病确诊为观察起','如患者存活则至 2021','年7月观察终止'))
 pdfvals=re.findall(r'(DOD|NED|ND)[（(](\d+)[）)]',pp[1])
 assert Counter(vals)==Counter((x,int(y)) for x,y in pdfvals)
 assert '阳性比例统计范围不包括病理为肠型的1列' in pp[2] and '右列为峡部' in pp[2]
 hh=[x for x in t.xpath('//table') if '阳性比例' in txt(x) and 'HIK1083' in txt(x)]
 ht=min(hh,key=lambda x:len(txt(x)))
 hhead=ht.xpath('.//tr')[0].xpath('./th|./td')
 assert hhead[5].get('colspan')=='2'
 checks={}
 for row in ht.xpath('.//tr')[1:]:
  cells=[txt(x) for x in row.xpath('./td|./th')]
  if len(cells)!=12 or cells[0] not in ('CK7','CK20','CDX2','PAX-8','P16','CEA','P53','HIK1083'):continue
  strings=[z for i,z in enumerate(cells[1:11]) if i!=5 and z]
  assert all(x in ('+','-','±') for x in strings)
  num=strings.count('+')
  den=len(strings);pct=int(math.floor(100*num/den+.5));assert pct==int(cells[-1])
  checks[cells[0]]=[num,den,pct]
 assert len(checks)==8
 events=sorted(t for k,t in vals if k in ('DOD','ND'))
 assert min(t for k,t in vals if k=='NED')>max(events)
 tau=max(t for _,t in vals);mu,se,steps=km(len(vals),events,tau)
 assert events==[10,24,35] and tau==145 and round(mu,1)==104.3
 assert [round(mu+z*se,1) for z in (-1.96,1.96)]==[66.6,142.1]
 assert '2013年7月—2017年7月' in txt(t.getroot())
 p=m['Tianjin_date_source']
 # Dates are taken from original Methods p377 and the publisher abstract.
 bd=(date.fromisoformat(p['last_possible_day'])-date.fromisoformat(p['first_possible_day'])).days
 im=cv.imread(str(c/'cn-figure1.png'),cv.IMREAD_GRAYSCALE)
 assert im.shape==(417,714)
 dark=im<110
 def blocks(a): return [float((z[0]+z[-1])/2) for z in np.split(a,np.where(np.diff(a)>1)[0]+1) if z.size]
 axis=blocks(np.where(dark[328,100:642])[0]+100)
 assert len(axis)==8
 ab=np.polyfit(np.arange(0,141,20),axis,1)
 dt=[]
 for y,end in [(42,175),(72,230),(105,275)]:
  v=blocks(np.where(dark[y,115:end])[0]+115);assert len(v)==1;dt.append(v[0])
 v=blocks(np.where(dark[119,628:675])[0]+628)
 assert len(v)==1
 def month(x):return (x-ab[1])/ab[0]
 assert all(abs(month(x)-tt)<.6 for x,tt in zip(dt+[v[0]],events+[tau]))
 return dict(n=len(vals),original_PDF_and_HTML_Table1_match=True,IHC_footnote_positive_control=checks,death_steps_n=3,survival_event_times_months_aggregate=events,last_followup_months=tau,calendar_max_days=bd,calendar_max_days_over_365p25_times_12=rr(bd/365.25*12),
   restricted_KM_mean_months=rr(mu),greenwood_integral_se=rr(se),normal_95_CI=[rr(mu-1.96*se),rr(mu+1.96*se)],KM_at_12_24_36=[rr(next((s for _,t,s in steps[::-1] if t<=q),1.0)) for q in (12,24,36)],
   native_Fig1_aggregate_pixels={'month_0_to_140_tick_x':axis,'estimated_step_months':list(map(lambda v:rr(month(v)),dt)),'right_endpoint_x':v[0],'estimated_right_endpoint_month':rr(month(v[0]))})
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
def screenshots(c,m):
 cv.setNumThreads(1);cv.setRNGSeed(0)
 q={};types={};prev=None
 for name,flag,fn,pg,xr,w,h,box in m['histology_windows']:
  if prev!=(fn,pg,xr):
   if pg:
    f=fitz.open(c/fn);assert len(f[pg-1].get_image_rects(xr))==1
    data=f.extract_image(xr)['image'];f.close()
   else:data=(c/fn).read_bytes()
   ar=cv.imdecode(np.frombuffer(data,'uint8'),cv.IMREAD_COLOR);del data
   assert ar.shape[:2]==(h,w);prev=(fn,pg,xr)
  x,y,X,Y=box
  q[name]=ar[y:Y,x:X].copy();types[name]=flag
 del ar
 def pre(x):
  a,b=prep(x),prep(x,True);return [(a,kp(a)),(b,kp(b))]
 def comp(A,B):
  oo=[]
  for j,(a,pt) in enumerate(A):
   b,qt=B[0];mn,ins,r,H=compare(a,b,pt,qt);oo.append(dict(flip=bool(j),matches=mn,inliers=ins,highpass_r=r))
  return max(oo,key=lambda a:(a['inliers'],a['highpass_r'] or -1))
 a={k:pre(v) for k,v in q.items()}
 z=[dict(a=i,b=j,assay_group=types[i],**comp(a[i],a[j])) for i,j in itertools.combinations(q,2) if types[i]==types[j]]
 def passes(v):return v['inliers']>=14 and (v['highpass_r'] or 0)>=.59
 po=[]
 for k in m['synthetic_positives']:
  i=q[k];h,w=i.shape[:2]
  v=cv.resize(i[h//11:h*9//10,w//10:w*9//10][:,::-1],None,fx=.82,fy=.82,interpolation=cv.INTER_AREA)
  u=cv.imdecode(cv.imencode('.jpg',v,[cv.IMWRITE_JPEG_QUALITY,77])[1],cv.IMREAD_COLOR)
  k0=comp(a[k],pre(u)); po.append(dict(source=k,passed=passes(k0),**k0))
 return dict(panel_counts_by_assay=dict(Counter(types.values())),tested_pairs=len(z),matches=[v for v in z if passes(v)],top10=sorted(z,key=lambda x:(x['inliers'],x['highpass_r'] or -1),reverse=True)[:10],synthetic_controls=po,threshold={'inliers':14,'highpass_r':.59})
def main():
 p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=HERE/'cache');p.add_argument('--offline',action='store_true');p.add_argument('--out',type=Path,default=HERE/'results.json')
 o=p.parse_args();m=json.loads((HERE/'sources.json').read_text())
 o.cache.mkdir(parents=True,exist_ok=True)
 for a in m['hash_locked_downloads']:
  f=o.cache/a['name']
  if not f.is_file():
   if o.offline:raise FileNotFoundError(f)
   subprocess.run(['curl','-fLsS','--retry','2','--max-time','150',a['url'],'-o',str(f)],check=True)
  z=f.read_bytes()
  if a.get('file_hash_mode')=='Tianjin_table_and_metadata':
   assert tablehash(z)==a['sha256'],f
  else:assert len(z)==a['bytes'] and hashlib.sha256(z).hexdigest()==a['sha256'],f
 results=dict(Tianjin9=tianjin(o.cache,m),NCC100=ncc(o.cache),PUMC182=pumc(o.cache),histology_image_screen=screenshots(o.cache,m))
 o.out.write_text(json.dumps(results,ensure_ascii=False,sort_keys=True,indent=2)+'\n')
def tablehash(raw):
 t=html.fromstring(raw)
 tabs=[x for x in t.xpath('//table') if '确诊标本' in txt(x) and '随访终点' in txt(x)]
 st=min(tabs,key=lambda x:len(txt(x))); vals=[]
 for tr in st.xpath('.//tr'):
  td=tr.xpath('./td')
  if td and (m:=re.fullmatch(r'(DOD|ND|NED)\s*[（(]\s*(\d+)\s*[)）]',txt(td[-1]))):vals.append((m[1],int(m[2])))
 s=dict(confirmed_fields=['2013年7月—2017年7月' in txt(t),'104.3' in txt(t)],table_outcomes_sorted=sorted(vals))
 return hashlib.sha256(json.dumps(s,sort_keys=True,ensure_ascii=False).encode()).hexdigest()
if __name__=='__main__':main()
