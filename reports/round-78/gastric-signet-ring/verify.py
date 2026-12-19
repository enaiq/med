#!/usr/bin/env python3
"""Map original publications, evaluate Cox table bounds, and register published histopathology."""
import argparse, collections, hashlib, itertools, json, math, re, subprocess, unicodedata
from pathlib import Path
from lxml import etree, html
H=Path(__file__).resolve().parent
def tx(x):return ' '.join(''.join(x.itertext()).split())
def normal(x):return unicodedata.normalize('NFKC',x).replace('−','-').replace('–','-').replace('－','-').replace('‐','-')
def compact(x):return re.sub(r'\s+','',normal(x))
def pdf(cache,f,p1,p2=None):
 p2=p1 if p2 is None else p2
 return subprocess.run(['pdftotext','-layout','-f',str(p1),'-l',str(p2),str(cache/f),'-'],check=True,capture_output=True).stdout.decode()
def sections(c,name):return etree.parse(str(c/name))
def pct(n,d):return round(n*100/d,10)
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def N(x):return round(float(x),12)
K=1.959963984540054
def ci_report(hr,lo,hi,num0,num1,p=None):
 # Cauchy bound for no case weights, general enough for Breslow/Efron risk sets.
 mn=math.sqrt(1/num0+1/num1)
 su=math.log(hi/lo)/(2*K)
 # Assume three digits displayed and each rounded to nearest to give printed interval its largest width.
 maxsu=math.log((hi+.0005)/(lo-.0005))/(2*K)
 loghr=math.log(hr)
 z=loghr/su
 return {'n_reference':num0,'n_compared':num1,'reported_HR':hr,'reported_CI':[lo,hi],
         'reported_p':p,'printed_CI_log_SE':N(su),'printed_CI_max_log_SE_allowing_rounding':N(maxsu),
         'geometric_center_of_CI':N(math.sqrt(lo*hi)),'minimal_model_based_log_SE_under_subject_counts':N(mn),
         'most_extreme_compatible_z_given_HR_and_count_bound':N(abs(loghr)/mn),
         'most_extreme_compatible_two_sided_P_given_HR_and_count_bound':N(math.erfc(abs(loghr)/mn/math.sqrt(2))),
         'narrowest_standard_CI_from_printed_HR_under_count_bound':[N(math.exp(loghr-K*mn)),N(math.exp(loghr+K*mn))],
         'wald_P_from_log_width_and_printed_HR':N(math.erfc(abs(z)/math.sqrt(2))),
         'interval_width_compatible_with_standard_information_bound':maxsu>=mn}
def get_tabs(e,criterion):
 return [[list(map(tx,r.xpath('./th|./td'))) for r in x.xpath('.//tr')] for x in e.xpath('//table') if criterion(tx(x))]
def shen(c):
 n={k:pdf(c,'pla2024.pdf',k) for k in (2,3,5)}
 assert 'Cox比例风险模型' in compact(n[2]) and '2016年1月-2018年12月' in compact(n[2])
 p=n[5]
 assert '(HR)' in p or 'HR' in p
 for cue in ['II0.7140.469~1.0870.116','III0.7000.494~0.9900.044','15~300.7140.469~1.0870.116','>300.7000.494~0.9900.044']:
  assert cue in compact(p), (cue, compact(p)[-1500:])
 for cue in ('1~1511(30.6)38(19.4)','15~3022(61.1)125(63.8)','>303(8.3)33(16.8)','I18(50.0)48(24.5)','III9(25.0)104(53.1)','阳性4(11.1)25(11.2)'):
  assert cue in compact(n[3]),cue
 assert 'the number of lymph node metastasis >30' in n[2] and '淋巴结清扫数目' in p
 X=html.parse(str(c/'pla2024.html'),html.HTMLParser(encoding='utf-8'))
 T=get_tabs(X,lambda s:s.startswith('临床病理特征') and 'pGSRC组(n=36)' in s and 'mGSRC组(n=196)' in s)
 U=get_tabs(X,lambda s:s.startswith('临床病理特征') and '单因素分析' in s and '多因素分析' in s)
 assert T and U
 def block(rows,header,n):
  idx=next(i for i,r in enumerate(rows) if r and r[0].startswith(header))
  return rows[idx+1:idx+1+n]
 def cnt(row):return tuple(int(re.match(r'\d+',v)[0]) for v in row[1:3])
 counts={}
 for k,prefix,m in [('pTNM','pTNM分期',3),('nodes_removed','淋巴结清扫数目',3),('CA199','CA199',2),('CA125','CA125',2)]:
  counts[k]=[cnt(r) for r in block(T[0],prefix,m)]
 assert counts['pTNM']==[(18,48),(9,44),(9,104)] and counts['nodes_removed']==[(11,38),(22,125),(3,33)]
 assert counts['CA199']==[(32,174),(4,25)] and counts['CA125']==[(32,186),(4,10)]
 Q=block(U[0],'pTNM分期',3);S=block(U[0],'淋巴结清扫数目',3)
 assert [x[1:4] for x in Q]==[x[1:4] for x in S]
 model={}
 for k,tab in [('pTNM',Q),('nodes_removed',S),('CA125',block(U[0],'CA125',2))]:
  model[k]=[]
  for i,q in enumerate(tab[1:],1):
   hr,ci,p=q[1:4]
   lo,hi=map(float,ci.split('~'))
   model[k].append({'contrast':q[0],'printed':q[1:4],**ci_report(float(hr),lo,hi,sum(counts[k][0]),sum(counts[k][i]),float(p))})
 assert model['pTNM'][1]['interval_width_compatible_with_standard_information_bound']
 assert not model['nodes_removed'][1]['interval_width_compatible_with_standard_information_bound']
 assert model['CA125'][0]['interval_width_compatible_with_standard_information_bound']
 expected=[i for i in range(197) if abs(i/196*100-11.2)<.05]
 assert expected==[22]
 loc=next(r for r in U[0] if r[0]=='下部')
 assert loc[1:4]==['0.857','0.470~1.061','0.094'] and '下部0.8570.470~1.0610.094' in compact(n[5])
 if (c/'nci-ajcc8.html').is_file():
  e=html.parse(str(c/'nci-ajcc8.html'),html.HTMLParser(encoding='utf-8')); txt=tx(e.getroot())
  assert all(z in txt for z in ('N3a = Metastases in 7 to 15 regional lymph nodes.','N3b = Metastases in 16 or more regional lymph nodes.','AJCC Cancer Staging Manual. 8th ed.'))
 return {'pGSRC_mGSRC_table1_group_counts':counts,'univariate_raw_repeated_rows':[r[1:4] for r in Q[1:]],
  'cox_information_bounds':model,'CA199_mixed':{'printed_group_count':196,'negative_count':174,'positive_count':25,'positive_printed_percent':11.2,
                                               'printed_count_sum':199,'unique_compatible_positive_count':expected[0]},
  'English_abstract_endpoint_name':'number of lymph node metastasis >30','Chinese_table_and_results_endpoint_name':'lymph nodes removed >30',
  'univariate_lower_stomach_geometric_log_Wald_control':ci_report(float(loc[1]),.470,1.061,39,166,.094)}

def linkfigs(c):
 x=sections(c,'zhang2022.xml');y=sections(c,'front2023.xml')
 bodies=[tx(z.xpath('.//body')[0]) for z in (x,y)]
 assert 'January 2017 and December 2019' in bodies[0] and 'May 2020 to May 2022' in bodies[1]
 W=pdf(c,'front2023.pdf',2,3)
 Z=pdf(c,'zhang2022.pdf',2)
 assert 'January2017andDecember2019' in compact(Z) and 'May2020toMay2022' in compact(W)
 refs=[r for r in y.xpath('//ref') if '10.1111/1751-2980.13120' in tx(r)]
 assert len(refs)==1 and refs[0].attrib['id']=='B31'
 locs=[tx(p) for p in y.xpath('.//body//p') if p.xpath('.//xref[@rid="B31"]')]
 assert len(locs)==1 and 'strains' in locs[0]
 figs=[]
 for xt,key in [(x,'cdd13120-fig-0003'),(y,'f3')]:
  q=xt.xpath('//fig[@id="'+key+'"]')[0]
  cap=tx(q.xpath('./caption')[0])
  assert '10.1111/1751-2980.13120' not in cap and 'Zhang' not in cap
  figs.append(cap)
 assert 'Gastric mucosal erosion or small ulcer' in figs[0] and 'HE stain, ×40' in figs[0]
 assert 'Gastric foveolar-type signet-ring cell carcinoma' in figs[1] and 'HE ×100' in figs[1]
 a=y.xpath('//table-wrap[@id="T1"]/table/tbody/tr'); data=[list(map(tx,r.xpath('./td'))) for r in a]
 assert len(data)==12
 def dig(s):return tuple(map(int,re.findall(r'(?<![.\d])(\d+)\s*\(',s)))
 groups=[(r[0],(*dig(r[1]),*dig(r[2]),*dig(r[3]))) for r in data[:-1]]
 assert all(len(v)==5 for _,v in groups)
 def sumrow(gg):return [sum(z) for z in zip(*[v for _,v in gg])]
 total=[362,*dig(data[-1][2]),*dig(data[-1][3])]
 nd=[v for nm,v in groups if nm=='Adenocarcinoma with signet-ring cell differentiation'][0]
 idx=next(i for i,(nm,v) in enumerate(groups) if nm=='Adenocarcinoma with signet-ring cell differentiation')
 assert list(nd)==sumrow(groups[idx+1:])==[7,5,2,4,3]
 assert sumrow(groups)==[369,231,138,146,223] and sumrow(groups[:idx]+groups[idx+1:])==total
 assert sum(v[0] for _,v in groups[4:idx+1])==15
 return {'Zhang_original_cohort':'Jan 2017 to Dec 2019, 7 cases','Wang_original_cohort':'May 2020 to May 2022, 362 cases',
         'Zhang_fig3B':{'stain':'H&E','caption':'gastric mucosal erosion or small ulcer','printed_magnification':'40×'},
         'Wang_fig3B':{'stain':'H&E','caption':'gastric foveolar-type signet-ring cell carcinoma','printed_magnification':'100×'},
         'Wang_2023_general_citation_of_Zhang_2022':'ref 31, discussion of risk factors',
         'Table1_pairing':{'stacked_label_counts':sumrow(groups),'printed_totals':total,
                           'aggregate_label':list(nd),'four_subtype_row_totals':sumrow(groups[idx+1:]),
                           'count_each_subject_category_once':sumrow(groups[:idx]+groups[idx+1:]),
                           'resection_count_validation':sum(v[0] for _,v in groups[4:idx+1])}}

def oldcontrol(c):
 q=pdf(c,'wcjd2010-source.pdf',2,4)
 q=compact(q)
 assert all(k in q for k in ('42例','38例','28.7%±4.3%','6.2%±1.2%','35.3%±4.4%','13.8%±3.8%'))
 rows={}
 for M,(a,s,b,d,target) in {'Ki67':(28.7,4.3,6.2,1.2,31.),'musashi1':(35.3,4.4,13.8,3.8,22.8)}.items():
  xx=(a-b)/math.sqrt(s*s+d*d)
  rows[M]={'reported_t':target,'unpaired_equal_group_n38_implied_t':N(xx*math.sqrt(38)),
           'unpaired_equal_group_n42_implied_t':N(xx*math.sqrt(42)),
           'display_center_implied_equal_group_n':N((target/xx)**2)}
 return {'original_cases':42,'reported_layered_structure_cases':38,'denominator_controls':rows}

def registrations(c):
 import cv2 as cv, numpy as np, fitz
 from PIL import Image
 from io import BytesIO
 cv.setNumThreads(1);cv.setRNGSeed(7152)
 def original(file,xref,page):
  d=fitz.open(c/file); assert xref in {v[0] for v in d[page-1].get_images(full=True)}
  original_bytes=d.extract_image(xref)['image']
  rgb=np.array(Image.open(BytesIO(original_bytes)).convert('RGB'))
  return rgb,hashlib.sha256(original_bytes).hexdigest()
 def roi(im,box):
  x0,y0,x1,y1=box
  raw=cv.cvtColor(im[y0:y1,x0:x1],cv.COLOR_RGB2GRAY)
  return cv.createCLAHE(2.3,(8,8)).apply(raw)
 def features(g):
  dd=cv.SIFT_create(nfeatures=4800,contrastThreshold=.017,edgeThreshold=11)
  k,d=dd.detectAndCompute(g,None)
  if d is not None:d=np.sqrt(d/(d.sum(axis=1)[:,None]+1e-6)).astype('float32')
  return np.array([q.pt for q in k],np.float32),d
 def hp(z):
  a=z.astype('float32');return a-cv.GaussianBlur(a,(0,0),2.4)
 def cmp(a,b,asift,bsift):
  X,D=asift;Y,E=bsift
  if D is None or E is None or len(E)<2:return {'initial_ratio_matches':0,'RANSAC_inliers':0}
  m=[i for i,j in cv.BFMatcher().knnMatch(D,E,k=2) if i.distance<.69*j.distance]
  if len(m)<5:return {'initial_ratio_matches':len(m),'RANSAC_inliers':0}
  x=np.array([X[z.queryIdx] for z in m]);y=np.array([Y[z.trainIdx] for z in m])
  def fit(u,v):return cv.estimateAffinePartial2D(u,v,method=cv.RANSAC,ransacReprojThreshold=2.4,maxIters=12000,confidence=.999,refineIters=10)
  R,i=fit(x,y)
  if R is None:return {'initial_ratio_matches':len(m),'RANSAC_inliers':0}
  n=int(i.sum()); scale=math.hypot(R[0,0],R[1,0]); ang=math.degrees(math.atan2(R[1,0],R[0,0]))
  out={'initial_ratio_matches':len(m),'RANSAC_inliers':n,'ROI_2x3_transform':[[N(v) for v in row] for row in R],
       'raster_scale':N(scale),'raster_rotation_degrees':N(ang)}
  if n<8 or not .08<=scale<=10:return out
  i=i[:,0].astype(bool)
  q=np.sum((y-(x@R[:,:2].T+R[:,2]))**2,axis=1)**.5
  out['inlier_error_px_median_p95_max']=[N(z) for z in np.percentile(q[i],[50,95,100])]
  hh,ww=b.shape
  yy=y[i]
  l,t=np.maximum(np.floor(np.percentile(yy,2,axis=0)).astype(int),0)
  r,q=np.minimum(np.ceil(np.percentile(yy,98,axis=0)).astype(int)+1,(ww,hh))
  out['target_inlier_box_2_98_percentile_xyxy']=[int(k) for k in (l,t,r,q)]
  def corr(R,mask):
   w=cv.warpAffine(a,R,(ww,hh),flags=cv.INTER_LINEAR); v=cv.warpAffine(np.ones_like(a),R,(ww,hh),flags=cv.INTER_NEAREST)
   v=cv.erode(v,np.ones((7,7),np.uint8)).astype(bool)
   v=v[t:q,l:r]&mask
   aa,bb=[hp(z)[t:q,l:r][v] for z in (w,b)]
   rr=float(np.corrcoef(aa,bb)[0,1]) if len(aa)>300 and aa.std()>1 and bb.std()>1 else 0.
   return {'common_area_pixels':int(v.sum()),'highpass_pearson_r':N(rr)}
  out['common_region']=corr(R,np.ones((q-t,r-l),bool))
  # Independently validate the lower field using geometry fit only to upper landmarks.
  train=y[:,1]<.46*hh; hold=y[:,1]>.54*hh
  if train.sum()>8 and hold.sum()>8:
   Rt,it=fit(x[train],y[train])
   if Rt is not None and int(it.sum())>=8:
    v=np.indices((q-t,r-l))[0]+t>.54*hh
    err=np.linalg.norm(y[hold]-(x[hold]@Rt[:,:2].T+Rt[:,2]),axis=1)
    out['lower_holdout']={**corr(Rt,v),'upper_fit_inliers':int(it.sum()),'lower_point_ratio_matches':int(hold.sum()),
                          'lower_point_errors_px_median_p95':[N(z) for z in np.percentile(err,[50,95])]}
  return out
 A,H1=original('zhang2022.pdf',102,6);B,H2=original('front2023.pdf',105,6)
 boxA=[815,105,1645,680];boxB=[1070,42,2160,750]
 a=roi(A,boxA);b=roi(B,boxB);fa,fb=features(a),features(b)
 idx=cmp(a,b,fa,fb);assert idx['RANSAC_inliers']>=2100 and idx['common_region']['highpass_pearson_r']>.88
 assert idx['lower_holdout']['highpass_pearson_r']>.75
 n1=roi(B,[2185,42,3225,750]);n2=roi(A,[25,105,775,655])
 z=roi(A,[55,105,735,610]);g=cv.getRotationMatrix2D((z.shape[1]/2,z.shape[0]/2),3.2,.94)
 w=cv.warpAffine(z,g,(z.shape[1],z.shape[0]),flags=cv.INTER_LINEAR,borderMode=cv.BORDER_REFLECT101)
 w=np.uint8(np.clip(w.astype(float)*.86+13,0,255))
 pos=cmp(z,w,features(z),features(w));n=[cmp(a,n1,fa,features(n1)),cmp(n2,b,features(n2),fb)]
 assert pos['RANSAC_inliers']>=120 and pos['common_region']['highpass_pearson_r']>.8
 assert all(t['RANSAC_inliers']<12 or t.get('common_region',{}).get('highpass_pearson_r',0)<.55 for t in n)
 full=np.array(idx['ROI_2x3_transform'])
 full[:,2]+=np.array(boxB[:2])-full[:,:2]@np.array(boxA[:2])
 idx['full_published_figures_2x3_transform']=[[N(v) for v in row] for row in full]
 return {'Zhang_fig3B':{'pdf_page':6,'object_xref':102,'native_size_wh':[A.shape[1],A.shape[0]],'crop_xyxy':boxA,'embedded_raster_sha256':H1},
         'Wang_fig3B':{'pdf_page':6,'object_xref':105,'native_size_wh':[B.shape[1],B.shape[0]],'crop_xyxy':boxB,'embedded_raster_sha256':H2},
         'registered_result':idx,'synthetic_result_other_region':pos,
         'negative_controls':[{'locations':'Zhang F3B, Wang F3C',**n[0]},{'locations':'Zhang F3A, Wang F3B',**n[1]}]}

def main():
 P=argparse.ArgumentParser(description=__doc__)
 P.add_argument('--cache',type=Path,default=Path('.gsrc-cache'));P.add_argument('--offline',action='store_true')
 P.add_argument('--out',type=Path);P.add_argument('--skip-image',action='store_true')
 a=P.parse_args();c=a.cache;c.mkdir(exist_ok=True,parents=True)
 for r in json.loads((H/'sources.json').read_text())['sources']:
  q=c/r['file']
  if not q.exists():
   if a.offline:raise FileNotFoundError(q)
   q0=q.with_name(q.name+'.dl');subprocess.run(['curl','-fLsS','--max-time','90','--retry','2',r['download'],'-o',str(q0)],check=True);q0.replace(q)
  if r.get('fixed_binary') and sha(q)!=r['sha256']:raise ValueError(f'Fixed published bytes changed: {q}')
 o={'Shen_232_original':shen(c),'Zhang_Wang_histopathology_captions':linkfigs(c),'Zhou_2010_positive_control':oldcontrol(c)}
 if not a.skip_image:o['figure_registration']=registrations(c)
 def public(x):
  if isinstance(x,dict):return {k:public(v) for k,v in x.items() if not k.endswith('_2x3_transform')}
  if isinstance(x,list):return [public(v) for v in x]
  return x
 s=json.dumps(public(o),sort_keys=True,ensure_ascii=False,indent=2)+'\n'
 if a.out:a.out.write_text(s)
 else:print(s,end='')
if __name__=='__main__':main()
