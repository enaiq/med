#!/usr/bin/env python3
"""Verify public aggregate and original image evidence for Merkel pathology."""
import argparse,json,math,re,subprocess
from collections import Counter
from hashlib import sha256
from pathlib import Path
from statistics import median,mean
from zipfile import ZipFile
from lxml import etree,html

HERE=Path(__file__).resolve().parent
def txt(e):return ' '.join(''.join(e.itertext()).split())
def tab(e,k):return [[txt(x) for x in r.xpath('./td|./th')] for r in e.xpath(f'.//table-wrap[@id="{k}"]/table//tr')]
def page(c,n,p):
 return subprocess.run(['pdftotext','-layout','-f',str(p),'-l',str(p),str(c/n),'-'],check=True,capture_output=True).stdout.decode()
def strip(s):return re.sub(r'\s+','',s)
def q(x):return round(float(x),12)
def rr(a,n):return q(100*a/n)

def ren(c):
 a=page(c,'ren2023.pdf',2)
 b=page(c,'ren2023.pdf',5)
 s=html.parse(str(c/'zhj2023.html'),parser=html.HTMLParser(encoding='utf-8'))
 scr=strip(' '.join(txt(p) for p in s.xpath('//p|//td')))
 assert '均为60岁以上' in strip(b) and '均为60岁以上' in scr
 assert '手术及局部放疗后疾病控制良好' in strip(b) and '手术及局部放疗后疾病控制良好' in scr
 x=list(re.findall(r'(?m)^\s*([1-6])\s+(Male|Female)\s+(\d+)\s+([ⅠⅢⅣ]+)\s+(Surgery[^\n]*?|Immunotherapy[^\n]*?)\s+(CR|PD|PR)\s+',a))
 assert len(x)==6,x
 groups={k:[] for k in ('Ⅰ','Ⅲ','Ⅳ')}; ag=[];sx=Counter(); local=[]
 for _,g,i,k,v,j in x:
  age=int(i);sx[g]+=1;ag.append(age);groups[k].append(age)
  if k=='Ⅰ':local.append('radiotherapy' in v)
 assert median(ag)==66 and len(local)==3 and sum(local)==2
 assert min(groups['Ⅲ']+groups['Ⅳ'])==59
 e=strip(page(c,'ren2023.pdf',3))
 assert all(w in e for w in ('術后未行病理检查'.replace('術','术'),'腹股沟肿物穿刺活检','图2例6患者HE染色及免疫组织化学染色'))
 return {'patient_n':len(x),'sex_counts':dict(sx),'median_age':median(ag),'age_range':[min(ag),max(ag)],
         'stage_counts':{k:len(g) for k,g in groups.items()},
         'stage_III_IV_total_and_older_than_60':[sum(len(groups[k]) for k in ('Ⅲ','Ⅳ')),sum(i>60 for k in ('Ⅲ','Ⅳ') for i in groups[k])],
         'stage_III_IV_min_age':min(groups['Ⅲ']+groups['Ⅳ']),
         'stage_I_total_and_table1_radiotherapy_count':[len(local),sum(local)],
         'Fig2_tissue_from_results':'inguinal mass biopsy; skin lesion excision had no pathology in prose'}

def song(c):
 e=etree.parse(str(c/'song.xml'))
 assert e.xpath('.//article-id[@pub-id-type="doi"]/text()')==['10.1111/j.1365-4632.2011.05251.x']
 a=[r for r in tab(e,'T1') if re.match(r'^\d+/[MF]/\d+',r[0])]
 b=tab(e,'T2');d={r[0]:r[1:] for r in b if r}
 assert len(a)==22
 sx=Counter(re.match(r'^\d+/([MF])/(\d+)',r[0])[1] for r in a)
 ages=[int(re.match(r'^\d+/([MF])/(\d+)',r[0])[2]) for r in a]
 hist=Counter()
 for r in a:
  z=r[2]
  if z.startswith('Head/neck'): k='Head/neck'
  elif z.startswith('Lower limb') or z=='Rt foot': k='Lower limb'
  elif z in ('Lt hand','Upper limb'): k='Upper limb'
  elif z in ('Lymph node','Rt inguinal LAD','Rt armpit'):k='Lymph nodes'
  elif z in ('Groin','Buttock'):k='Groin/Buttock'
  elif z.startswith('Trunk/'):k='Torso'
  else:assert False,z
  hist[k]+=1
 # The armpit presentation is clustered with the two unambiguous lymph-node
 # phrases to reproduce the aggregate author's table; anatomical labels only.
 kx=['Head/neck','Lower limb','Upper limb','Lymph nodes','Groin/Buttock','Torso']
 assert [hist[k] for k in kx]==[int(d[k][0]) for k in kx]==[9,5,2,3,2,1]
 assert d['Upper limb']==['2','19']
 size=Counter(r[3].split(',')[0] for r in a)
 assert [size[k] for k in ['<1','1–2','>2']]==[2,4,15]
 assert 'Size of Lesion (n=20)' in d
 conditions=Counter(r[4] for r in a)
 assert [conditions[k] for k in ('LAD','Metastatic disease','LAD, metastatic disease')]==[4,2,2]
 body=' '.join(txt(p) for p in e.xpath('./body//p'))
 assert re.search(r'upper limb \(2 cases, 19%\)',body) and all(t in body for t in ('a total of 22 cases','8.5'))
 delay=[int(r[1]) for r in a]
 mcc_positive=sum(r[6]=='Pos' for r in a);mcc_negative=sum(r[6]=='Neg' for r in a)
 assert [mcc_positive,mcc_negative]==[9,4]
 return {'n':len(a),'age':{'median':median(ages),'mean':q(mean(ages)),'range':[min(ages),max(ages)]},
        'lesion_site':[{'name':k,'count':hist[k],'printed_pct':int(d[k][1]),'recomputed_pct':rr(hist[k],22)} for k in kx],
        'size_available_printed_header_n':20,'size_reconstructed_n':sum(size[k] for k in ['<1','1–2','>2']),
        'size_bins':[size[k] for k in ['<1','1–2','>2']],
        'LAD_any':conditions['LAD']+conditions['LAD, metastatic disease'],'metastatic_only':conditions['Metastatic disease'],
        'LAD_only':conditions['LAD'],'LAD_and_metastatic':conditions['LAD, metastatic disease'],
        'diagnosis_condition_unique_n':sum(v for k,v in conditions.items() if k),
        'delay_months_reconstructed_median_mean':[median(delay),q(mean(delay))],
        'sex_ratio_M_F':q(sx['M']/sx['F']),'CK20_tested_and_positive_control':[mcc_positive+mcc_negative,mcc_positive]}

def supplement(c,h):
 with ZipFile(c/'li-table.docx') as z:
  e=etree.fromstring(z.read('word/document.xml'))
 a=e.xpath('//*[local-name()="tbl"]')[0]
 src=[]
 for row in a.xpath('./*[local-name()="tr"]'):
  # The second table contains individual data: the parser selects only table 1.
  r=[' '.join(v.xpath('.//*[local-name()="t"]/text()')) for v in row.xpath('./*[local-name()="tc"]')]
  src.append([strip(v) for v in r[:2]])
 d=dict(src)
 assert 'MainlandChinesecohorts(pooledretrospectiveseries)[1]'==src[0][1]
 assert all(v in d for v in ('Headandneck','Extremities','Trunk','Medianage','Sex,Male:Female'))
 assert [d[k] for k in ('Headandneck','Extremities','Trunk','Medianage','Sex,Male:Female')]==['41%','42%','17%','65.5','0.69:1']
 pe=[strip(txt(x)) for x in e.xpath('/*/*/*[local-name()="p"]')]
 ref=next(s for s in pe if 'theclinicalprofileofmerkelcellcarcinomainmainlandchina' in s.casefold())
 assert all(s in re.sub(r'[^0-9]','',ref) for s in ('2012','10541059'))
 p={z['name']:z for z in h['lesion_site']}
 extreme=p['Upper limb']['count']+p['Lower limb']['count']
 xt=p['Upper limb']['printed_pct']+p['Lower limb']['printed_pct']
 P=p['Head/neck']['count'];trunk=p['Torso']['count'];groin=p['Groin/Buttock']['count'];node=p['Lymph nodes']['count'];N=h['n']
 assert extreme==7 and xt==42
 tgt=[41,42,17]
 integer_candidates=lambda k,d:[j for j in range(d+1) if k-.5<=100*j/d<k+.5]
 return {'Li_supp_table1':{'primary_location_percent':tgt,'median_age':65.5,'M_F_ratio':.69,'sole_reference_for_column':'Song et al. 2012'},
         'Song_presentation_count':[P,extreme,trunk,groin,node],
         'Song_presentation_percent_all_n22':[rr(x,N) for x in (P,extreme,trunk,groin,node)],
         'Song_presentation_percent_n19_excluding_nodal':[rr(x,N-node) for x in (P,extreme,trunk,groin)],
         'sensitivity_trunk_with_groin_buttock':[rr(trunk+groin,N),rr(trunk+groin,N-node)],
         'Song_printed_upper_plus_lower_percent':xt,
         'Li_percent_integer_numerator_compatible_n22':{k:integer_candidates(k,N) for k in tgt},
         'Li_percent_integer_numerator_compatible_n19':{k:integer_candidates(k,N-node) for k in tgt}}

def stages(c):
 s=page(c,'frontiers.pdf',5);d=page(c,'frontiers.pdf',3);e=page(c,'frontiers.pdf',9)
 m=re.search(r'TABLE 1[ .].*?\(N = 16\)(.*)',s,re.S)
 assert m is not None and re.search(r'Deep tissue in[fiﬁ]ltration\s+0',s)
 stages={a:int(b) for a,b in re.findall(r'(?m)^\s+(I|IIA|IIB|IIIA|IIIB|IV)\s+(\d+)\b',s)}
 assert stages=={'I':5,'IIA':4,'IIB':1,'IIIA':3,'IIIB':0,'IV':3}
 origin=etree.parse(str(c/'harms.xml'));tt=tab(origin,'T2');t3=tab(origin,'T3')
 assert ['IIB','T4','N0','M0','IIB','T4','N0','M0'] in tt
 assert any(r[:2]==['IIC','IIB'] for r in t3)
 assert 'none of the patients' in d.replace('\n',' ') or 'noneof' in strip(d)
 assert 'primarily assessed by imaging' in e or 'primarilyassessedbyimaging' in strip(e)
 n=html.parse(str(c/'ajcc-nci.html')); narr=' '.join(txt(t) for t in n.xpath('//table'))
 assert 'T4' in narr and 'fascia' in narr and 'IIB' in narr
 return {'reported_AJCC_stage_counts':stages,'reported_deep_infiltration_cases':0,
         'AJCC8_T4_lower_bound_from_IIB':1,'AJCC8_T4_condition':'fascia, muscle, cartilage, or bone; stage IIB T4 N0 or pN0 M0',
         'AJCC7_distinction':'T4 local stage IIC; stage IIB can be size-defined with clinical-only nodal assessment',
         'scope':'study reports AJCC but stage table lacks numbered edition; conditional on using 8 and one measure/clock',
         'controls':{'clinical_cohort_n':16,'IV':stages['IV'],'distant_metastases':3},
         'sentinel_biopsy_statement':'none in methods; nodal status primarily imaging in limitations'}
from PIL import Image
from io import BytesIO
import numpy as np, cv2 as cv, fitz, subprocess, json
D={
'Fig3':(6,353,(730,528),[('a',(171,164,354,176),(218,182,322,214),'100 mm'),('b',(535,161,718,173),(588,176,680,208),'100 mm'),('c',(172,425,353,437),(218,443,321,479),'100 mm'),('d',(539,433,718,445),(588,446,687,482),'100 mm')]),
'Fig4':(7,361,(567,690),[('b',(413,168,555,178),(450,177,531,204),'100 mm'),('c',(130,385,273,397),(165,397,246,425),'100 mm'),('d',(413,392,555,403),(449,403,531,431),'100 mm'),('e',(130,609,273,621),(163,620,246,648),'100 mm'),('f',(414,616,554,627),(447,628,531,657),'100 mm')]),
'Fig6':(8,377,(600,690),[('c',(157,402,293,414),(201,414,255,442),'1 mm'),('d',(451,401,592,414),(490,413,563,441),'100 mm'),('e',(156,618,293,629),(185,626,266,657),'100 mm'),('f',(452,623,592,636),(486,635,565,664),'100 mm')])}
cv.setNumThreads(1)
def dig(p,ocr=False):
 d=fitz.open(p); out={}
 for fig,(page,k,(tw,th),v) in D.items():
  assert len(d[page-1].get_image_rects(k))==1
  src=d.extract_image(k)['image']; im=Image.open(BytesIO(src)).convert('RGB');p=np.asarray(im)
  w,h=im.size
  def scale(box):return tuple(round(a*(w if t%2==0 else h)/(tw if t%2==0 else th)) for t,a in enumerate(box))
  panels={}
  for name,barbox,s,printed in v:
   x0,y0,x1,y1=scale(barbox)
   x=p[y0:y1,x0:x1,:].astype(np.int16)
   lens=[]
   for tx in (42,55,66,80,100):
    mk=(x.max(axis=-1)<tx)
    # Close small compression pixel gaps inside a finite near-black horizontal stroke.
    mk=cv.morphologyEx(mk.astype('uint8'),cv.MORPH_CLOSE, np.ones((1,7),np.uint8)).astype(bool)
    for j,row in enumerate(mk):
     dd=np.flatnonzero(np.diff(np.r_[False,row,False]))
     for a,b in zip(dd[::2],dd[1::2]):lens.append((int(b-a),int(j+y0),int(a+x0),int(b+x0),tx))
    if lens and max(v[0] for v in lens)>(x1-x0)*.75:break
   q=max(lens,key=lambda g:g[0])
   u=scale(s); crop=im.crop(u)
   ce=np.asarray(crop)
   if ocr:
    for tag,q2 in [('color',crop),('bw',Image.fromarray((np.min(ce,axis=2)>76).astype(np.uint8)*255))]:
     b1=BytesIO();q2.resize((q2.width*3,q2.height*3)).save(b1,format='PNG')
     raw=subprocess.run(['tesseract','stdin','stdout','--psm','7'],input=b1.getvalue(),capture_output=True)
     txt=raw.stdout.decode().strip()
     print(fig,name,tag,txt)
    crop.save(f'work/{fig}_{name}_label.png')
   panels[name]={'label_manual_native':' '.join(printed.split()),'label_crop_xyxy':list(u),'label_RGB_sha256':sha256(ce.tobytes()).hexdigest(),
                 'bar_search_xyxy':list(scale(barbox)),
                 'bar_near_black_run':{'length_px':q[0],'row_y':q[1],'x0':q[2],'x1_exclusive':q[3],'rgb_max_threshold':q[4]}}
  out[fig]={'physical_pdf_page':page,'pdf_xref':k,'native_image_dimensions_px':[w,h],'pdf_embedded_image_sha256':sha256(src).hexdigest(),'panels':panels}
 return out
import itertools
cv.setNumThreads(1)
cv.setRNGSeed(2782)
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
def nat(c,fn,k):
 d=fitz.open(c/fn)
 return np.asarray(Image.open(BytesIO(d.extract_image(k)['image'])).convert('RGB'))[:,:,::-1].copy()
def fit(A,R,D):
 x,y,w,h=D
 H,W=A.shape[:2]
 a,b,c,d=[round(i/s*t) for i,s,t in zip(R,(x,y,x,y),(W,H,W,H))]
 return A[b:d,a:c]
def scans(c):
 # Coordinates in the native frame, measured using normalized crop grids. Text,
 # captions, per-panel labels and scale bars excluded before descriptor selection.
 L=[]
 def items(n,k,s,rects):
  a=nat(c,n,k)
  for t,(x0,y0,x1,y1) in rects.items():
   w,h=s; H,W=a.shape[:2]; xy=[round(j*b/k) for j,b,k in zip((x0,y0,x1,y1),(W,H,W,H),(w,h,w,h))]
   u,v,x,y=xy; L.append((t,a[v:y,u:x],(n,k,xy)))
 rel={}
 
 for j,r in enumerate([6,10,14,21,25,27],1):items('mcc2018.pdf',r,(768,653),{f'Wang2018:F{j}':(12,12,754,639)})
 items('rad2022.pdf',13,(1675,1058),{'IJMR2022:F1f':(1138,560,1662,1041)})
 rxy=[(8,8,173,114),(183,8,342,113),(360,8,518,114),(536,8,691,113),(8,134,173,237),(183,133,341,238),(360,133,517,238),(535,133,691,239)]
 items('ren2023.pdf',108,(700,247),{f'Ren2023:F2{a}':co for a,co in zip('ABCDEFGH',rxy)})
 items('frontiers.pdf',353,(730,528),{'Li2026:F3a':(27,45,352,158),'Li2026:F3b':(397,43,718,153),'Li2026:F3c':(27,313,352,416),'Li2026:F3d':(397,308,718,421)})
 items('frontiers.pdf',361,(567,690),{'Li2026:F4b':(305,57,549,163),'Li2026:F4c':(25,279,265,376),'Li2026:F4d':(305,280,550,384),'Li2026:F4e':(26,522,266,602),'Li2026:F4f':(304,520,550,606)})
 items('frontiers.pdf',377,(600,690),{'Li2026:F6c':(28,278,284,399),'Li2026:F6d':(331,279,583,398),'Li2026:F6e':(29,487,284,615),'Li2026:F6f':(329,487,582,617)})
 assets={n:(x, prep(x), prep(x,True),context) for n,x,context in L}
 features={n:(kp(a),kp(b)) for n,(_,a,b,_) in assets.items()}
 whole=[]
 for a,b in itertools.combinations(assets,2):
  (_,x,xf,_),(_,y,yf,_)=assets[a],assets[b]
  p,q=features[a];r,s=features[b]
  ms=[compare(x,y,p,r), compare(xf,y,q,r), compare(y,x,r,p), compare(yf,x,s,p)]
  hi=max(ms,key=lambda v:(v[1],v[2] if v[2] is not None else -2))
  whole.append([a,b,*hi])
 original,x,_,_=assets['Li2026:F3a']
 crop=(original[9:-14,27:-41])[:,::-1]
 crop=cv.convertScaleAbs(crop,alpha=.85,beta=9)
 out=cv.imdecode(cv.imencode('.jpg',crop,[cv.IMWRITE_JPEG_QUALITY,74])[1],cv.IMREAD_COLOR)
 y=prep(out,True); pos=compare(x,y,features['Li2026:F3a'][0],kp(y))
 return assets,whole,pos

def imagenet(c):
 p=page(c,'mcc2018.pdf',2)+page(c,'mcc2018.pdf',3)
 assert re.search(r'Figure 1 .*?HE, ×100',p,re.S) and re.search(r'Figure 2 .*?HE, ×100',p,re.S)
 assert re.search(r'Figure 3 .*?HE, ×400',p,re.S) and re.search(r'Figure 4 .*?HE, ×400',p,re.S)
 assert '2个/10HPF(图3，4)' in strip(p)
 j=page(c,'frontiers.pdf',8)
 assert all(k in strip(j) for k in ('4xHEimage','40xHEstaining','same','differentmicroscopic'))
 bars=dig(c/'frontiers.pdf')
 assert sum(z['label_manual_native']=='100 mm' for k,v in bars.items() for z in v['panels'].values())==12
 lo,hi=[bars['Fig6']['panels'][v]['bar_near_black_run']['length_px'] for v in ('c','d')]
 assert lo>255 and hi>255
 a,p,pos=scans(c)
 select=[m for m in p if m[3]>=14 and m[4] is not None and m[4]>=.59]
 key={tuple(r[:2]):r for r in select}
 assert key[('Wang2018:F1','Wang2018:F2')][3]>=110 and key[('Wang2018:F3','Wang2018:F4')][3]>=45
 assert pos[1]>=100 and pos[2]>=.9
 panels={k:v[-1] for k,v in a.items()}
 def verify_ov(a,b):
  _,x,xf,ax=a;_,y,yf,bx=b
  directions=[(x,y,'a_to_b'),(xf,y,'a_hflip_to_b'),(y,x,'b_to_a'),(yf,x,'b_hflip_to_a')]
  p=max([(compare(w,v,kp(w),kp(v)),w,v,tag) for w,v,tag in directions],key=lambda u:(u[0][1],u[0][2] or -2))
  vals,s,t,tag=p
  _,n,r,A=vals
  big=cv.warpAffine(np.ones_like(s),np.asarray(A),(t.shape[1],t.shape[0]))
  ss=cv.invertAffineTransform(np.asarray(A))
  a2=cv.warpAffine(np.ones_like(t),ss,(s.shape[1],s.shape[0]))
  return {'direction':tag,'matches':vals[0],'inliers':n,'highpass_r':r,'source_overlap_fraction':q(np.mean(a2>0)),'target_overlap_fraction':q(np.mean(big>0)),
          'grid_scale':q(math.hypot(A[0][0],A[1][0]))}
 hit={','.join(k):verify_ov(a[k[0]],a[k[1]]) for k in key}
 return {'units':bars,'Fig6_low_vs_high_spacing_mm_per_pixel_ratio_using_printed_labels':q(100*lo/hi),
   'image_search':{'number_of_pathology_panels':len(a),'number_of_unordered_panel_pairs':len(p),'panel_native_xyxy_crop_bounds':panels,
      'passing_pairs_overlap':hit,'top12_screen_scores':[row[:5] for row in sorted(p,key=lambda v:(v[3],v[4] or -2),reverse=True)[:12]],
      'synthetic_original_crop_hflip_jpeg_positive_control':pos[:3],
      'thresholds':{'sift_ratio':.75,'affine_RANSAC_pixels':2.3,'min_inliers':14,'min_highpass_r':.59}}}

def main():
 p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=Path('merkel-cache'));p.add_argument('--offline',action='store_true');p.add_argument('--out',type=Path,default=Path('results.json'));a=p.parse_args()
 d=json.loads((HERE/'sources.json').read_text())
 a.cache.mkdir(parents=True,exist_ok=True)
 for s in d['sources']:
  p=a.cache/s['file']
  if not p.is_file() and not a.offline:
   subprocess.run(['curl','-fLsS','--max-time','240','--retry','2','-A','Mozilla/5.0',s['download'],'-o',str(p)],check=True)
  assert p.is_file(),p
  if 'raw_sha256' in s:assert sha256(p.read_bytes()).hexdigest()==s['raw_sha256'],p
 sn=song(a.cache); j={'round':76,'Ren2023_domestic_original':ren(a.cache),'Song2012_original':sn,'Li2026_SupplementaryTable1_vs_Song2012':supplement(a.cache,sn),'Li2026_AJCC_table':stages(a.cache),'Wang2018_Li2026_native_images':imagenet(a.cache)}
 a.out.write_text(json.dumps(j,ensure_ascii=False,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':main()
