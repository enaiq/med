#!/usr/bin/env python3
"""Reconstruct published human-only aggregate tables and tissue provenance."""
import argparse, collections, hashlib, json, math, re, subprocess, unicodedata
from pathlib import Path
from itertools import combinations
from lxml import etree,html
HERE=Path(__file__).resolve().parent
def t(x):return ' '.join(''.join(x.itertext()).split())
def un(x):return unicodedata.normalize('NFKC',x).replace('−','-').replace('–','-').replace('‐','-')
def sq(x):return re.sub(r'\s+','',un(x))
def val(a):return float(un(a))
def f(a):return round(float(a),12)
def pval(z):return math.erfc(abs(z)/math.sqrt(2))
def tex(c,n,p):return subprocess.run(['pdftotext','-layout','-f',str(p),'-l',str(p),str(c/n),'-'],check=True,capture_output=True).stdout.decode()
def xml(c,k):return etree.parse(str(c/k))
def table(x,k,kind='tbody'):return [[t(b) for b in r.xpath('./td|./th')] for r in x.xpath(f'.//table-wrap[@id="{k}"]/table/{kind}/tr')]
def den(n,s,up):
 v=float(s);k=len(s.partition('.')[2]);w=.5*10**-k
 return [i for i in range(max(1,n),up+1) if v-w<=100*n/i<v+w]
def sh(s):return hashlib.sha256(s).hexdigest()
def rangefmt(s):
 s=un(s);h=.5*10**-len(s.partition('.')[2]);x=float(s)
 return x-h,x+h
def interval_overlap(a,b):return min(a[1],b[1])>=max(a[0],b[0])
def zp_range(s):
 a,b=rangefmt(s);z0,z1=(0,max(abs(a),abs(b))) if a*b<=0 else sorted([abs(a),abs(b)])
 return [f(pval(z1)),f(pval(z0))]
def logor_z(printed_or,printed_se):
 o=rangefmt(printed_or);s=rangefmt(printed_se)
 return sorted(f(math.log(v)*v/u) for v in o for u in s if u>0)[::3]
def hasrow(p,parts):
 return re.search(r'\s+'.join(re.escape(un(s)) for s in parts),un(p)) is not None

def brain(c):
 e=xml(c,'PMC12233506.1.xml');pdf={i:tex(c,'PMC12233506.1.pdf',i) for i in range(2,12)}
 raw='\n'.join(pdf.values());auto=' '.join(t(p) for p in e.xpath('.//body//p'))
 assert all(w in auto for w in ('brains from 695 cases','Eighty-three cases were excluded','two cases were excluded','610 cases were included'))
 assert 'Supplementary Fig. 1 Flow chart' in tex(c,'brain25-s1.pdf',1)
 T=table(e,'awaf039-T1'); keys={'Total':'cohort','bLBD':'brainstem-predominant','lLBD':'limbic','nLBD':'neocortical','aLBD':'amygdala'}
 # Main breakdown uses the first "Total" row (later Total is LATE-NC).
 names=['male','APOE-e2','APOE-e4','MCI','dementia']
 get=lambda k:next(q for q in T if q[0]==k)
 group={}
 for k,v in keys.items():
  w=get(k);n=int(w[1]);d={}
  assert re.search(re.escape(k)+r'\s+'+str(n)+r'\s+'+re.escape(w[2].split(' ')[0]),raw,re.I),w
  for nm,s in zip(names,[w[2],*w[4:8]]):
   m=re.match(r'(\d+)[ab]?\s*\(([0-9.]+)\)',s);a=int(m[1]);b=m[2]
   d[nm]={'count':a,'printed_pct':float(b),'table_n_pct':f(100*a/n),'available_integer_denominators_near_header':den(a,b,n+4)}
  group[v]={'table_n':n,'rates':d}
 all_g=group['cohort']['rates'];assert all_g['male']['available_integer_denominators_near_header']==[612]
 assert all_g['APOE-e2']['available_integer_denominators_near_header']==[609] and all_g['APOE-e4']['available_integer_denominators_near_header']==[609]
 for v,n,metrics in [('brainstem-predominant',65,['male','APOE-e2','dementia']),('limbic',17,['APOE-e2','APOE-e4','MCI'])]:
  assert all(group[v]['rates'][m]['available_integer_denominators_near_header']==[n] for m in metrics)
 assert group['brainstem-predominant']['rates']['APOE-e4']['available_integer_denominators_near_header']==[64]
 assert group['limbic']['rates']['male']['available_integer_denominators_near_header']==[16]
 lbdn=[group[k]['table_n'] for k in ('brainstem-predominant','limbic','neocortical','amygdala')]
 assert lbdn==[64,16,33,7] and sum(lbdn)==120
 x=table(e,'awaf039-T2');h=table(e,'awaf039-T2','thead')[0][1:]; sex=next(i for i,r in enumerate(x) if r[0]=='Sex')
 d={}
 for j,k in enumerate(h,1):
  orv,se,z,p=(x[sex+i][j] for i in range(1,5))
  zz=zp_range(z)
  d[k]={'OR':orv,'SE_on_OR_scale':se,'z':z,'printed_P':p,'z_two_sided_P':f(pval(val(z))),'P_bounds_from_z_display':zz,'delta_z_bounds_from_OR_SE':logor_z(orv,se)}
 assert d['CAA']['printed_P']=='0.038' and d['CAA']['z']=='−0.96' and d['CAA']['P_bounds_from_z_display'][0]>.33
 assert hasrow(raw,('z','−2.05','0.94','−0.90','2.13','0.64','−0.31','−0.96','−0.31'))
 assert hasrow(raw,('P-value','0.041','0.345','0.368','0.033','0.524','0.758','0.038','0.759'))
 h={}
 for k in ['awaf039-T3','awaf039-T4']:
  z=table(e,k)
  for r in z:
   if r[0] not in ('Age at death','ARTAG','nLBD'):continue
   name,O,S,L,U,Z,P=r
   if len(r)<7 or not hasrow(raw,r):raise AssertionError((k,r))
   d1,d2=logor_z(O,S);orr,sig=map(val,(O,S));zz=val(Z)
   h[(k+' '+name)]={'published':{'OR':O,'SE':S,'CI':[L,U],'z':Z,'P':P},
      'logOR_z_bounds_from_delta_se':(d1,d2),'z_rounding_bounds':rangefmt(Z),
      'printed_compatible_delta_z':interval_overlap((d1,d2),rangefmt(Z)),
      'both_limits_ordered_and_include_OR':val(L)<=orr<=val(U),
      'OR_scale_SE_implied_by_printed_z':f(orr*math.log(orr)/zz),
      'CI_from_printed_OR_and_delta_SE':[f(math.exp(math.log(orr)-1.95996398454*sig/orr)),f(math.exp(math.log(orr)+1.95996398454*sig/orr))]}
 for k in ('awaf039-T3 Age at death','awaf039-T4 Age at death'):
  assert not h[k]['printed_compatible_delta_z']
 assert not h['awaf039-T3 ARTAG']['both_limits_ordered_and_include_OR']
 return {'flow':{'gathered':695,'removed_incomplete_pathology':83,'intermediate_arithmetic_n':612,'removed_clinical':2,'analysis_n':610},
  'Table1_groups':group,'LBD_subtype_total':sum(lbdn),'synucleinopathies_including_MSA':sum(lbdn)+4,
  'Table2_sex_rows':d,'Table3_4_selected_Wald_checks':h}

def wiley(c):
 d=xml(c,'PMC11782840.1.xml'); b=xml(c,'congabstract-pubmed.xml')
 doi=b.xpath('//ArticleId[@IdType="doi"]/text()');assert '10.3233/JAD-201548' in doi
 a=' '.join(t(k) for k in b.xpath('//AbstractText'))
 assert all(x in sq(a) for x in ['12%(21in180)','81%(17in21)','62%(13in21)'])
 p=next(i for i in d.xpath('.//body//p') if 'without reporting any mixed pathology results' in t(i))
 assert all(z in t(p) for z in ('21 out of 180','without reporting any mixed pathology results'))
 rr=[x.get('rid') for x in p.xpath('./xref[@ref-type="bibr"]')]
 ref=d.xpath('.//ref[@id="'+rr[-1]+'"]')[0]
 assert all(w in t(ref) for w in ('Cong','Significant overlap','180') if w!='180')
 bl=[tex(c,'PMC11782840.1.pdf',i) for i in (1,2,3)]
 pdfcue=sq(''.join(bl)); assert 'withoutreportinganymixed' in pdfcue and 'pathologyresults' in pdfcue
 rows=table(d,'alz14369-tbl-0002');w=next(x for x in rows if x[0]=='LBD');r=next(x for x in rows if x[0]=='ADNC')
 assert w[1]=='149' and w[4]=='100 (67)' and r[5]=='100 (18)'
 assert any('Additionally, 82 subjects' in t(z) for z in d.xpath('.//body//p'))
 h=table(d,'alz14369-tbl-0001')
 assert [int(re.match(r'\d+',x[6])[0]) for x in h]==[1,3,10,28,62,45,149]
 return {'Cong_2021_primary_published_abstract':{'n':180,'LRP_n':21,'LRP_with_AD_pathology_n':17,'LRP_with_both_intermediate_high_neuropathologies_n':13},
         'Wiley_published_reference_10':t(ref), 'Wiley_summary':{'all_brains':1142,'LBD_n':149,'LBD_with_ADNC_n':100,'ADNC_n':546,'LBD_with_ADNC_and_CVD_n':82}}

def parse_soft(c,fn):
 out=[]; mt=[];s=None
 for line in (c/fn).read_text(encoding='utf-8').splitlines():
  if line.startswith('^SAMPLE = '):
   s={};out.append(s)
  elif line.startswith('!Series_'):
   mt.append(line)
  elif s is not None and line.startswith('!Sample_'):
   k,sep,v=line.partition(' = ')
   if sep:s.setdefault(k,[]).append(v)
 return out,mt

def gao(c):
 x=xml(c,'PMC12457948.1.xml');low=xml(c,'low2021.xml');fe=xml(c,'feleke2021.xml')
 rx=x.xpath('.//ref[@id="alz70730-bib-0054"]')[0]; ref=t(rx)
 assert '10.1111/bpa.12917' in ref
 body=' '.join(t(p) for p in x.xpath('.//body//p') if 'parietal' in t(p) and 'transcript' in t(p))
 assert 'parietal cortex of 12 DLB and 9 control' in body
 methods=' '.join(t(q) for q in x.xpath('.//body//p') if 'GSE150696' in t(q) and 'prefrontal cortex' in t(q))
 assert 'Bulk RNA-seq data' in un(methods) and 'prefrontal cortex of 9 control' in methods
 methodspdf=tex(c,'PMC12457948.1.pdf',8)
 assert 'Bulk RNA-seq data were obtained' in methodspdf and 'the prefrontal cortex of 9 control' in methodspdf
 fig=next(t(p) for p in x.xpath('//fig[@id="alz70730-fig-0002"]/caption'))
 assert 'parietal brain region (cortex BA9)' in fig and 'anterior cingulate gyrus' in fig
 assert 'parietal brain region (cortex BA9)' in un(tex(c,'PMC12457948.1.pdf',13)+tex(c,'PMC12457948.1.pdf',14))
 l=' '.join(t(p) for p in low.xpath('.//body//p') if ('BA9' in t(p) or 'GSE150696' in t(p)))
 assert 'dorsolateral/medial prefrontal cortex' in l and '9 CTRL, 9 AD, 12 DLB, and 12 PDD' in l and 'GSE150696' in l
 t2=' '.join(t(p) for p in fe.xpath('.//body//p') if 'anterior cingulate' in t(p))
 assert 'anterior cingulate' in t2
 _,m=parse_soft(c,'GSE150696-series.soft')
 mm=' '.join(m)
 ns=[z for z in m if z.startswith('!Series_sample_id = ')]
 design=next(z for z in m if z.startswith('!Series_overall_design = '))
 ds={q:int(n) for n,q in re.findall(r'(\d+)\s*(CTRL|AD|DLB|PDD)\b',design)}
 assert len(ns)==42 and len(set(ns))==42 and ds=={'CTRL':9,'AD':9,'DLB':12,'PDD':12}
 assert 'prefrontal cortex (BA9)' in mm and 'Affymetrix Human Transcriptome Array 2.0' in mm
 _,meta=parse_soft(c,'GSE178146-series.soft')
 plans=' '.join(meta)
 records=[z for z in meta if z.startswith('!Series_sample_id = ')]
 datum={'series_sample_records':len(records),'description_is_anterior_cingulate':any('anterior cingulate' in r.lower() for r in meta),
        'published_individuals_and_groups':{'CTRL':7,'PD':7,'PDD':7,'DLB':7}}
 assert datum['description_is_anterior_cingulate'] and '28 individuals' in plans and 'n = 7 per group' in plans
 return {'source_54_Low2021_exact_article_doi':'10.1111/bpa.12917',
       'Gao_methods_2_6_1':{'region':'prefrontal cortex','technology_label':'bulk RNA-seq'},
       'Gao_figure2CD':{'label':'parietal cortex (BA9)','DLB':12,'control':9},'GSE150696':{'sample_count':len(ns),'labels':dict(ds),'source_region':'prefrontal cortex (BA9)','platform':'Affymetrix Human Transcriptome Array 2.0'},'Feleke_positive_control_GSE178146':datum}

# Optional exploratory forensic screen, separate from all confirmatory metadata/statistic findings.
# Coordinates are local to the full published figure, and use panel-grid row aliases only.
def image_screen(c):
 import cv2 as cv,numpy as np,fitz,itertools
 from PIL import Image
 from io import BytesIO
 cv.setNumThreads(1);cv.setRNGSeed(945)
 def extract(c):
  d=fitz.open(c/'PMC12457948.1.pdf')
  z={}
  for ref,nm,wh,xx,ya,yb in [
    (64,'F1',(855,840),[(245,331),(678,764)],[(41,'A'),(103,'B'),(185,'C1'),(247,'C2'),(313,'D1'),(375,'D2'),(454,'E1'),(517,'E2'),(583,'F1'),(646,'F2'),(710,'G1'),(775,'G2')],[(41,'A'),(103,'B'),(188,'C'),(250,'D'),(329,'E1'),(392,'E2'),(460,'F1'),(521,'F2'),(585,'G1'),(649,'G2')]),
    (102,'F2',(727,840),[(213,287),(577,649)],[(24,'H'),(78,'I'),(137,'A'),(188,'B'),(246,'C'),(299,'D'),(360,'E'),(413,'F'),(467,'G')],[(24,'H'),(78,'I'),(137,'A'),(188,'B'),(246,'C'),(299,'D'),(360,'E'),(413,'F'),(467,'G')])]:
   im=np.asarray(Image.open(BytesIO(d.extract_image(ref)['image'])).convert('RGB'))
   H,W=im.shape[:2]
   for i,(lx,ry) in enumerate(zip(xx,(ya,yb))):
    for y,key in ry:
     aa=(lx[0]+4,y+4,lx[1]-4,y+(55 if nm=='F1' else 46))
     x0,y0,x1,y1=[round(v*p/u) for v,p,u in zip(aa,(W,H,W,H),wh+wh)]
     # Only nuclear channel; exclude red/green stain-specific biology and margins.
     q=im[y0:y1,x0:x1,2].copy()
     z[f'{nm}{chr(65+i)}_{key}']=[q,(ref,(x0,y0,x1,y1))]
     if i==0 and key=='A' and nm=='F1':
      k0,k1=[round(v*W/wh[0]) for v in (338,417)]
      m=im[y0:y1,k0:k1,2].copy()
      pos=(q,m)
  return z,pos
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
 def screen(c):
  d,(x,y)=extract(c)
  def prep(p):
   z=180/max(p.shape)
   q=cv.resize(p,None,fx=z,fy=z,interpolation=cv.INTER_AREA)
   return cv.createCLAHE(1.7,(5,5)).apply(q)
  x,y=map(prep,(x,y)); pc=compare(x,y,kp(x),kp(y))
  a={k:(prep(x),prep(x[:,::-1])) for k,(x,p) in d.items()}
  b={k:(kp(x),kp(y)) for k,(x,y) in a.items()}
  r=[]
  for k,l in itertools.combinations(a,2):
   z=[compare(a[k][0],a[l][0],b[k][0],b[l][0]),
      compare(a[k][1],a[l][0],b[k][1],b[l][0])]
   best=max(z,key=lambda v:(v[1],v[2] or -2))
   r.append([k,l,*best])
  return {'panel_layout':{k:x[-1] for k,x in d.items()},'panels':len(d),'pairs':len(r),'actual_matched_DAPI_vs_merge_blue_positive_control':pc,
          'pass_pairs':[q for q in r if q[3]>=12 and q[4]>=.58],
          'largest_mesh_scores':sorted(r,key=lambda q:(q[3],q[4] or -2),reverse=True)[:12]}
 return screen(c)

def cma(c):
 e=html.parse(str(c/'pla2025.html'))
 p=[' '.join(i.split()) for i in e.xpath('//meta[@name="DC.description"]/@content')]
 z=next(i for i in p if '很可能的DLB患者' in i)
 assert '共收集11例DLB患者' in z and '随访' in z and '正电子发射断层成像' in z
 return {'probable_clinical_DLB_participants':11,'criterion_as_published':'probable clinical DLB (imaging follow-up)'}

def main():
 ap=argparse.ArgumentParser(__doc__)
 ap.add_argument('--cache',type=Path,default=Path('.dlb-cache'));ap.add_argument('--offline',action='store_true')
 ap.add_argument('--out',type=Path);ap.add_argument('--image',action='store_true')
 p=ap.parse_args();c=p.cache;c.mkdir(exist_ok=True,parents=True)
 for rec in json.loads((HERE/'sources.json').read_text())['sources']:
  q=c/rec['file']
  if not q.exists():
   if p.offline: raise FileNotFoundError(q)
   tmp=q.with_suffix(q.suffix+'.download')
   subprocess.run(['curl','-fLsS','--retry','2','--max-time','90',rec['download'],'-o',str(tmp)],check=True)
   tmp.replace(q)
  if rec['immutable'] and sh(q.read_bytes())!=rec['sha256_at_retrieval']:raise ValueError(f'Versioned file did not match retrieved digest: {q}')
 result={'Brain_Chinese_autopsy_610':brain(c),'AD_Chinese_six_bank_1142':wiley(c),'Gao_human_BA9_region':gao(c),'CMA_clinical_unit_control':cma(c)}
 if p.image:result['image_screen_exploratory']=image_screen(c)
 s=json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2)+'\n'
 if p.out:p.out.write_text(s)
 else:print(s,end='')
if __name__=='__main__':main()
