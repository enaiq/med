#!/usr/bin/env python3
"""Audit published aggregates, public specimen metadata, and native pathology images."""
import argparse, csv, gzip, hashlib, itertools, json, math, re, subprocess
from collections import Counter
from io import BytesIO
from PIL import Image
from pathlib import Path
from lxml import etree, html
import cv2 as cv
import fitz
import numpy as np
from scipy import stats

HERE=Path(__file__).resolve().parent
def txt(n):return ' '.join(''.join(n.itertext()).split())
def rows(t):return [[txt(x) for x in r] for r in t]
def fmt(x):return round(float(x),12)
def page(c,fn,n):
 return subprocess.run(['pdftotext','-layout','-f',str(n),'-l',str(n),str(c/fn),'-'],capture_output=True,check=True).stdout.decode()
def xc(c,p):return etree.parse(str(c/(p+'.1.xml')))
def tab(e,k):return rows(e.xpath(f'.//table-wrap[@id="{k}"]/table/tbody/tr'))
def has_table(dom,q):
 return min([t for t in dom.xpath('//table') if all(s in txt(t) for s in q)],key=lambda t:len(txt(t)))
def p_rounding_interval(s):
 if s.startswith('<'):return 0.0,float(s[1:]),'<'
 d=len(s.split('.')[1]);x=float(s);h=.5*10**-d
 return x-h,x+h,'='
def contains(a,b):
 return max(a[0],b[0])<=min(a[1],b[1])
def phi_p(w):return float(stats.chi2.sf(w,1))
def xia(c):
 n='xiamen196.pdf';p={i:page(c,n,i) for i in (3,4,5)}
 d=html.parse(str(c/'xiamen196.html')); t=has_table(d,('Wald','12.85','7.45~39.73'))
 rr=rows(t.xpath('.//tr'))
 # Confirm each numerical row against the corresponding printed PDF line.
 result={}
 for id,b,s,w,o,ci,p_text in rr[1:]:
  if not b:continue
  l,u=ci.split('~'); expr=r'(?m)^.*?\b'+r'\s+'.join(re.escape(a) for a in (b,s,w,o,l))+r'\s*[～~]\s*'+re.escape(u)+r'\s+'+re.escape(p_text)+r'\s*$'
  assert re.search(expr,p[5]),(id,expr)
  b,s,w,o,l,u=map(float,(b,s,w,o,l,u));dose=.005
  beta_range=(b-dose,b+dose); se_range=(s-dose,s+dose)
  z=stats.norm.ppf(.975)
  wh=(w-dose,w+dose); wp=[phi_p(wh[1]),phi_p(wh[0])]
  derived_w=[(beta_range[0]/se_range[1])**2,(beta_range[1]/se_range[0])**2]
  derived_or=[math.exp(beta_range[0]),math.exp(beta_range[1])]
  ci_lo=[math.exp(beta_range[0]-z*se_range[1]),math.exp(beta_range[1]-z*se_range[0])]
  ci_hi=[math.exp(beta_range[0]+z*se_range[0]),math.exp(beta_range[1]+z*se_range[1])]
  pp,qq,op=p_rounding_interval(p_text)
  result[id]={'published':{'beta':b,'se':s,'wald':w,'odds_ratio':o,'CI':[l,u],'P':p_text},
      'same_wald_df1_recomputed_p':fmt(phi_p(w)),'wald_P_bounds_with_display_rounding':list(map(fmt,wp)),
      'p_matches_printed_with_rounding':contains(wp,(pp,qq)),
      'exp_beta_OR_matches_with_rounding':contains(derived_or,(o-dose,o+dose)),
      'beta_se_Wald_matches_with_rounding':contains(derived_w,wh),
      'standard_same_wald_CI_from_beta_se':[fmt(math.exp(b-z*s)),fmt(math.exp(b+z*s))],
      'printed_CI_is_compatible':contains(ci_lo,(l-dose,l+dose)) and contains(ci_hi,(u-dose,u+dose))}
 assert len(result)==10 and all(row['beta_se_Wald_matches_with_rounding'] for row in result.values())
 assert [k for k,v in result.items() if not v['exp_beta_OR_matches_with_rounding']]==['淋巴结转移']
 assert sum(row['p_matches_printed_with_rounding'] for row in result.values())==0
 sig_flips=[k for k,v in result.items() if v['wald_P_bounds_with_display_rounding'][0]>.05 and p_rounding_interval(v['published']['P'])[1]<.05]
 assert sig_flips==['脉管癌栓','癌结节','癌结节直径','1枚','3枚']
 q=has_table(d,('癌结节数量','67.60','1.15±0.17'))
 v=rows(q.xpath('.//tr'))
 a=next(i for i,x in enumerate(v) if len(x)>5 and x[5]=='癌结节')
 observed=[[int(x[6]),int(x[7])] for x in v[a+1:a+3]]
 i=next(i for i,x in enumerate(v) if len(x)>5 and x[5].startswith('癌结节数量'))
 z0=[(a,int(b),int(c)) for a,b,c in [v[i+1][5:8]]+[x[-3:] for x in v[i+2:i+5]]]
 assert [t[0] for t in z0]==['0','1','2','3'] and observed==[[33,17],[13,133]]
 assert re.search(r'33\s+17',p[4]) and re.search(r'13\s+133',p[4]) and all(re.search(rf'{a}\s+{b}',p[4]) for _,a,b in z0)
 assert [sum(x[j] for x in z0[1:]) for j in (1,2)]==observed[0] and list(z0[0][1:])==observed[1]
 matrix=[[1,int(j>0),int(j==1),int(j==2),int(j==3)] for j in range(4)]
 null=[0,1,-1,-1,-1]
 assert np.array_equal(np.asarray(matrix)@np.asarray(null),[0,0,0,0])
 run=dict(variables=['intercept','hasTD','one','two','printed_three_category'],
            patterns_by_count_category=matrix,rank=int(np.linalg.matrix_rank(matrix)),null_vector=null,
            count_by_category_and_outcome=[list(x) for x in z0],binary_TD_count_by_outcome=observed)
 ori=re.sub(r'\s+','',p[3]+p[4])
 assert all(k in ori for k in ('0.667','0.941','1.1cm','11例','22例','1.15±0.17','0.77±0.20','4.28'))
 roc=dict(TD_subset={'TP':22,'FP':1,'FN':11,'TN':16,'sensitivity':fmt(22/33),'specificity':fmt(16/17)},
            whole_cohort_if_TD_absent_called_below_threshold={'sensitivity':fmt(22/46),'specificity':fmt(149/150)},original_Fig1_digitization=roc_digit(c,n))
 sem=lambda a,b:math.sqrt(a*a/33+b*b/17)
 sepool=lambda a,b:math.sqrt(((32*a*a+16*b*b)/48)*(1/33+1/17))
 t_abs_range=lambda f:[fmt((.38-.01)/f(.175,.205)),fmt((.38+.01)/f(.165,.195))]
 ttest={k:t_abs_range(f) for k,f in [('Student',sepool),('Welch',sem)]}
 assert all(z[0]>4.285 for z in ttest.values())
 observed_chi=float(stats.chi2_contingency(observed,correction=False).statistic)
 assert abs(observed_chi-67.60)<.01
 return dict(Table3=result,nominal_p_classification_switch_rows=sig_flips,model_design_if_single_model=run,TD_ROC_at_1p1_cm=roc,Table2_reference_Pearson_Hepatic_vs_TD=fmt(observed_chi),conditional_diameter_T_test={'printed':4.28,'n':[33,17],'abs_t_bounds_allow_rounding':ttest})

def roc_digit(c,name):
 f=fitz.open(c/name)
 i=16;p=f[4];assert len(p.get_image_rects(i))==1
 x=np.asarray(Image.open(BytesIO(f.extract_image(i)['image'])).convert('RGB')).astype('int16');f.close()
 assert x.shape==(818,827,3)
 a,b,lo,hi=110,798,30,720
 m=(x[:,:,2]-x[:,:,1]>42)&(x[:,:,2]-x[:,:,0]>51)
 g={i:float(np.median(np.where(m[lo:hi+1,i])[0]+lo)) for i in range(a,b+1) if m[lo:hi+1,i].any()}
 first,last=min(g),max(g)
 for j in range(a,first):g[j]=g[first]
 for j in range(last+1,b+1):g[j]=lo
 u=np.array(sorted(g));v=np.array([(hi-g[int(j)])/(hi-lo) for j in u])
 auc=np.sum(np.diff(u)*(v[:-1]+v[1:])/2)/(b-a)
 dx=[j for j in range(142,158) if np.count_nonzero(m[200:480,j])>=120]
 h=round(float(np.median(dx)));yy=np.where(m[200:480,h])[0]+200
 point=[(h-a)/(b-a),(hi-int(min(yy)))/(hi-lo)]
 assert abs(auc-.764)<.002 and abs(point[0]-1/17)<.01 and abs(point[1]-22/33)<.01
 return dict(page=5,pdf_xref=16,native_size=[827,818],box=[a,lo,b,hi],trapezoidal_AUC=fmt(auc),blue_threshold_knee_FPR_TPR=list(map(fmt,point)),colored_line_first_last_x=[first,last])

def wald_ci(hr,L,U,display_half=.005):
 k=stats.norm.ppf(.975)
 u=display_half
 se=(math.log(U)-math.log(L))/(2*k)
 lowse=(math.log(U-u)-math.log(L+u))/(2*k)
 highse=(math.log(U+u)-math.log(L-u))/(2*k)
 pp=float(2*stats.norm.sf(abs(math.log(hr))/se));pr=[float(2*stats.norm.sf(math.log(hr+u)/lowse)),float(2*stats.norm.sf(math.log(hr-u)/highse))]
 return {'HR':hr,'CI':[L,U],'implied_p':pp,'conservative_p_bounds_for_display_rounding':pr,'geometric_midpoint':math.sqrt(L*U)}

def pu(c):
 s='PMC9167180';a=xc(c,s); t=tab(a,'Tab1');g=tab(a,'Tab3')
 pdf={i:page(c,s+'.1.pdf',i) for i in (2,3,4,6,8)}
 assert re.search(r'lymph node metastases or missing nodal data\s*\(n\s*=\s*1727\)',pdf[2])
 assert '1727 Patients without regional lymph' in pdf[3]
 assert re.search(r'N1c\s+54 \(5\.000\)\s+0 \(0\.000\)\s+54 \(22\.881\)',pdf[4])
 h={v[0]:[int(re.match(r'\d+',x)[0]) for x in v[1:4]] for v in t if v[0] in ('N1a','N1b','N1c','N2a','N2b')}
 x=[int(v[1]) for v in g]
 assert x==[627,255,67] and sum(x)==949 and sum(i[0] for i in h.values())==1080
 assert all(re.search(rf'\b{a}\s+{b}',pdf[8]) for a,b in zip(x,[r[2].split('(')[0] for r in g]))
 assert any('1–3 tumor deposits' in txt(p) and 'patients with original N1 stage were divided' in txt(p) for p in a.xpath('.//body//p'))
 n_a_b=h['N1a'][0]+h['N1b'][0];n_c=h['N1c'][0];n2=h['N2a'][0]+h['N2b'][0];n_n1=x[0]+x[2]
 assert n_a_b==691 and n_c==54 and n2==335 and n_n1==694
 fig=[(687,'77.2','73.8-79.6'),(335,'62.3','58.5-68.1'),(58,'61.4','57.2-65.1')]
 assert all(re.search(rf'\b{i}\s+{re.escape(j)}\s+{re.escape(k)}',pdf[6]) for i,j,k in fig)
 assert all(re.search(y,pdf[6]) for y in (r'687\s+597\s+537\s+448',r'335\s+256\s+206\s+157',r'58\s+44\s+35\s+27'))
 fig_n=[r[0] for r in fig]
 t2=tab(a,'Tab2')
 b2=[r for r in t2 if r[0].casefold() in {s[0].casefold() for s in g}]
 assert len(b2)==3 and [round(float(s[1].split()[0]),1) for s in b2]==[float(t[1]) for t in fig]
 assert b2[1][2]==g[1][3] and b2[2][2]==g[2][3]
 vals=[]
 for j in (3,5,7):
  hr,L,U=map(float,re.findall(r'\d+\.\d+',g[1][j])); stat=wald_ci(hr,L,U); p=g[1][j+1].replace(' ','')
  pl,ph,_=p_rounding_interval(p);stat['reported_P']=p
  stat['matches']=contains(stat['conservative_p_bounds_for_display_rounding'],(pl,ph))
  vals.append(stat)
 assert [q['matches'] for q in vals]==[True,False,False]
 return dict(N_stage_Table1=h,authors_screening_exclusion_n=1727,Table3_counts=x,Table3_total=sum(x),Figure2D_labels_and_zero_month_risk_set=fig_n,Figure2D_all_baseline_N1_in_first_last_group=fig_n[0]+fig_n[2],Table3_minus_Figure2D=[i-j for i,j in zip(x,fig_n)],Table2_Fig2D_RFS_aligned_and_Table2_Table3_Model1_HR_match=True,baseline_1080_less_Table3=1080-sum(x),
   baseline_N1a_b=n_a_b,baseline_N1c=n_c,Table3_original_N1_groups_population=n_n1,conditional_minimum_N1c_in_normal_original_N1_subgroups=max(0,n_n1-n_a_b),N2_baseline_335_vs_Table3_255=n2-x[1],Table3_N2_no_restaging_Wald=vals)

def wj(c):
 n='PMC9516655';a=xc(c,n);h=tab(a,'T5')
 pdf=page(c,n+'.1.pdf',10);p=page(c,n+'.1.pdf',5)
 assert re.search(r'N1a/b\s+18077\s+752\s+18820',pdf)
 assert re.search(r'78\.5%.*vs\s+63\.2%',p)
 assert h[0]==['N1a/b','18077','752','18820'] and h[1]==['N1c','1003','133','1136'] and h[2]==['Total','19080','885','19965']
 seq=[txt(q) for q in a.xpath('.//body//p') if 'There were 19965' in txt(q)][0]
 assert re.search(r'lower 3.year OS rate .*?78\.5%.*?vs 63\.2%.*?respectively',seq) and 'initially staged as N2 (63.2%' in seq
 return dict(Table5_printed_row_totals=[18820,1136],Table5_computed_row_totals=[18077+752,1003+133],Table5_column_totals=[18077+1003,752+133],root_total=19965,
  OS_pair_comparator_order_text=['restaged N2','remain N1'],OS_pair_reported_percent_in_text_order=[78.5,63.2],later_restatement_restaged_N2_pct=63.2,sample_size_SEER=103755)

def geo(c):
 v=gzip.decompress((c/'GSE299737_family.soft.gz').read_bytes()).decode()
 h=list(csv.DictReader((c/'ena1276338.tsv').read_text().splitlines(),delimiter='\t'))
 sec=v.split('^SAMPLE = ')[1:];assert len(sec)==11
 cnt=Counter();labels=Counter();pr={}
 for x in sec:
  k=re.search(r'!Sample_title = (.+?)\s*([123])\s*$',x,re.M)
  l=re.search(r'!Sample_relation = SRA: .*?(SRX\d+)',x)[1];b=re.search(r'!Sample_relation = BioSample: .*?(SAMN\d+)',x)[1]
  lab=k[1].strip();g=k[2];cnt[lab]+=1;labels[g]+=1;pr[l]=b
 assert len(h)==44 and len({r['run_accession'] for r in h})==44
 assert sorted(labels.values())==[3,4,4] and len(pr)==11 and all(r['sample_accession']==pr[r['experiment_accession']] for r in h)
 runs=Counter(r['experiment_accession'] for r in h); assert sorted(runs.values())==[2,2,4,4,4,4,4,4,4,6,6] and {r['library_layout'] for r in h}=={'PAIRED'}
 return dict(public_participant_groups_aggregate=len(labels),published_GEO_specimens=len(sec),GEO_tissue_title_category_counts=dict(cnt),ENA_unique_experiments=len(runs),ENA_unique_biosamples=len(set(pr.values())),runs=len(h),runs_per_experiment_distribution={str(k):v for k,v in sorted(Counter(runs.values()).items())},library_layout='PAIRED')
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
def liu(c):
 p=page(c,'liu3137-native.pdf',4)
 def extract(key):
  a=next(q for q in p.splitlines() if q.strip().startswith(key) and len(re.findall(r'[\d,]+\s+\([\d.]+\)',q))==4)
  v=[(int(x.replace(',','')),float(y)) for x,y in re.findall(r'([\d,]+)\s+\(([\d.]+)\)',a)]
  return v
 assert all(x in p for x in ('SEER (N=69,178)','FUSCC (N=3,137)','TD-positive (n=8,480)'))
 group=p[p.index('Perineural invasion'):]
 def per(k):
  a=next(l for l in group.splitlines()[1:] if l.strip().startswith(k))
  return [(int(x.replace(',','')),float(y)) for x,y in re.findall(r'([\d,]+)\s+\(([\d.]+)\)',a)]
 aa=[per(k) for k in ('Positive','Negative','Unknown')]
 assert [list(x) for x in aa[0]]==[[2165,35.2],[4806,64.8],[202,30.3],[464,69.7]]
 sums=[sum(x[j][0] for x in aa) for j in range(4)]
 assert sums==[8030,60698,463,2674]
 calc=lambda n,m:round(100*n/(n+m),1)
 h=aa[0]
 cand=8480-aa[1][0][0]-aa[2][0][0]
 assert cand==2615 and calc(cand,h[1][0])==h[0][1] and calc(h[1][0],cand)==h[1][1]
 loc=extract('Colon');rect=extract('Rectum')
 assert loc[:2]==[(4999,11.9),(39091,88.1)] and rect[:2]==[(3298,13.9),(20660,86.1)]
 return dict(perineural_printed_groups=aa,printed_column_totals=[8480,60698,463,2674],subtotal_calculated=sums,
      one_cell_candidate_SEER_perineural_positive_and_TD_positive=cand,percent_printed=h[0][1],percent_recomputed_when_printed_count=calc(h[0][0],h[1][0]),percent_candidate_exact=fmt(100*cand/(cand+h[1][0])),
      colon_printed=loc,rectum_printed=rect,SEER_colon_rectum_positive_pct_recalculated=[calc(s[0][0],s[1][0]) for s in (loc,rect)])

def screenshots(c,m):
 cv.setNumThreads(1);cv.setRNGSeed(0)
 zz={}
 for n,fn,p,x,w,h,box in m['histology_windows']:
  if p:
   f=fitz.open(c/fn);assert len(f[p-1].get_image_rects(x))==1
   im=f.extract_image(x)['image'];f.close()
  else:im=(c/fn).read_bytes()
  d=cv.imdecode(np.frombuffer(im,'uint8'),cv.IMREAD_COLOR)
  assert d.shape[:2]==(h,w)
  x,y,X,Y=box;zz[n]=d[y:Y,x:X].copy()
 def pre(v):
  a,b=prep(v),prep(v,True);return [(a,kp(a)),(b,kp(b))]
 def cmp(x,y):
  out=[]
  for i,(a,b) in enumerate(x):
   g,h=y[0];k,l,r,H=compare(a,g,b,h);out.append(dict(flip=bool(i),matches=k,inliers=l,highpass_r=r))
  return max(out,key=lambda q:(q['inliers'],q['highpass_r'] or -1))
 q={k:pre(v) for k,v in zz.items()}
 comb=[dict(a=a,b=b,**cmp(q[a],q[b])) for a,b in itertools.combinations(q,2)]
 passed=lambda a:a['inliers']>=14 and (a['highpass_r'] or 0)>=.59
 pos=[]
 for n in m['synthetic_positive_panels']:
  x=zz[n];h,w=x.shape[:2]
  y=cv.resize(x[h//12:h*9//10,w//9:w*9//10][:,::-1],None,fx=.82,fy=.82,interpolation=cv.INTER_AREA)
  z=cv.imdecode(cv.imencode('.jpg',y,[cv.IMWRITE_JPEG_QUALITY,77])[1],cv.IMREAD_COLOR)
  d=cmp(q[n],pre(z));pos.append(dict(source=n,passes=passed(d),**d))
 return dict(panels=len(zz),pairs=len(comb),hits=[v for v in comb if passed(v)],top5=sorted(comb,key=lambda q:(q['inliers'],q['highpass_r'] or -1),reverse=True)[:5],synthetic_controls=pos,threshold={'inliers':14,'highpass_r':.59})

def html_hash(raw):
 d=html.fromstring(raw)
 t=[has_table(d,x) for x in (('Wald','12.85','7.45~39.73'),('癌结节数量','67.60','1.15±0.17'))]
 return hashlib.sha256(json.dumps([rows(v.xpath('.//tr')) for v in t],ensure_ascii=False).encode('utf8')).hexdigest()

def sha256_tsv(raw):
 return hashlib.sha256(('\n'.join(sorted(raw.decode('utf-8').splitlines()))+'\n').encode('utf-8')).hexdigest()

def main():
 a=argparse.ArgumentParser();a.add_argument('--cache',type=Path,default=HERE/'source-cache');a.add_argument('--offline',action='store_true');a.add_argument('--out',type=Path,default=HERE/'results.json');o=a.parse_args();m=json.loads((HERE/'sources.json').read_text())
 o.cache.mkdir(parents=True,exist_ok=True)
 for e in m['hash_locked_downloads']:
  f=o.cache/e['name']
  if not f.is_file():
   if o.offline:raise FileNotFoundError(f)
   subprocess.run(['curl','-fsSL','--retry','2','--max-time','180',e['url'],'-o',str(f)],check=True)
  v=f.read_bytes()
  if e.get('mode')=='HTML_2_native_tables':assert html_hash(v)==e['sha256'],e['name']
  elif e.get('mode')=='TSV_all_lines_sorted':assert sha256_tsv(v)==e['sha256'],e['name']
  else:assert len(v)==e['bytes'] and hashlib.sha256(v).hexdigest()==e['sha256'],e['name']
 z=dict(Wang196=xia(o.cache),Pu1080=pu(o.cache),LiuSEER_FUSCC=liu(o.cache),WJGO_SEER=wj(o.cache),GEO_ENA_specimen_control=geo(o.cache),H_and_E_images=screenshots(o.cache,m))
 o.out.write_text(json.dumps(z,ensure_ascii=False,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':main()
