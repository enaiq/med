#!/usr/bin/env python3
"""Recompute aggregate totals and curve heights from frozen publisher sources."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
import json,math,re,subprocess,unicodedata
from pathlib import Path
import fitz
import numpy as np
from lxml import etree,html
from PIL import Image
from scipy.stats import chi2,fisher_exact

S=Path(__file__).with_name('sources.json')
def sha(b): return sha256(b).hexdigest()
def clean(s): return ' '.join(unicodedata.normalize('NFKC', s).split())
def file(src,root,offline):
 p=root/src['file']
 if not p.exists():
  if offline: raise FileNotFoundError(p)
  cmd=['curl','--fail','--location','--silent','--show-error','--max-time','60','--retry','1',src['url']]
  p.write_bytes(subprocess.check_output(cmd))
 b=p.read_bytes()
 if src.get('canonicalization')=='Wu_html_tables_1_2':
  if sha(wu_html_tables(p))!=src['canonical_sha256']: raise ValueError('Publisher table values differ from frozen HTML: '+str(p))
 elif (len(b),sha(b))!=(src['bytes'],src['sha256']): raise ValueError('Source differs from frozen bytes: '+str(p))
 return src['file'],p
def rows(t):
 return [[clean(''.join(c.itertext())) for c in r.xpath('./td|./th')] for r in t.xpath('.//tr')]
def wu_html_tables(p):
 x=html.parse(str(p))
 ans=[]
 for t in x.xpath('//table'):
  rr=rows(t)
  if (len(rr)==26 and rr[0][0]=='临床特征') or (len(rr)==5 and rr[0][0]=='因素'):
   ans.append(rr)
 assert len(ans)==2
 return json.dumps(ans,ensure_ascii=False,separators=(',',':')).encode()
def rt(x,n=6): return round(float(x),n)
def pix(doc,xref):
 p=fitz.Pixmap(doc,xref)
 if p.colorspace.n!=3: p=fitz.Pixmap(fitz.csRGB,p)
 return np.asarray(Image.frombytes('RGB',(p.width,p.height),p.samples)).astype('int16')
def rgb(p):
 return np.asarray(Image.open(p).convert('RGB')).astype('int16')
def mask(a,c):
 r,g,b=np.moveaxis(a,-1,0)
 if c=='blue': return (b-g>7)&(b-r>17)
 if c=='green': return (g-r>8)&(g-b>6)
 raise ValueError(c)
def line(a,c,x,yhi,ylo):
 # Restrict to an interior horizontal plateau, excluding vertical joins and censors.
 yy,xx=np.where(mask(a[yhi:ylo+1,x-1:x+2],c))
 assert len(yy)>=2,(c,x,yhi,ylo,yy)
 return float(np.median(yy)+yhi)
def run_color(a,axes,c,points):
 y1,y0=axes
 yy=[line(a,c,*p) for p in points]
 ss=[rt((y0-y)/(y0-y1)) for y in yy]
 # One pixel of anti-aliasing at the line and one at the axis; add 0.25 in reserve.
 eps=2.25/(y0-y1)
 lo=max(0,1-ss[0]-eps);hi=min(1,1-ss[0]+eps)
 out=dict(plateau_y=yy,plateau_survival=ss,first_drop=rt(1-ss[0]),
  first_drop_interval=[rt(lo),rt(hi)],minimum_at_risk_first=math.ceil(1/hi),
  first_candidates_n=[n for n in range(1,37) if any(lo<=d/n<=hi for d in range(1,n+1))],
  successive_initial_plateau_candidates=[])
 if len(ss)>1:
  mx=min(1,ss[0]+eps)-max(0,ss[1]-eps)
  out['min_at_risk_second']=math.ceil(max(0,ss[0]-eps)/mx)
 for n in range(1,37):
  ds=[round(n*(1-s)) for s in ss]
  if ds[0]>=1 and all(y>x for x,y in zip(ds,ds[1:])) and all(abs(1-d/n-s)<=eps for s,d in zip(ss,ds)):
   out['successive_initial_plateau_candidates'].append([n,ds])
 return out
AME={
'A':([73.5,558.5],{'blue':[(197,111,124),(218,135,146)],'green':[(160,106,116)]}),
'B':([72.5,558.5],{'blue':[(1251,112,121)],'green':[(1238,86,96),(1250,106,115)]}),
'C':([807,1294],{'blue':[(160,824,836),(170,849,858),(177,871,882)],'green':[(177,835,844)]}),
'D':([808,1294],{'blue':[(1280,827,837),(1305,851,862),(1313,874,885),(1335,922,933)],
                 'green':[(1240,832,843),(1248,864,874),(1252,893,904),(1257,924,934)]})}
PDF={
'A':([40,602],{'blue':[(116,86,98),(143,112,124)],'green':[(75,79,90)]}),
'B':([39,602],{'blue':[(89,85,96)],'green':[(76,56,69),(96,77,89)]}),
'C':([39,601],{'blue':[(76,62,73),(88,86,100),(96,113,126)],'green':[(97,72,83)]}),
'D':([40.5,602],{'blue':[(120,64,75),(155,91,102),(163,120,132),(185,175,187)],
                 'green':[(78,72,80),(86,106,116),(92,140,151),(98,175,188)]})}
def section_wang(p):
 f=fitz.open(p['PMC7475479.1.pdf'])
 origin=etree.parse(str(p['PMC7475479.1.xml']))
 t1,t2,t3=map(rows,origin.xpath('//table'))
 dd={r[0]:r[1] for r in t1[1:]}
 tx={r[0]:int(re.match(r'\d+',r[1]).group()) for r in t1 if r[0] in ('Surgery only','Surgery + radiotherapy','Radiotherapy only')}
 assert ('Male','Female')==tuple(r[0] for r in t3[2:4])
 stages={r[0]:list(map(int,r[1:])) for r in t2[1:]}
 f3,f4,f6=map(lambda i:clean(f[i-1].get_text()),(3,4,6))
 assert 'all the patients with tumors in the nasal cavity were at stage III, and IVa' in f3
 assert f6.count('CT enhanced CT unenhanced CT enhanced censored CT unenhanced censored')==2
 assert 'Radiation therapy' in f6 and 'postoperative radiotherapy showed poorer prognosis (Figure 2D, P=0.02)' in f4
 assert 'P=0.04*' in f6 and '69.4% of tumors showed enhancement' in f3 and ('41.6% of patients had the typical MRI' in f3)
 hist={'AME_original_png':{},'PDF_embedded':{}}
 png=rgb(p['wang-7-1554.png'])
 for i,(k,refs) in enumerate(zip('ABCD',(17,19,21,23))):
  for system,a,defs in [('AME_original_png',png,AME),('PDF_embedded',pix(f,refs),PDF)]:
   ax,pts=defs[k]; info=dict(axis_y_S1_S0=ax,coords_x_y_min_y_max=pts,shape_wh=[a.shape[1],a.shape[0]])
   if system=='PDF_embedded':
    info.update(xref=refs,pdf_page_1_based=6,embedded_image_sha256=sha(f.extract_image(refs)['image']))
   info.update({c:run_color(a,ax,c,v) for c,v in pts.items()})
   hist[system][k]=info
 for sys in hist.values():
  for c in ['blue','green']:
   assert {20 if c=='blue' else 16} & {m[0] for m in sys['D'][c]['successive_initial_plateau_candidates']}
  sys['D']['initial_plateau_candidate_pairs_sum36']=[[u[0],v[0]] for u in sys['D']['blue']['successive_initial_plateau_candidates'] for v in sys['D']['green']['successive_initial_plateau_candidates'] if u[0]+v[0]==36]
  assert sys['A']['blue']['min_at_risk_second']>13
  assert sys['B']['green']['minimum_at_risk_first']>11
  assert sys['C']['blue']['minimum_at_risk_first']>15
  assert sys['D']['green']['minimum_at_risk_first']>13
 nm3={r[0]:r for r in t3 if r[0] in ('N0','N1','M0','M1','T3','T4a','T4b','Male','Female','≤70','>70')}
 assert nm3['M0'][3]=='13 (43.8)'
 n05=fisher_exact([[13,14],[0,9]]).pvalue
 rec=[[5,8],[5,15]]
 return {'figure2':hist,'fig2D_printed_p':.02,'figure2B_D_same_legend':True,'table1_treatment':tx,
   'table1_sex':{k:dd[k] for k in ('Male','Female')},'table3_matched_printed_labels':nm3,
   'table2':stages,'table2_total_tnm':[sum(x[i] for x in stages.values()) for i in range(4)],
   'sinus_IVb_IVc':{'numerator':sum(sum(stages[k][2:]) for k in ('Maxillary sinus','Ethmoidal sinus')),
    'denominator':sum(sum(stages[k]) for k in ('Maxillary sinus','Ethmoidal sinus'))},
   'three_year_M0_pct_from_printed_count':rt(100*13/32),'three_year_M0_count_from_pct':14,
   'three_year_N_printed_p':.33,'three_year_N_binary_Fisher':rt(n05),
   'one_year_all':rt(29/36),'three_year_all':rt(13/36),'five_year_all':rt(5/36),
   'group_sizes_context':{'location_nasal_sinus':[23,13],'CT_enhance_inferred':[25,11],
      'MRI_typical_inferred':[15,21],'postop_vs_surgery_only':[13,20],'any_RT_vs_surgery_only':[16,20]},
   'recurrence_whole':10,'surgery_subgroups_recurrence_fractions':rec,'recurrence_two_sided_fisher':rt(fisher_exact(rec).pvalue)}

def section_wu(p):
 x=html.parse(str(p['hn.html'])); direct=x.xpath('//table')
 t1=next(rows(t) for t in direct if '累积生存率' in ''.join(t.itertext()) and len(t.xpath('.//tr'))==26)
 cohort={}; chi=[]
 for col in (0,1):
  current=None
  for row in t1[2:]:
   arr=row[:6] if col==0 else row[-6:]
   if not arr or not arr[0]: continue
   if arr[4]:
    current=arr[0]; cohort[current]=[[],float(arr[4]),float(arr[5])]
   elif arr[1]:
    n=int(arr[1]); cells=[]
    for cell in arr[2:4]:
     m=re.fullmatch(r'(\d+)\s*\(([0-9.]+)\)',cell)
     assert m,arr
     k,printed=int(m[1]),float(m[2]);cells.append(dict(numeric_prefix=k,printed_pct=printed,derived_pct=rt(100*k/n)))
    cohort[current][0].append({'label':arr[0],'group_n':n,'three_five_year':cells})
 sums={}
 for k,(r,test,printed) in cohort.items():
  sums[k]=dict(total=sum(z['group_n'] for z in r),apparent_n_3years=sum(z['three_five_year'][0]['numeric_prefix'] for z in r),
              apparent_n_5years=sum(z['three_five_year'][1]['numeric_prefix'] for z in r),
              printed_chi2=test,printed_p=printed,matched_p=rt(chi2.sf(test,len(r)-1)),strata=r)
 assert len(sums)==14 and all(t['total']==46 for t in sums.values()),list(sums)
 assert sums['手术方式']['apparent_n_3years']==33 and sums['性别']['apparent_n_3years']==22
 d=fitz.open(p['hn.pdf'])
 s=clean(d[2].get_text()).replace(' ','')
 for v in ('8.','107','7.','004','6.','491','6.','026'):
  assert v in s
 # 160 dpi authored printed page to reproduce manual chart axes and palette.
 pm=d[2].get_pixmap(matrix=fitz.Matrix(160/72,160/72),alpha=False)
 a=np.asarray(Image.frombytes('RGB',(pm.width,pm.height),pm.samples)).astype('int16')
 dat={
 'Fig3_target_yes': ('blue',1044,290,306,184.5,467.5),
 'Fig3_target_no_at_60_side_before': ('green',1042,365,382,184.5,467.5),
 'Fig3_target_no_at_60_side_after': ('green',1050,393,405,184.5,467.5),
 'Fig2_margin_positive_control': ('green',660,419,433,184.5,467.5)}
 curves={}
 for k,(c,x0,ymin,ymax,top,bot) in dat.items():
  ys=line(a,c,x0,ymin,ymax)
  curves[k]={'y':ys,'x':x0,'y_window':[ymin,ymax],'axis_top_bottom':[top,bot],'read_survival':rt((bot-ys)/(bot-top))}
 return {'table1':sums,'figure3_2_pdf_page_3_figure_y':curves,'overall_reported':{'3yr':47.5,'5yr':34.1},
  'figure3_2_pdf_render_dpi':160,'table2_cox_p_controls':[(v,df,rt(chi2.sf(v,df))) for v,df in [(8.107,1),(7.004,2),(6.491,1),(6.026,1)]],
  'nasal_sinus_and_septum_total':27}

def section_yu(p):
 d=fitz.open(p['tj.pdf'])
 s0,s1,s2=[clean(d[i].get_text()) for i in range(3)]
 for x in ('19 patients underwent surgery','48.3','27.6'): assert x in s0
 assert '22 underwent surgical treat' in s1 and '48.3' in s1 and '27.6' in s1
 for fragment in ('36.4','44.4','42.1','0.027','0.612'): assert fragment in s2
 assert max([p[0] for p in d[1].get_images()])>=71
 a=pix(d,68)
 results={}
 for k,xs,lim in [('fig1_at_36m',range(161,170),(168,200)),('fig1_at_25_29m',range(133,143),(148,175)),
  ('fig1_at_59_61m',range(235,244),(194,230))]:
  gray=a[:,:,:3].mean(axis=2)
  depths=[]
  for x in xs:
   yy=np.flatnonzero(gray[lim[0]:lim[1],x]<120)+lim[0]
   if len(yy):depths.extend(yy.tolist())
  assert depths
  results[k]=dict(x_range=[xs.start,xs.stop-1],y_window=list(lim),axis_y1_y0=[8.5,302],
   image_luminance_threshold=120,raw_y_min_max=[min(depths),max(depths)],
   survival_min_max=[rt((302-max(depths))/293.5),rt((302-min(depths))/293.5)])
 t={
 'sex':(5,18,3,11,1.0),'age':(3,10,5,19,.694),'location':(5,7,3,22,.008),
 'T_stage':(8,18,0,11,.012),'surgery':(8,22,0,7,.021),'radiation_dose':(3,11,5,17,1.),
 'chemo':(5,17,3,12,.694),'pigmentation':(0,10,8,19,.027),'mitosis':(4,15,4,14,1.),
 'bone_invasion':(2,7,6,22,.612),'necrosis':(2,8,6,21,1.)}
 test={}
 for k,(a,n,b,m,pr) in t.items():
  counts=[[a,n-a],[b,m-b]]
  fp=fisher_exact(counts).pvalue
  test[k]=dict(table=counts,p_printed=pr,fisher_two_sided=rt(fp),matches_to_3_decimals=bool(round(float(fp),3)==pr))
 return {'abstract_surgery':19,'body_and_table_surgery':22,'abstract_and_body_pct':[48.3,27.6],
         'figure1_position':{'pdf_page':2,'xref':68,'w_h':[504,347],'embedded_sha256':sha(d.extract_image(68)['image'])},
         'figure1_curve':results,'table1_reconstruction':test}

def section_comparators(p):
 j=json.loads(p['med-23606507.json'].read_text())['resultList']['result'][0]
 a=clean(re.sub('<[^>]+>',' ',j['abstractText']))
 assert 'Sixty-eight patients' in a and '3 patients refused treatment' in a and 'remaining 65' in a
 d=fitz.open(p['sun.pdf'])
 assert d.page_count==4
 return {'Sun_2013_domestic':{'source_pages':len(d),'recruitment':'1976-01 to 2005-12','center':'Sun Yat-sen University Cancer Center',
          'enrolled':68,'refused':3,'figure_text_denominator':68,'three_five_year_os_pct':[36.1,29.4]},
         'Sun_online_2013_HeadNeck':{'reported_enrolled':68,'declined_treatment':3,'analyzed':65,
          'three_five_year_os_pct':[36.5,29.7],'same_recruitment_period':('January 1976 to December 2005' in a)}}

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--cache-dir',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--offline',action='store_true')
 args=ap.parse_args();args.cache_dir.mkdir(parents=True,exist_ok=True)
 src=json.loads(S.read_text())['sources']
 with ThreadPoolExecutor(10) as pool: p=dict(pool.map(lambda x:file(x,args.cache_dir,args.offline),src))
 o={'Wang_Xinhua':section_wang(p),'Wu_Hainan':section_wu(p),'Yu_Tianjin':section_yu(p),'Sun_series_control':section_comparators(p)}
 args.out.write_text(json.dumps(o,ensure_ascii=False,sort_keys=True,indent=2)+'\n')
if __name__=='__main__': main()
