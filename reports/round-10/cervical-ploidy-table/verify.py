#!/usr/bin/env python3
"""Reconstruct all 8 diagnostic margins and binary ROC AUCs from Song et al.
Run: python verify.py `path/to/PMC11985189.1.xml` > results.json
PMC asset: https://pmc-oa-opendata.s3.amazonaws.com/PMC11985189.1/PMC11985189.1.xml
Optional second argument: original layout PDF, confirms figure labels via Poppler.
"""
import argparse, hashlib, json, math, re, subprocess
from decimal import Decimal,ROUND_HALF_UP
from fractions import Fraction as F
from pathlib import Path
from xml.etree import ElementTree as E
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('xml',type=Path)
p.add_argument('pdf',type=Path,nargs='?')
a=p.parse_args()
b=a.xml.read_bytes()
assert hashlib.sha256(b).hexdigest()=='79c58e904fb26707ea3f19f1b13ea2301c83498145b0208bc48b125649098b65'
t=E.fromstring(b).find(".//table-wrap[@id='t2']/table/tbody")
rows={}; key=None
for row in t.findall('./tr'):
 x=[''.join(c.itertext()).strip() for c in row]
 if x[0] not in '− + NA'.split():
  key=x[0]; rows[key]={'display':[re.findall(r'\d+(?:\.\d+)?',v) for v in x[-7:]], 'cells':{}}
 else:rows[key]['cells'][x[0]]=[int(z) for z in x[1:3]]
K=list(rows)
def display(x,p=1):return str(Decimal(str(float(x))).quantize(Decimal(1).scaleb(-p),rounding=ROUND_HALF_UP))
def pct(f,p=1):return display(100*f,p)
def score(x):
 tn,fn=x['−']; fp,tp=x['+']
 sen,sp,ppv,npv=F(tp,tp+fn),F(tn,tn+fp),F(tp,tp+fp),F(tn,tn+fn)
 assert sum(x.get('NA',[0,0])) in (0,1,2)
 return [F(tp+fp,tp+fp+tn+fn),sen,sp,ppv,npv,F(tp+tn,tp+fp+tn+fn),sen+sp-1]
by_screen=[score(rows[k]['cells']) for k in K]
# Published points on the figure’s binary line (native PDF text independently verified).
auc_fig=['0.5578','0.5866','0.9322','0.6308','0.8440','0.8816','0.8008','0.9471']
if a.pdf:
 assert hashlib.sha256(a.pdf.read_bytes()).hexdigest()=='bede4ab8726db323e622bfdc49ca674cd9c4ae4e7f1478af7d2c543f42db31f0'
 pdf=subprocess.check_output(['pdftotext','-layout',str(a.pdf),'-']).decode()
 for s in auc_fig: assert 'AUC: '+s in pdf
 assert re.search(r'HPV 16/18 \+ DNA ploidy\s+39.0%\s+97.9%\s+70.9%\s+36.2%\s+99.5%\s+74.8%\s+97.4%',pdf)
 assert re.search(r'\(84.7[–-]100.0%\)\s+\(84.7[–-]100.0%\)',pdf)
auc=[(x[1]+x[2])/2 for x in by_screen]
assert [display(v,4) for v in auc]==auc_fig
wrong=[]
for k,x in zip(K,by_screen):
 published=[float(v[0]) for v in rows[k]['display']]
 for j,(got,want) in enumerate(zip(x,published)):
  if abs(float(pct(got))-want)>0.01:
   wrong.append([k,j,want,float(got)*100])
assert wrong==[[K[3],0,37.9,float(by_screen[3][0])*100],[K[3],6,13.7,float(by_screen[3][6])*100],[K[4],6,97.4,float(by_screen[4][6])*100]],wrong
assert pct(F(127,335))=='37.9' and pct(F(127,334))=='38.0'
assert pct(by_screen[4][1]+by_screen[4][4]-1)=='97.4'

# 12-cell aggregate matrix per reference-result stratum, no individual data.
def recover(pathology):
 def ct(j,k):return rows[K[j]]['cells'].get(k,[0,0])[pathology]
 h,t,d=[ct(j,'+') for j in range(3)]
 ht,hd,td,htd=[ct(j,'+') for j in (3,4,5,6)]
 # Boolean OR where any positive test resolves missing HPV. Here D+ resolves
 # zero of the missing HPV results; T+ resolves one in the reference negatives.
 h_missing=ct(0,'NA')
 mt=h_missing-ct(3,'NA')
 md=h_missing-ct(4,'NA')
 mtd=h_missing-ct(6,'NA')
 m11=mt+md-mtd
 m10,m01,m00=mt-m11,md-m11,h_missing-mtd
 iHT=h+t-ht; iHD=h+d-hd; iTD=t+d-td
 j111=htd-(h+t+d)+iHT+iHD+iTD
 plus=[h-iHT-iHD+j111,iHD-j111,iHT-j111,j111]
 d0=[ct(0,'−')-(t+d-iTD-sum(plus[1:])-mtd),
     d-iTD-plus[1]-m01, t-iTD-plus[2]-m10,iTD-j111-m11]
 m=[m00,m01,m10,m11]
 assert min(plus+d0+m)>=0
 assert sum(plus)==h and sum(d0)==ct(0,'−')
 return [d0,plus,m]
cubes=[recover(0),recover(1)]
def logical_or(h,t,dinds):
 tests=[h,t,dinds]
 return '+' if 1 in tests else ('NA' if -1 in tests else '−')
for gold,mat in enumerate(cubes):
 rebuilt=[{'−':0,'+':0,'NA':0} for i in range(8)]
 for h,hc in zip((0,1,-1),mat):
  for (t0,d),n in zip(((0,0),(0,1),(1,0),(1,1)),hc):
   labels=[logical_or(h,0,0),logical_or(0,t0,0),logical_or(0,0,d),logical_or(h,t0,0),logical_or(h,0,d),logical_or(0,t0,d),logical_or(h,t0,d)]
   for j,z in enumerate(labels):rebuilt[j][z]+=n
   if h==t0==0: rebuilt[7][logical_or(0,0,d)]+=n
 for k,y in zip(K,rebuilt):
  assert all(rows[k]['cells'].get(z,[0,0])[gold]==y[z] for z in y)
assert cubes==[[[178,10,24,5],[58,6,4,0],[1,0,1,0]],[[1,18,0,12],[2,13,0,2],[0,0,0,0]]]
# Sensitivity/specificity CIs use normal approximations; clip 0 to 1.
def wald(x,n):
 q=x/n; se=math.sqrt(q*(1-q)/n)
 return [max(0,q-1.96*se),min(1,q+1.96*se)]
def delta_ratio(x,nx,y,ny):
 q=x/(x+y); s2=(y*y*x*(1-x/nx)+x*x*y*(1-y/ny))/(x+y)**4
 return [max(0,q-1.96*math.sqrt(s2)),min(1,q+1.96*math.sqrt(s2))]
ci_hits={}; ci_table={}
for k in K:
 tn,fn=rows[k]['cells']['−']; fp,tp=rows[k]['cells']['+']
 cls=[wald(tp,tp+fn),wald(tn,tn+fp),delta_ratio(tp,tp+fn,fp,tn+fp),delta_ratio(tn,tn+fp,fn,tp+fn)]
 token=[[float(t) for t in d[1:]] for d in rows[k]['display'][1:5]]
 comp=[[float(pct(x)) for x in ci] for ci in cls]
 ci_hits[k]=[q==w for q,w in zip(comp,token)]
 ci_table[k]={'same_formula_as_evaluated':[list(map(float,z)) for z in cls],'computed_percent':comp,'printed_percent':token,'matched_by_field':ci_hits[k]}
assert ci_hits[K[-1]][:2]==[True,False]
assert ci_hits[K[2]]==[True,True,True,True]
def exact_mcnemar(x,y):
 n=x+y
 return min(1.0,2*sum(math.comb(n,k) for k in range(min(x,y)+1))/2**n)
pair_sensitive=[31,0]
pair_specific=[29,16]
and_sen=F(sum(mat[3] for mat in cubes[1]),48)
and_spec=1-F(sum(mat[3] for mat in cubes[0]),287)
out={
 'publication':'10.21037/tcr-24-1455',
 'input':{'xml_sha256':hashlib.sha256(b).hexdigest(),'pdf_sha256':hashlib.sha256(a.pdf.read_bytes()).hexdigest() if a.pdf else None},
 'raw':rows,'metric_order':['positivity','sensitivity','specificity','PPV','NPV','accuracy','Youden'],
 'recomputed':{k:[float(v) for v in vals] for k,vals in zip(K,by_screen)}, 'display_point_mismatches':wrong,
 'figure_auc':{k:{'as_printed':p,'binary_auc':float(v)} for k,p,v in zip(K,auc_fig,auc)},
 'reconstruction':{'reference_strata':['below HSIL','HSIL/cancer'],'HPV_rows':['negative','positive','NA'],'TCT_ploidy_columns':['00','01','10','11'],'joint_counts':cubes},
 'ci':ci_table,'ci_matched_fields':sum(sum(v) for v in ci_hits.values()),
 'paired_DNA_ploidy_TCT':{'sensitivity_discordance_wins_losses':pair_sensitive,'sensitivity_p':exact_mcnemar(*pair_sensitive),'specificity_discordance_wins_losses':pair_specific,'specificity_p':exact_mcnemar(*pair_specific)},
 'literal_Fig3_TCT_AND_ploidy':{'TP':sum(mat[3] for mat in cubes[1]),'FP':sum(mat[3] for mat in cubes[0]),'AUC':float((and_sen+and_spec)/2)}
}
print(json.dumps(out,ensure_ascii=False,indent=2))
