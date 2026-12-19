#!/usr/bin/env python3
"""Recompute Figure 5 sensitivity from published rounded hazard ratios (Xu et al.)."""
import argparse,hashlib,json,math,urllib.request
from pathlib import Path
from scipy.stats import chi2
URL='https://pmc-oa-opendata.s3.amazonaws.com/PMC9309377.1/fimmu-13-909324-g005.jpg'
DATA={
 'apoptosis':[(.72,.36,1.43),(1.26,.93,1.71),(1.18,.72,1.93),(2.90,1.25,6.72),(.87,.44,1.73),(2.93,1.03,8.45),(.89,.45,1.75),(.64,.23,1.81),(1.14,.60,2.15),(3.39,1.42,8.09)],
 'ferroptosis':[(1.94,1,3.78),(1.43,1.05,1.94),(.99,.61,1.62),(3.08,1.33,7.16),(1.83,.96,3.48),(.84,.29,2.43),(.85,.43,1.68),(1.41,.51,3.89),(.92,.49,1.73),(1.19,.55,2.57)],
 'necrosis':[(1.03,.49,2.18),(1.48,1.09,2.01),(1.33,.81,2.18),(2.85,1.23,6.62),(.71,.35,1.43),(1.14,.40,3.27),(1.49,.67,3.30),(1.18,.42,3.28),(.50,.26,.96),(3.69,1.48,9.20)],
 'CDI':[(1.04,.51,2.10),(1.52,1.12,2.07),(.95,.58,1.55),(2.55,1.12,5.77),(1.44,.73,2.85),(1.14,.38,3.41),(.87,.44,1.70),(.85,.31,2.36),(1.11,.59,2.09),(2.69,1.17,6.20)],
}
KEYS=('GSE13507','GSE5479','GSE31684','GSE32894','GSE48075','GSE69795','GSE48276','GSE19423','GSE70691','GSE19915')
PUB={'apoptosis':[1.26,.94,1.69],'ferroptosis':[1.32,1.06,1.65],'necrosis':[1.27,.91,1.76],'CDI':[1.30,1.04,1.62]}
def aggregate(values):
 x=[math.log(a) for a,b,c in values]
 v=[((math.log(c)-math.log(b))/3.92)**2 for a,b,c in values]
 def summarize(w):
  wsum=sum(w); mean=sum(i*j for i,j in zip(w,x))/wsum; ste=math.sqrt(1/wsum)
  return mean,list(map(math.exp,[mean,mean-1.96*ste,mean+1.96*ste]))
 w=[1/i for i in v];fmean,fx=summarize(w)
 q=sum(j*(i-fmean)**2 for i,j in zip(x,w));df=len(w)-1
 tau=max(0,(q-df)/(sum(w)-sum(i*i for i in w)/sum(w)))
 _,re=summarize([1/(i+tau) for i in v])
 return {'Q':q,'Q_df':df,'Q_p':float(chi2.sf(q,df)),'I2':max(0,1-df/q),'tau2_DL':tau,'FE':fx,'DL':re,'relative_weight_FE':[j/sum(w) for j in w]}
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=Path('geo'));p.add_argument('--download',action='store_true');a=p.parse_args()
 file=a.cache/'X-Fig5.jpg'
 if not file.is_file():
  if not a.download:p.error(f'missing {file}')
  a.cache.mkdir(parents=True,exist_ok=True);urllib.request.urlretrieve(URL,file)
 o={}
 for k,v in DATA.items():
  o[k]={'reported_pooled':PUB[k],'figure_rows':dict(zip(KEYS,v))}
  for label,omit in [('as_printed',[]),('omit_GSE19423_child',['GSE19423']),('omit_GSE13507_parent',['GSE13507']),('omit_both',['GSE13507','GSE19423'])]:
   o[k][label]=aggregate([a for g,a in zip(KEYS,v) if g not in omit])
 print(json.dumps({'original_figure_url':URL,'original_figure_sha256':hashlib.sha256(file.read_bytes()).hexdigest(),'results':o},indent=2,sort_keys=True))
