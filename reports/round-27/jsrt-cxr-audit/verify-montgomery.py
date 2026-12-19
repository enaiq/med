#!/usr/bin/env python3
"""Audit Xiong et al. (10.7507/1001-5515.202211079) Table 3 using official NLM masks only.
Download scopes: 2 folder listings and 276 binary ground-truth masks (no patient images).
Python 3 + NumPy + Pillow. Output contains aggregate statistics only.
"""
import urllib.request, concurrent.futures, re, hashlib, io, json, math
import numpy as np
from PIL import Image, ImageChops
MC='https://data.lhncbc.nlm.nih.gov/public/Tuberculosis-Chest-X-ray-Datasets/Montgomery-County-CXR-Set/MontgomerySet/ManualMask/'
UA={'User-Agent':'Mozilla/5.0 (X11; Linux x86_64) Chrome/131.0.0.0 Safari/537.36'}
def get(u,n=2):
 for i in range(n):
  try:
   req=urllib.request.Request(u,headers=UA)
   with urllib.request.urlopen(req,timeout=13) as r:return r.read()
  except Exception as e:
   if i==n-1:raise
def summary(xs):
 a=np.asarray(xs)
 return {k:float(v) for k,v in zip(('min','p05','median','p95','max','mean','sd'),
       list(np.quantile(a,[0,.05,.5,.95,1]))+[a.mean(),a.std()])}
def fractions(a,b):
 L=Image.open(io.BytesIO(a)).convert('1')
 R=Image.open(io.BytesIO(b)).convert('1')
 if L.size!=R.size: raise ValueError([L.size,R.size])
 M=ImageChops.logical_or(L,R)
 ans={str(s):vv.histogram()[255]/(vv.width*vv.height) for s,vv in [(0,M)]+[(s,M.resize((s,s),Image.Resampling.NEAREST)) for s in (128,224,256,512)]}
 # The original paper specifies full-frame 512x512 bilinear resize but no mask binarization cutoff.
 L8=M.convert('L')
 filt=np.asarray(L8.resize((512,512),Image.Resampling.BILINEAR),dtype=np.float64)/255
 xx=(np.arange(512)+.5)*L8.width/512-.5
 yy=(np.arange(512)+.5)*L8.height/512-.5
 x=xx.astype(int);y=yy.astype(int)
 ax=xx-x;ay=(yy-y)[:,None]
 pix=np.asarray(L8)
 a=pix[np.ix_(y,x)]*(1-ax)+pix[np.ix_(y,x+1)]*ax
 bb=pix[np.ix_(y+1,x)]*(1-ax)+pix[np.ix_(y+1,x+1)]*ax
 raw=(a*(1-ay)+bb*ay)/255
 for tag,im in [('antialias',filt),('half_pixel',raw)]:
  for cut in (.25,.50,.75):
   ans[f'512_bilinear_{tag}_ge{cut:.2f}']=float(np.mean(im>=cut))
 return ans
def case(f):
 a,b=[get(MC+k+'/'+f) for k in ('leftMask','rightMask')]
 return f, fractions(a,b), hashlib.sha256(a).hexdigest(), hashlib.sha256(b).hexdigest()

M={
 'U-Net':(0.9552,0.9142,0.9407,0.9622),
 'DeepLab V3+':(0.9625,0.9278,0.9625,0.9732),
 'Attention U-Net':(0.9684,0.9388,0.9612,0.9822),
 'Proposed':(0.9751,0.9515,0.9801,0.9849)
}

def audit(all_stats):
 """Use rounded intervals for all inputs and sufficient, conservative moment bounds."""
 def f(j):return 2*j/(1+j)
 hi=5e-5
 ans={}
 for method,(D,J,R,A) in M.items():
  jl,jh=J-hi,J+hi
  dl,dh=D-hi,D+hi
  rl,rh=R-hi,R+hi
  al,ah=A-hi,A+hi
  # Rearrange one micro-aggregated confusion matrix.
  dice_micro=[(1-ah)*dl/(2*rh*(1-dl)),(1-al)*dh/(2*rl*(1-dh))]
  jac_micro=[(1-ah)*jl/(rh*(1-jl)),(1-al)*jh/(rl*(1-jh))]
  # Probability variance bound from the exact Jensen remainder.
  var_upper=(1+jh)**2*(f(jh)-dl)
  assert var_upper>=0
  macro={}
  for size,st in all_stats.items():
   p,sd,qmax=st['mean'],st['sd'],st['max']
   assert qmax < jl
   gap=sd*math.sqrt(var_upper)
   err_lo=max(0,p*(1-jh)-gap)
   err_hi=min(1,p*(1/jl-1)+(gap+var_upper)/jl**2)
   lo,hi_acc=1-err_hi,1-err_lo
   macro[size]={'allowed_acc_from_q_jaccard_dice':[lo,hi_acc],
                'printed_acc_interval_overlaps':max(al,lo)<=min(ah,hi_acc),
                'minimum_gap_if_inconsistent':max(0,lo-ah,al-hi_acc),
                'necessary_mean_q_interval_given_observed_sd':[
                   max(0,(1-ah-(gap+var_upper)/jl**2)/(1/jl-1)),
                   min(1,(1-al+gap)/(1-jh))]}
  ans[method]={'published_dice_jaccard_se_acc':[D,J,R,A],
               'rounded_acc_interval':[al,ah],
               'implied_pooled_true_foreground_from_dice':dice_micro,
               'implied_pooled_true_foreground_from_jaccard':jac_micro,
               'jaccard_variance_upper_bound':var_upper,'per_raster_macro':macro}
 return ans

def main():
 inds={k:get(MC+k+'/index.html') for k in ('leftMask','rightMask')}
 rows={k:set(re.findall(r'MCUCXR_\d{4}_[01]\.png',b.decode())) for k,b in inds.items()}
 assert rows['leftMask']==rows['rightMask']
 names=sorted(rows['leftMask'])
 assert len(names)==138
 with concurrent.futures.ThreadPoolExecutor(max_workers=12) as e: out=list(e.map(case,names))
 canon='\n'.join('|'.join([f,ha,hb]) for f,q,ha,hb in out).encode()
 s={k:summary([x[1][k] for x in out]) for k in out[0][1]}
 print(json.dumps({'case_count':len(out),'index_sha256':{k:hashlib.sha256(v).hexdigest() for k,v in inds.items()},
      'ordered_mask_pair_bytes_sha256':hashlib.sha256(canon).hexdigest(),'q':s,'table3':audit(s)},sort_keys=True,indent=2))

if __name__=='__main__':main()
