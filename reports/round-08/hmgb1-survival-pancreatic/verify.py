#!/usr/bin/env python3
"""Audit visible KM steps in Kang et al. 2017, figures 3A and 4A.
Requires Pillow and NumPy. Also enumerates ordinary KM-compatible risk sets.
"""
import argparse,hashlib,io,json,math,urllib.request
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import numpy as np
from PIL import Image, ImageFilter

ART='10.1038/cr.2017.51'
PMC='https://pmc-oa-opendata.s3.amazonaws.com/PMC5518983.1/'
MEDIA='https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fcr.2017.51/MediaObjects/41422_2017_Article_BFcr201751_Fig'
S={
 'pmc3.jpg':(PMC+'cr201751f3.jpg','6c6bbf97965b3edaec48f62d1340a700891499e0ce9195d1d96ad44419b9638a'),
 'pmc4.jpg':(PMC+'cr201751f4.jpg','837fbbc8d540c4b7a419f2e36a1b40c15463a2218973ffaba80ca391ad212d1f'),
 'pub3.jpg':(MEDIA+'3_HTML.jpg','b2cbe31d5a3d3c31449e6e255149259706872b3d90e3ebeb3b2014c3da68622b'),
 'pub4.jpg':(MEDIA+'4_HTML.jpg','38f288a3f193c195eb15f66a747d51f8aa3ae40e247e8695b70637d5f07d78d4'),
 'pmc.pdf':(PMC+'PMC5518983.1.pdf','76323dd7aa9d74242ab5387197ca6debee89f899aed087bd79e101686262dda5'),
 'pub.pdf':('https://www.nature.com/articles/cr201751.pdf','4e4b804fc316f2100adef49d638a57179fb41dad1c79f09256f1252f4f20495f')
}

def get(n,cache):
 u,h=S[n]; p=cache/n
 if p.is_file(): b=p.read_bytes()
 else:
  with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=42) as r:b=r.read()
 if hashlib.sha256(b).hexdigest()!=h:raise ValueError('Unexpected source bytes '+n)
 if not p.is_file():p.write_bytes(b)
 return b

def curves(rgb):
 r,g,b=rgb.astype(np.int16).transpose(2,0,1)
 return {'green':((g-r)>45)&((g-b)>35)&(g>100),
         'red':((r-g)>75)&((r-b)>70)&(r>150),
         'yellow':(r>185)&(g>155)&((g-b)>55)&((r-b)>75)&(np.abs(r-g)<78)}

def part(m,box):
 x,y,u,v=box
 yy,xx=np.where(m[y:v,x:u])
 if len(xx)==0: raise ValueError(f'empty mask in {box}')
 return {'box_xyxy':box,'pixels':len(xx),'median_x':float(np.median(xx+x)),'median_y':float(np.median(yy+y))}

def fig3(b,rev):
 rgb=np.array(Image.open(io.BytesIO(b)).convert('RGB'))
 m=curves(rgb)
 if rev=='pmc':
  axis={'x0':72.,'x12':189.,'y100':103.,'y0':189.}
  last=(175,96,186,162); cross=(158,143,176,149)
 else:
  axis={'x0':65.,'x12':170.,'y100':92.,'y0':170.}
  last=(157,86,166,147);cross=(143,128,160,136)
 end={}
 for key,tag in [('green','H3_Ab'),('yellow','IL6_Ab'),('red','IgG')]:
  out=part(m[key],last)
  out['percent_visible']=100*(axis['y0']-out['median_y'])/(axis['y0']-axis['y100'])
  end[tag]=out
 s=part(m['red'],cross)
 s['week_estimate']=12*(s['median_x']-axis['x0'])/(axis['x12']-axis['x0'])
 return {'image_width_height':list(rgb.shape[:2][::-1]),'manual_axis_pixel_centres':axis,'terminal_plateaux':end,'IgG_crossing_50':s}

def fig4(b,rev):
 rgb=np.array(Image.open(io.BytesIO(b)).convert('RGB'))
 m=curves(rgb)
 if rev=='pmc':
  known={'y100':99.,'y0':182.}; base=(80,94,90,103); low=(96,104,99,111)
 else:
  known={'y100':101.,'y0':186.};base=(82,97,92,105);low=(98,106,101,114)
 p0=part(m['green'],base);p1=part(m['green'],low)
 drop=100*(p1['median_y']-p0['median_y'])/(known['y0']-known['y100'])
 return {'image_width_height':list(rgb.shape[:2][::-1]),'manual_axis_pixel_centres':known,
         'KCHT9_initial_green_plateau':p0,'KCHT9_first_lower_green_plateau':p1,
         'first_drop_percentage_points':drop,'minimum_first_death_drop_if_n5':20.}

def logrank_range(ends):
 feasible=[]
 def possible(n,s,t):
  for r in range(n+1):
   for d in range(r+1):
    if (d==0 if s==t else (r>0 and s*(r-d)==t*r)): yield r,d
 def rec(steps,p,q,N,M,O=0.,V=0.,path=()):
  if not steps:
   if V>0:feasible.append((math.erfc(abs(O)/math.sqrt(2*V)), path))
   return
  p1,q1=steps[0]
  assert p1<=p and q1<=q
  for (h,d),(l,e) in product(possible(N,p,p1),possible(M,q,q1)):
   n=h+l;k=d+e
   if n==0 or k==0: continue
   v=(h*l*k*(n-k))/(n*n*(n-1)) if n>1 else 0.
   rec(steps[1:],p1,q1,h-d,l-e,O+(d-h*k/n),V+v,path+((h,l,d,e),))
 rec(ends,F(1),F(1),10,10)
 lo=min(feasible);hi=max(feasible)
 return {'feasible_paths_nonzero_variance':len(feasible),'min_p':lo[0],
  'min_p_risk_event_history':lo[1],'max_p':hi[0],
  'columns_per_event':['IgG_at_risk','treatment_at_risk','IgG_events','treatment_events']}

def texture_controls(image):
 im=Image.open(io.BytesIO(image)).convert('L')
 hi=np.array(im).astype(float)-np.array(im.filter(ImageFilter.GaussianBlur(1.35)))
 cases = {
  'E_KCH_two_channels':('same_field',[26,248],[128,248]),
  'F_KCH_two_channels':('same_field',[26,367],[128,367]),
  'G_KCHT9_two_channels':('same_field',[442,483],[544,483]),
  'E_KCH_vs_KCHR':('different_labeled_groups',[26,248],[232,248]),
  'E_KCH_vs_KCHT9':('different_labeled_groups',[26,248],[442,248]),
  'G_KCH_vs_KCHR':('different_labeled_groups',[26,483],[232,483]),
  'G_KCHR_vs_KCHT9':('different_labeled_groups',[232,483],[442,483]),
  'E_KCH_vs_G_KCHT9':('different_labeled_groups',[26,248],[442,483])
 }
 out={}
 for label,(group,(u,v),(x,y)) in cases.items():
  a=hi[v:v+48,u:u+64]
  best=max((float(np.corrcoef(a.ravel(),hi[y+dy:y+dy+48,x+dx:x+dx+64].ravel())[0,1]),dx,dy)
           for dx,dy in product(range(-3,4),repeat=2))
  out[label]={'classification':group,'source_patch_top_left_xy':[u,v],
              'comparison_patch_nominal_top_left_xy':[x,y],'patch_width_height':[64,48],
              'max_pearson_highpass':best[0],'best_dx_dy':best[1:]}
 return out

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--cache',type=Path,default=Path('.hmgb1-sources'))
 a=p.parse_args();a.cache.mkdir(exist_ok=True,parents=True)
 source={k:get(k,a.cache) for k in S}
 levels=[(F(4,5),F(1)),(F(3,5),F(1))]
 out={'doi':ART,'source_files':{k:{'url':u,'sha256':h} for k,(u,h) in S.items()},
      'fig3A':{k:fig3(source[k+'3.jpg'],k) for k in ('pmc','pub')},
      'fig4A':{k:fig4(source[k+'4.jpg'],k) for k in ('pmc','pub')},
      'reconstruction_assumption':'No unshown events, 10 per group, ordinary unweighted KM and two-sided Mantel-Cox.',
      'figure_3A_printed_n_each':10,'figure_4A_graph_printed_n_each_vs_caption':{'graph':10,'caption':5},
      'Fig4_texture_controls_on_archive_image':texture_controls(source['pmc4.jpg']),
      'IgG_H3':logrank_range(levels+[(F(2,5),F(1))]),
      'IgG_IL6_tie':logrank_range(levels+[(F(2,5),F(4,5))]),
      'IgG_IL6_IgG_first':logrank_range(levels+[(F(2,5),F(1)),(F(2,5),F(4,5))]),
      'IgG_IL6_IL6_first':logrank_range(levels+[(F(3,5),F(4,5)),(F(2,5),F(4,5))])}
 print(json.dumps(out,indent=2,allow_nan=False))

if __name__=='__main__':main()
