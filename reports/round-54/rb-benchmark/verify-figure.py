#!/usr/bin/env python3
"""Read box-body positions in the untouched publication JPEG, y increases down."""
import argparse,hashlib,json,urllib.request
from pathlib import Path
from PIL import Image
import numpy as np

URL='https://journal.gzzoc.org.cn/storage/upload/public/2026/01/05/893cd1dd84394e7491c11b8a4d7fabe32008006001143451648.jpg'
LABELS='ANXA4 CCDC146 CDC20 CLIC1 DPP4 ESRRB FMN2 HES6 HSPA2 SALL1 IRS1 ZNF385B'.split()
AUTHOR_HI=set('SALL1 DPP4 CDC20 HES6 FMN2 CLIC1 HSPA2'.split())

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=Path('geo'));p.add_argument('--download',action='store_true');a=p.parse_args()
 f=a.cache/'Sh-Fig4.jpg'
 if not f.is_file():
  if not a.download:p.error('missing publication JPEG')
  a.cache.mkdir(parents=True,exist_ok=True);urllib.request.urlretrieve(URL,f)
 im=np.asarray(Image.open(f).convert('RGB'))
 assert im.shape==(3108,3213,3)
 R,G,B=(im[:,:,i].astype('int16') for i in range(3))
 pal=[(B>R+18)&(B>G+10)&(R<135)&(B<200),(R>G+37)&(np.abs(G-B)<29)&(R>145)&(R<246)]
 out={}
 for j,g in enumerate(LABELS):
  d={}
  for k,(group,x) in enumerate(zip(['Normal_blue','RB_red'],[1949+round(91.4*j),1985+round(91.4*j)])):
   co=pal[k][2190:2865,x-10:x+11].sum(1)
   y=np.flatnonzero(co>10)
   assert len(y)>0
   dk=(im[2190:2865,x-10:x+11,:].max(2)<75).sum(1)
   med=[int(v)+2190 for v in np.flatnonzero(dk>=15) if 4<=v<len(co)-5 and co[v-4:v].max()>=8 and co[v+1:v+5].max()>=8]
   d[group]={'x_center':x,'box_y_extent':[int(min(y))+2190,int(max(y))+2190],'internal_dark_median_rows_if_detected':med}
  b,r=(d[k]['box_y_extent'] for k in ['Normal_blue','RB_red'])
  sign=1 if r[1]<b[0] else -1 if b[1]<r[0] else 0
  d['box_curve_tumor_direction']=sign;d['results_text_tumor_direction']=1 if g in AUTHOR_HI else -1
  out[g]=d
 bad=[g for g,d in out.items() if d['box_curve_tumor_direction']!=d['results_text_tumor_direction']]
 print(json.dumps({'original_url':URL,'sha256':hashlib.sha256(f.read_bytes()).hexdigest(),'dimensions':[3213,3108],'axes_calibration':'larger pixel y is lower plotted expression; original blue=Normal/red=RB','figure_panel_4E':out,'disagreements':bad},sort_keys=True,indent=2))
