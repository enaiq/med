#!/usr/bin/env python3
"""Native vector-ink readout, source page 6 only; requires PyMuPDF."""
from pathlib import Path
import statistics,fitz
from argparse import ArgumentParser
import json
P=ArgumentParser()
P.add_argument("pdf",type=Path)
args=P.parse_args()
doc=fitz.open(args.pdf)
paths=doc[5].get_drawings()
panels={
 "All":(0,0,[80,60,40],"red",[7,12,23,29,29]),
 "Nasopharynx":(0,2,[80,60,40,20],"red",[28,17,21,20,14]),
 "Lung":(2,2,[60,40,20],"red",[7,12,23,29,29]),
 "Bone":(3,0,[50,40,30],"red",[28,17,21,20,14]),
 "Melanoma of skin":(3,1,[70,60,50,40,30],"red",[28,17,21,20,14]),
 "Cervix":(3,3,[80,60,40],"green",[28,17,21,20,14]),
 "Testis":(4,3,[80,60,40],"blue",[60,10,10,10,10]),
 "Brain":(5,2,[60,50,40,30,20,10],"red",[28,17,21,20,14]),
 "Thyroid":(5,3,[100,90,80,70,60],"red",[28,17,21,20,14]),
}
expected={"All":43.7,"Nasopharynx":56.2,"Lung":28.7,"Bone":39.5,
 "Melanoma of skin":50.3,"Cervix":66.9,"Testis":80.7,"Brain":37.7,"Thyroid":92.9}
out=[]
for n,(row,col,v,color,w) in panels.items():
 x=[73.72,192.4,311.08,431.34][col]
 xfirst=[77.416,196.097,314.774,435.040][col]
 ticks=[]
 for p in paths:
  r=p['rect']
  if p['fill']==(0.,0.,0.) and x-3.0<r.x0<x-1.9 and 2.1<r.width<2.6 and .14<r.height<.36 and 83+row*90<r.y0<152+row*90:
   ticks.append((r.y1+r.y0)/2)
 ticks=sorted(ticks)
 assert len(ticks)==len(v),n
 b=(v[-1]-v[0])/(ticks[-1]-ticks[0]); a=v[0]-b*ticks[0]
 ud=[]
 for i in range(5):
  up=[]
  for delta in ([.2,.45,.85] if i==0 else [-.2,-.45,-.85] if i==4 else [-.2,.2,-.45,.45]):
   xx=xfirst+23.67475*i+delta
   yy=[]
   for q in paths:
    r=q['rect']; f=q['fill']
    if not f or r.width<3.5 or not (r.x0<xx<r.x1 and 81+row*90 < r.y0 < 152+row*90): continue
    test= (f[0]>.7 and f[1]<.4 and f[2]<.4) if color=="red" else (f[1]>.5 and f[0]<.55 and f[2]<.5) if color=="green" else (f[2]>.4 and f[0]<.3 and f[1]<.52)
    if not test:continue
    for e in q['items']:
     if e[0]!='l':continue
     s,t=e[1:]
     if min(s.x,t.x)<xx<max(s.x,t.x) and abs(s.x-t.x)>.06:
      frac=(xx-s.x)/(t.x-s.x)
      yy.append(s.y+frac*(t.y-s.y))
   if yy:
    up.append((delta,a+b*statistics.median(yy),len(yy),max(yy)-min(yy)))
  if up:
   # average symmetric samples around age-node center; endpoint bias is bounded
   vv=statistics.mean(q[1] for q in up)
  else: vv=None
  ud.append(vv)
 if None not in ud:
  ow=sum(a*b for a,b in zip(ud,[7,12,23,29,29]))/100
  nw=sum(a*b for a,b in zip(ud,w))/100
  assert abs(nw-expected[n])<.25
 else: ow=nw=None
 out.append({"panel":n,"trace_color":color,"vertical_tick_pairs":[[val,round(px,4)] for val,px in zip(v,ticks)],
  "age_curve_5_y":[round(y,5) if y is not None else None for y in ud],
  "under_2018_standard_weights":round(ow,5) if ow is not None else None,
  "under_2024_declared_weights":round(nw,5) if nw is not None else None,
  "2024_table2":expected[n],
  "reconstruction_vs_print_abs_point_difference":round(abs(nw-expected[n]),5) if nw is not None else None})
assert sum(z["under_2024_declared_weights"] is not None for z in out)==8
print(json.dumps(out,ensure_ascii=False,indent=2))
