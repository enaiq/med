#!/usr/bin/env python3
"""Native-pixel cross-check of the LMCP curve in the published ROC Fig. 3A."""
import argparse, hashlib, itertools, json
from pathlib import Path
import fitz
import numpy as np

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('publisher_pdf',type=Path)
path=p.parse_args().publisher_pdf
assert hashlib.sha256(path.read_bytes()).hexdigest()=='181460981534bbd2840c122e162bba77b7201eff564da85c3e8e6697602e1e15'
with fitz.open(path) as d:
    assert 55 in [x['xref'] for x in d[7].get_image_info(xrefs=True)]
    p=fitz.Pixmap(d,55)
    assert (p.width,p.height,p.n)==(1540,480,3)
    native_sha=hashlib.sha256(p.samples).hexdigest()
    assert native_sha=='690efb79182912a4e879039e420941caac0cb975954baaddff7cc46589e8b120'
    im=np.frombuffer(p.samples,dtype='u1').reshape(p.height,p.width,p.n).astype('i2')

r,g,b=im.transpose(2,0,1)
purple=((r-g>=15)&(b-g>=8)&(r-b>=0)&(r-b<=25)&(r<=190))
legends={'LMCP':[374,51,397,56],'RSCP':[374,86,397,93],
    'LSCP':[374,122,398,128],'RMCP':[374,157,398,162]}
lc={n:int(purple[y0:y1,x0:x1].sum()) for n,(x0,y0,x1,y1) in legends.items()}
assert lc=={'LMCP':22,'RSCP':0,'LSCP':0,'RMCP':0}
black=(im.max(axis=2)<=45)
xticks=np.flatnonzero(black[382,110:316])+110
yr=np.flatnonzero(black[110:383,105:109].all(axis=1))+110
yruns=[k.tolist() for k in np.split(yr,np.flatnonzero(np.diff(yr)!=1)+1) if len(k)>0]
assert xticks.tolist()==[110,151,192,233,274,315]
assert len(yruns)==6 and yruns[0]==[117,118] and yruns[-1]==[380,381]
axis=left,top,right,bottom=110,118,315,381
ys,xs=np.nonzero(purple[top:bottom+1,left:right+1])
pts=np.c_[xs+left,ys+top]

def distance(sens,spec,box):
    x0,y0,x1,y1=box
    q=np.array([x0+(x1-x0)*(1-spec),y1-(y1-y0)*sens])
    dist=np.linalg.norm(pts-q,axis=1)
    k=int(dist.argmin())
    return {'projected_native_px':q.tolist(),'nearest_purple_native_px':pts[k].tolist(),
            'distance_native_px':float(dist[k])}
def candidate(sens,spec):
    z=distance(sens,spec,axis)
    tests=[distance(sens,spec,np.array(axis)+eps)['distance_native_px']
        for eps in itertools.product([-1,0,1],repeat=4)]
    return dict(sensitivity=sens,specificity=spec,**z,axis_endpoints_pm1px_distance_range=[min(tests),max(tests)])
target=candidate(21/22,30/35)
quoted=candidate(30/35,21/22)
assert target['axis_endpoints_pm1px_distance_range'][1]<2 and quoted['axis_endpoints_pm1px_distance_range'][0]>10
print(json.dumps({'raster_sha256':native_sha,'axis_bounds_xyxy':axis,
    'x_tick_centers_native_px':xticks.tolist(),'y_tick_native_px_runs':yruns,
    'legend_boxes_xyxy_half_open':legends,'legend_purple_samples':lc,'patient_positive':target,
    'printed_sensitivity_specificity_order':quoted},ensure_ascii=False,indent=2,sort_keys=True))
