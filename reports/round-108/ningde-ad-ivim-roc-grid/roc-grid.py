#!/usr/bin/env python3
"""Recover empirical rate grid compatibility from published aggregate ROC raster."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import numpy as np
from PIL import Image

SHA256="6e2e5c4a567495d1fe8ee2be2bd6f91bf97eae77ca8d30ad6fb6d12b9ad8aba7"
# Axis-spine windows and data-box limits were read from source at native resolution.
# Following columns: Chinese-table true pos/neg, English-abstract pos/neg.
PANEL={
 "2A-1":{"axes_window":[88,104,500,446],"paper":[22,38],"abstract_swapped":[23,37]},
 "2B-1":{"axes_window":[690,705,1105,449],"paper":[45,15],"synthetic_one_case_other_class":[44,16]},
 "2C-1":{"axes_window":[1302,1317,1717,449],"paper":[23,15],"abstract_swapped":[22,15]},
}
THRESHOLDS=(-2,0,3)

def source(path):
    raw=path.read_bytes()
    assert len(raw)==384204 and hashlib.sha256(raw).hexdigest()==SHA256
    m=np.asarray(Image.open(io.BytesIO(raw)).convert("RGB")).astype(int)
    assert m.shape==(1623,1774,3)
    return m

def argtick(m,c,limits,left_axis):
    a,b=limits
    if left_axis:
        vals=m[c-14:c+15,a:b].mean((1,2))
        return c-14+int(np.argmin(vals))
    vals=m[a:b,c-10:c+11].mean((0,2))
    return c-10+int(np.argmin(vals))

def clusters(a,max_gap):
    if len(a)==0:
        return []
    return np.split(a,np.where(np.diff(a)>max_gap)[0]+1)

def center_of_long_runs(M,transpose=False,min_run=13):
    # Each plateau has >=13 mask pixels, with <=2 missing pixels per interior gap.
    if transpose:
        M=M.T
    hit=[]
    for i,row in enumerate(M):
        qq=clusters(np.flatnonzero(row),3)
        if max((len(seq) for seq in qq),default=0)>=min_run:
            hit.append(i)
    return [float(np.median(g)) for g in clusters(np.asarray(hit,dtype=int),1)]

def grid(P,n,origin,L,reverse):
    cells=[]
    for p in P:
        d=(origin-p) if reverse else (p-origin)
        k=max(0,min(n,round(d*n/L)))
        pred=origin-k*L/n if reverse else origin+k*L/n
        cells.append({"pixel_position":p,"nearest_numerator":k,"pixel_residual":round(float(abs(p-pred)),6)})
    residuals=[c["pixel_residual"] for c in cells]
    return {"denominator":n,"cells":cells,"n":len(cells),
            "median_pixel_residual":round(float(np.median(residuals)),6) if cells else None,
            "maximum_pixel_residual":max(residuals,default=None)}

def replay(m):
    r,g,b=m.transpose(2,0,1)
    out={}
    for label,params in PANEL.items():
        xb,xl,xr,yb=params["axes_window"]
        yt=[argtick(m,35+80*i,(xb-10,xb-1),True) for i in range(6)]
        xt=[argtick(m,round(xl+(xr-xl)*i/5),(yb+1,yb+9),False) for i in range(6)]
        ylen,ytop=map(float,np.polyfit(np.arange(6)/5,yt,1))
        xlen,xleft=map(float,np.polyfit(np.arange(6)/5,xt,1))
        per={}
        for e in THRESHOLDS:
            per[str(e)]={}
            masks={"blue":(b-r>9+e)&(b-g>2)&(g-r>4),
                   "orange":(r-b>17+e)&(r-g>7)&(g-b>4)}
            for color,mask in masks.items():
                ymin=40
                xmin=xl-2
                local=mask[ymin:389,xmin:xr+2]
                py=[i+ymin for i in center_of_long_runs(local)]
                px=[i+xmin for i in center_of_long_runs(local,transpose=True) if xl+3<i+xmin<xr-3]
                item={}
                for name,nn in params.items():
                    if name=="axes_window":
                        continue
                    a,z=nn
                    item[name]={"sensitivity_y":grid(py,a,ytop+ylen,ylen,True),
                        "false_positive_rate_x":grid(px,z,xleft,xlen,False)}
                per[str(e)][color]=item
        out[label]={"axis_tick_y_top_to_bottom":yt,"axis_tick_x_left_to_right":xt,
                    "scale":{"y_top":round(ytop,6),"y_length":round(ylen,6),
                             "x_left":round(xleft,6),"x_length":round(xlen,6)},
                    "thresholds":per}
    # Synthetic positive/negative calibration using known 22-person y grid.
    y=[30+400*(1-k/22)+offset for k,offset in [(9,.4),(11,-.3),(13,.5)]]
    good=grid(y,22,430,400,True)
    bad=grid(y,23,430,400,True)
    assert good["maximum_pixel_residual"]<=.5 and bad["maximum_pixel_residual"]>8
    return {"source_SHA256":SHA256,"source_size":[1774,1623],
            "panels":out,"synthetic_control":{"correct_denominator":good,"other_denominator":bad}}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--source',type=Path,required=True,help='Local copy of the official Fig. 2 raster')
    a=ap.parse_args()
    print(json.dumps(replay(source(a.source)),indent=2,sort_keys=True))

if __name__=="__main__":main()
