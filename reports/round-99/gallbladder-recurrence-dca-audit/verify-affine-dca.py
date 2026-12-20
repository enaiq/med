#!/usr/bin/env python3
"""Test affine rescaling of the published treat-all trace; optional original PNG verification."""
import argparse
import hashlib
import io
import itertools
import json
from pathlib import Path
from urllib.request import Request,urlopen

URL="https://zhgzwkssxdzzz.cma-cmc.com.cn/fileup/2095-3232/FIGURE/2023-12-02/Images/images/2095-3232-12-02-011-F004.png"
SHA="b6f81c73f8d53e04782f083637915695d2f44f15cb5bbe668b34c10a0d5569c0"
SCANS=[
    (1,(130,616.5),((203,49.5),(323,113),(347,132.5),(418,217.5))),
    (2,(798,1290),((826,48),(897,125.5),(921,155),(969,219))),
    (3,(1471,1963),((1499,39.5),(1621,109.5),(1646,127.5),(1768,229.5))),
]
DX,DY=2,3
def ends(value,delta):
    return [value-delta,value+delta]
def odds(x,L,R):
    assert L<x<R
    return (x-L)/(R-x)
def slope(a,b,L,R):
    return (b[1]-a[1])/(odds(b[0],L,R)-odds(a[0],L,R))
def envelope(a,b,L,R):
    # y and both observed x vary independently. Odds separation increases with x_b
    # and decreases with x_a. It decreases with L and R when L<x_a<x_b<R.
    # Thus its extrema, and the slope extrema, occur at corners of the box.
    vals=[slope((ax,ay),(bx,by),l,r) for ax,ay,bx,by,l,r in itertools.product(
        ends(a[0],DX),ends(a[1],DY),ends(b[0],DX),ends(b[1],DY),ends(L,DX),ends(R,DX))]
    return [round(min(vals),8),round(max(vals),8)]
def audit():
    out=[]
    for t,(L,R),p in SCANS:
        bounds=[envelope(p[i],p[i+1],L,R) for i in (0,2)]
        out.append(dict(year=t,threshold_0_1_axis_pixels=[L,R],gray_centres=p,
            threshold_at_points=[round((x-L)/(R-L),8) for x,y in p],
            local_pixel_slopes=[round(slope(p[i],p[i+1],L,R),8) for i in (0,2)],
            safe_intervals=bounds,common_slope_exists=max(a for a,b in bounds)<=min(b for a,b in bounds)))
    sim=[(x,15+100*odds(x,0,300)) for x in (24,80,133,191)]
    assert all(abs(slope(sim[i],sim[i+1],0,300)-100)<1e-10 for i in (0,2))
    return dict(PNG_SHA256=SHA,assumptions=dict(axis_x_error_px=DX,point_x_error_px=DX,point_y_error_px=DY,
               tested='Screen y = A + B * threshold_odds, with arbitrary vertical offset and positive scale'),
               panels=out,synthetic_affine_control_raw_slope=100)
def read_png(d):
    import numpy as np
    from PIL import Image
    assert hashlib.sha256(d).hexdigest()==SHA
    g=np.asarray(Image.open(io.BytesIO(d)).convert('RGB')).mean(2)
    assert g.shape==(363,2019)
    Y=np.arange(g.shape[0])
    for t,(L,R),p in SCANS:
        for x,y in p:
            for eps in (1,2,4):
                yy=Y[(abs(g[:,x]-150)<=eps)&(abs(Y-y)<=6)]
                assert len(yy)>0 and abs(float(np.median(yy))-y)<1.5,(t,x,y,eps,yy)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    m=p.add_mutually_exclusive_group()
    m.add_argument('--png',type=Path)
    m.add_argument('--online',action='store_true')
    a=p.parse_args()
    if a.online:
        with urlopen(Request(URL,headers={'User-Agent':'Mozilla/5.0'}),timeout=20) as r: d=r.read()
        read_png(d)
    elif a.png:
        read_png(a.png.read_bytes())
    print(json.dumps(audit(),ensure_ascii=False,indent=2))
if __name__=='__main__':
    main()
