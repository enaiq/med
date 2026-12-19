#!/usr/bin/env python3
"""Adversarial pixel-coordinate errors for the two strict published Fig. 2 subsets."""
import argparse
from math import acos, asin, cos, sqrt
import json
from pathlib import Path

import fitz
import numpy as np
from scipy.ndimage import binary_fill_holes, center_of_mass, label

from verify import image, read

PANEL_CALIBRATION={
    "Fig2C_MCI":(203,1381,198.7,1156.8,2084.,1962.,146,106),
    "Fig2D_AD":(1640,2796,1626.4,1231.7,2076.,1941.7,193,125),
}

def extract(a,panel):
    lo,hi,xt,xk,yt,yk,N,n=PANEL_CALIBRATION[panel]
    ylo,yhi=1512,2215
    r,g,b=a[ylo:yhi,lo:hi].transpose(2,0,1)
    red=(r-g>55)&(r-b>55)&(r>145)
    L,q=label(binary_fill_holes(red)&~red,np.ones((3,3)))
    size=np.bincount(L.ravel(),minlength=q+1)
    i=np.flatnonzero((size>=175)&(size<=300))
    yc,xc=np.array(center_of_mass(L>0,L,i)).T
    assert len(xc)==n
    return (xc+lo-xt)/xk, .4-(yc+ylo-yt)/yk, xk,yk,N

def calc(x,y,xk,yk,N):
    n=len(x)
    mx=float(x.mean())
    cx,cy=x-mx,y-y.mean()
    u,v=np.linalg.norm(cx),np.linalg.norm(cy)
    abs_r=np.clip(abs(cx@cy/(u*v)),0,1)
    rows=[]
    for pixels in (0,2,5,10,15,20):
        dx,dy=pixels/xk,pixels/yk
        ex,ey=sqrt(n)*dx, sqrt(n)*dy
        assert ex<u and ey<v
        angle=max(0,acos(abs_r)-asin(ex/u)-asin(ey/v))
        rho_max=cos(angle)
        sse_min=(u-ex)**2*(1-rho_max**2)
        tss_max=(u+ex)**2+(N-n)*(max(mx,1-mx)+dx)**2
        rows.append({"error_per_axis_pixels":pixels,"bound_observed_pearson_squared":round(rho_max**2,8),
                     "bound_completed_centered_R2_best_affine":round(1-sse_min/tss_max,8),
                     "bounded_min_SSE":round(sse_min,8),"bounded_max_TSS":round(tss_max,8)})
    return {"detected_n":n,"assumed_completed_n":N,"detected_x_mean":round(mx,8),
            "centered_x_l2":round(u,8),"centered_y_l2":round(v,8),
            "calibrated_pixels_per_unit_xy":[xk,yk],"results":rows}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path)
    args=p.parse_args()
    d=fitz.open(stream=read("article.pdf",args.source_dir),filetype="pdf")
    a=image(d[4])
    r={j:calc(*extract(a,j)) for j in PANEL_CALIBRATION}
    assert all(r[j]["results"][3]["bound_completed_centered_R2_best_affine"]<.90 for j in r)
    print(json.dumps(r,indent=2,ensure_ascii=False,sort_keys=True))
if __name__=="__main__":main()
