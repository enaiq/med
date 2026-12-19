#!/usr/bin/env python3
"""Publication raster only; no patient data."""
import argparse, hashlib, io, itertools, json, urllib.request
from pathlib import Path
import numpy as np
from PIL import Image

URL="https://www.med-sci.cn/cgzcx/article/cjmri-202510/images/1674-8034-16-10-013-F004.png"
SHA="ff7317bcfa60066864e8e7de99c861ee822cc50de6ed9f1a346db6aa16aa6c8f"
X0,X1,Y0,Y1=581,899,333,34
def bands(coord, lo, hi):
    ct=np.bincount(coord)
    q=float(np.quantile(ct[ct>0],.84))
    chosen=np.where(ct>max(6,q))[0]
    runs=[]
    for _,g in itertools.groupby(enumerate(chosen),key=lambda z:int(z[1])-z[0]):
        seq=[int(j) for _,j in g]
        if seq[0]<lo or seq[-1]>hi: continue
        runs.append([seq[0],seq[-1],float(np.average(seq,weights=ct[seq]))])
    return runs
def res(centers,n,z0,z1):
    coords=np.asarray(centers)
    k=np.round((coords-z0)*n/(z1-z0))
    e=coords-(z0+(z1-z0)*k/n)
    return {"max":float(np.max(np.abs(e))),"rms":float(np.sqrt(np.mean(e*e)))}
def rank(centers,lo,hi,z0,z1):
    a=[[n,res(centers,n,z0,z1)["max"]] for n in range(lo,hi+1)]
    return sorted(a,key=lambda z: (z[1],z[0]))
def main():
    p=argparse.ArgumentParser(); p.add_argument("png",nargs="?",type=Path); a=p.parse_args()
    if a.png:
        b=a.png.read_bytes()
    else:
        req=urllib.request.Request(URL,headers={"User-Agent":"Mozilla/5.0"})
        with urllib.request.urlopen(req,timeout=45) as w: b=w.read()
    h=hashlib.sha256(b).hexdigest()
    assert h==SHA,h
    rgb=np.asarray(Image.open(io.BytesIO(b)).convert("RGB"),dtype=np.int16)
    assert rgb.shape==(433,945,3)
    R,G,B=rgb.transpose(2,0,1); Y,X=np.ogrid[:433,:945]
    masks={"blue":(B-R>=16)&(B-G>=8)&(R<130)&(B<195),"green":(G-R>=12)&(G-B>=12)&(R<160)&(G<195)}
    out={}; xy={}
    for color,mask in masks.items():
        bounds=(X>=X0-1)&(X<=X1+1)&(Y>=Y1-2)&(Y<=Y0+2)&~((X>=759)&(Y>=242))
        mask&=bounds
        y,x=np.where(mask); xy[color]=(y,x)
        out[color]={"x_bands":bands(x,X0+5,X1-4),"y_bands":bands(y,Y1+5,Y0-4)}
    def center(k,axis):
        return [row[2] for row in out[k][axis+"_bands"]]
    both=center("blue","x")+center("green","x"); yc=center("blue","y")
    rows={"fixed_anchor_combined_x_best_to_141":rank(both,1,141,X0,X1)[:5],
          "fixed_anchor_combined_x_best_to_80":rank(both,1,80,X0,X1)[:5],
          "fixed_anchor_blue_y_best_to_80":rank(yc,1,80,Y0,Y1)[:5],
          "x_residuals_at_table_negative_n_60":res(both,60,X0,X1),
          "x_residuals_at_candidate_negative_n_119":res(both,119,X0,X1),
          "y_residuals_at_table_positive_n_21":res(yc,21,Y0,Y1),
          "y_residuals_at_candidate_positive_n_22":res(yc,22,Y0,Y1)}
    x=X0+(X1-X0)*23/119; y=Y0+(Y1-Y0)*15/22
    yy,xx=xy["blue"]
    dist=np.hypot(xx-x,yy-y); j=int(np.argmin(dist))
    joint={"table_percent_sensitivity_specificity":[100*15/22,100*96/119],
           "expected_pixel_23_of_119_fpr_15_of_22_tpr":[x,y],
           "closest_blue_xy":[int(xx[j]),int(yy[j])],"distance_px":float(dist[j])}
    print(json.dumps({"source_sha256":h,"axes":[X0,X1,Y0,Y1],"raster_bands":out,
                      "fixed_anchor_grid":rows,"table_point":joint},sort_keys=True,indent=2))
if __name__=="__main__": main()
