#!/usr/bin/env python3
"""Digitize colored lines in Guo's publisher PDF and compare to Sutton's archived plotted points."""
import argparse
import hashlib
import itertools
import json
import subprocess
import tempfile
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from PIL import Image

GUO = "http://www.diagnoschina.com/upload_file//240910/1725929951727.pdf"
SUTTON = "https://escholarship.org/content/qt7870681j/qt7870681j.pdf"
GUO_SPEC = [
    ('guo-000.png',(133,33,900,632),(712,439,871,577)),
    ('guo-000.png',(1081,32,1847,631),(1661,440,1821,577)),
    ('guo-001.png',(104,24,888,636),(701,440,862,581)),
    ('guo-001.png',(1069,21,1853,633),(1663,437,1826,578)),
]

def extract(file,axes,legend):
 rgb=np.asarray(Image.open(file).convert('RGB')).astype(float)
 r,g,b=rgb.transpose(2,0,1); l=.299*r+.587*g+.114*b
 x0,yt,x1,yb=axes;lx,ly,lxx,lyy=legend
 a=[(l<66)&(np.maximum(np.abs(r-l),np.abs(b-l))<26),
    (b>r+70)&(b>g+65)&(b>115),
    (g>r+70)&(g>b+65)&(g>130),
    (r>g+70)&(r>b+65)&(r>115)]
 for mask in a: mask[ly:lyy+1,lx:lxx+1]=False
 m=np.full((20,4),np.nan)
 for i in range(1,21):
  x=round(x0+i*(x1-x0)/20)-(2 if i==20 else 0)
  for j,mask in enumerate(a):
   sy=yb-3 if j==0 else yb+3
   ys=np.where(mask[yt+2:sy+1,x-1:x+2].sum(axis=1)>=2)[0]+yt+2
   if len(ys) and ys[-1]-ys[0]<=16: m[i-1,j]=round(100*(yb-ys.mean())/(yb-yt),1)
 return m

def compare(old,new,i,j):
    u,v=old[i].ravel(),new[j].ravel()
    use=np.isfinite(u)&np.isfinite(v)
    d=np.abs(u[use]-v[use])
    return {
        "sutton_figure":i+2,
        "guo_panel":["2_left","2_right","3_left","3_right"][j],
        "n_compared":int(use.sum()),
        "mean_absolute_pct_point_difference":round(float(d.mean()),8),
        "max_absolute_pct_point_difference":round(float(d.max()),8),
        "pearson_r":round(float(np.corrcoef(u[use],v[use])[0,1]),8),
        "within_1_pct_point":int((d<=1).sum()),
    }

def main():
    args=argparse.ArgumentParser()
    args.add_argument("--guo",type=Path)
    opts=args.parse_args()
    with tempfile.TemporaryDirectory(prefix="med-r69-lines-") as tmp:
        td=Path(tmp)
        f=opts.guo.resolve() if opts.guo else td/"guo.pdf"
        if not opts.guo:
            with urlopen(GUO,timeout=180) as src:
                f.write_bytes(src.read())
        d=hashlib.sha256(f.read_bytes()).hexdigest()
        assert d=="21e2896e01f866ebbdd63796ac502bc24177c00d5cc0985e859b24ce3c988c72"
        subprocess.run(["pdfimages","-f","3","-l","3","-png",str(f),str(td/"guo")],check=True)
        old=np.array(json.loads(Path(__file__).with_name("sutton-plot-samples.json").read_text()),float)
        assert old.shape == (4,20,4)
        new=np.array([extract(td/file,bounds,legend) for file,bounds,legend in GUO_SPEC])
        a=np.abs(old-new)
        result={
            "guo_source":GUO,
            "guo_sha256":d,
            "sutton_source":SUTTON,
            "sutton_pdf_physical_pages":[13,14,15,16],
            "integer_feature_counts":list(range(1,21)),
            "color_order":["overall_black","ERPR_blue","HER2_green","TN_red"],
            "max_points_per_figure":80,
            "same_condition_aggregate":{
                "n_compared":int(np.isfinite(a).sum()),
                "mean_absolute_pct_point_difference":round(float(np.nanmean(a)),8),
                "max_absolute_pct_point_difference":round(float(np.nanmax(a)),8),
                "within_1_pct_point":int((a<=1).sum()),
            },
            "all_matching_and_mismatched_panel_pairs":[compare(old,new,i,j) for i,j in itertools.product(range(4),repeat=2)],
        }
        print(json.dumps(result,indent=2))

if __name__ == "__main__":
    main()

