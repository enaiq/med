#!/usr/bin/env python3
"""Compare the validation-loss traces in two versions of the Jabli Figure 4."""
import hashlib, io, json
from urllib.request import Request,urlopen
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from PIL import Image

# Approximate guides, visually registered to tick marks in the native publisher images:
# (epoch-zero x, epoch-100 x, y=0, y=1 in the MIRIAD loss panel, y clip).
PANELS={
 '2025-06':('https://www.walshmedicalmedia.com/articles-images-2025/ipjnn-approach-15025-g004.png',
            '65a8ba19f76938bb22ddb2030be40ed75596317942095a907333a811d18823c4',
            (48,483,771,592,562,780)),
 '2025-12':('https://www.frontiersin.org/files/Articles/1664418/xml-images/fnins-19-1664418-g004.webp',
            '369ea23071842795811a237d37344c4e85421a946191dc1bea40746f7b7bc23e',
            (106,839,1514,1075,850,1530)),
}
def scan(it):
    name,(url,h,p)=it
    with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=27) as f: b=f.read()
    sha=hashlib.sha256(b).hexdigest()
    assert sha==h,'Publisher image encoding changed'
    im=Image.open(io.BytesIO(b)).convert('RGB')
    a=np.asarray(im,dtype=np.int16)
    x0,x100,y0,y1,yt,yb=p
    assert x0<x100<im.width and 0<=yt<yb<=im.height
    r,g,bl=np.moveaxis(a[yt:yb],-1,0)
    warm=(r-g>8)&(g-bl>10)&(r-bl>22)&(g>72)
    def metric(x):
        ix=np.flatnonzero(warm[:,x])
        return [] if not len(ix) else [(y0-(yt+int(q)))/(y0-y1) for q in ix]
    out={}
    for lo,hi in ((60,75),(64,72),(66,70)):
        xx=range(round(x0+(x100-x0)*lo/100),round(x0+(x100-x0)*hi/100)+1)
        pts=[(x,metric(x)) for x in xx]
        pts=[(x,max(m)) for x,m in pts if m]
        if pts:
            imax,ymax=max(pts,key=lambda z:z[1])
            med=float(np.median([y for x,y in pts]))
            out[f'{lo}-{hi}']=dict(candidate_validation_trace_columns=len(pts),
                maximum_approximate_loss=ymax,
                median_of_column_top_approximate_loss=med,
                max_nearest_epoch=100*(imax-x0)/(x100-x0))
    return name,dict(source=url,sha256=sha,bytes=len(b),image_size=im.size,manual_guides=p,approximate_loss_windows=out)
if __name__=='__main__':
    with ThreadPoolExecutor() as e:
        d=dict(e.map(scan,PANELS.items()))
    print(json.dumps(d,indent=2,sort_keys=True))
