#!/usr/bin/env python3
"""Public Figure 5A / Figure 1D specimen source fingerprint, no image export."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from urllib.request import Request,urlopen
import json
import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter,map_coordinates

SRC={
    'older':('old-Fig1.jpg','https://pmc-oa-opendata.s3.amazonaws.com/PMC8489126.1/jcav12p6473g001.jpg',
             270367,'2c988a3b0dafb17e4cf48595291be4730b8a2ed6280c55ffb5e3421bcd2638fa'),
    'newer':('new-Fig5-reproduction.jpg','https://n.sinaimg.cn/spider20241108/103/w1080h1423/20241108/c4af-eaab0cf3fce0b3fcf50017a64f8979dd.jpg',
             214602,'0f25c2a5ccfadf5b2a7aee9e5306ff03eee3af0709891e2b3e06b279c59cf7e1'),
}
SX,SY,OX,OY=2.663674,3.386915,334.180872,84.048623


def read(pair,d):
    k,(name,url,n,h)=pair
    if d:
        b=(d/name).read_bytes()
    else:
        for i in range(3):
            try:
                with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=12) as q:
                    b=q.read()
                break
            except OSError:
                if i==2:
                    raise
    assert len(b)==n and sha256(b).hexdigest()==h
    return k,np.asarray(Image.open(BytesIO(b)).convert('L'),dtype=float)


def centered(a,b):
    a=a-a.mean()
    b=b-b.mean()
    return round(float((a*b).sum()/np.sqrt(((a*a).sum()*(b*b).sum()))),6)


def main():
    p=ArgumentParser()
    p.add_argument('--source-dir',type=Path)
    d=p.parse_args().source_dir
    with ThreadPoolExecutor(max_workers=2) as a:
        v=dict(a.map(lambda r:read(r,d),SRC.items()))
    assert v['older'].shape==(871,799) and v['newer'].shape==(1423,1080)
    o=gaussian_filter(v['older'],.8)
    n=gaussian_filter(v['newer'],2.)
    oh=o-gaussian_filter(o,5)
    nh=n-gaussian_filter(n,13)
    def scores(xshift=0,dx=0,dy=0,phase=1,block=None,exclude=True):
        y,x=np.meshgrid(np.arange(712+phase,852,3),np.arange(345+phase,507,3),indexing='ij')
        ok=np.ones(x.shape,dtype=bool)
        if exclude:
            ok &= ~((x>380)&(x<433)&(y<756) | (x>333)&(x<397)&(y>792)&(y<847))
        if block=='upper':
            ok &= y<778
        elif block=='lower':
            ok &= y>=778
        xp=x[ok]
        yp=y[ok]
        u=SX*(xp-320)+OX+dx
        v=SY*(yp-702)+OY+dy
        a=map_coordinates(n,[v,u],order=1)
        b=map_coordinates(nh,[v,u],order=1)
        return {'pixels':len(a),'grey_corr':centered(a,o[yp,xp+xshift]),
                'bandpass_corr':centered(b,oh[yp,xp+xshift])}
    hold=scores()
    assert hold['grey_corr']>.96 and hold['bandpass_corr']>.90
    controls={str(dx)+','+str(dy):scores(dx=dx,dy=dy) for dx,dy in [(-20,0),(20,0),(0,-20),(0,20)]}
    neighbors={'left':scores(xshift=-253,exclude=True),'right':scores(xshift=253,exclude=True)}
    assert max(q['bandpass_corr'] for q in [*controls.values(),*neighbors.values()])<hold['bandpass_corr']
    print(json.dumps({'hashes_sha256':{k:t[3] for k,t in SRC.items()},
                      'older_figure':'10.7150/jca.63879 Figure 1D middle',
                      'newer_figure_reproduction':'10.21147/j.issn.1000-9604.2024.05.03 Figure 5A',
                      'affine_map_old_xy_to_new':'u=SX*(x-320)+OX; v=SY*(y-702)+OY',
                      'SX_SY_OX_OY':[SX,SY,OX,OY],
                      'older_x_in_[345,507)_older_y_in_[712,852)_stride_3':True,
                      'excluded_older_overlay_regions_xyxy_open':[[380,712,433,756],[333,792,397,847]],
                      'registration_training_phase_0':scores(phase=0),
                      'different_pixel_phase_1':hold,
                      'same_transform_other_tissue_controls_phase_1':neighbors,
                      'perturbed_alignment_controls_phase_1':controls,
                      'spatial_partitions_phase_1':{k:scores(block=k) for k in ('upper','lower')}},
                     indent=2,sort_keys=True,allow_nan=False))


if __name__=='__main__':
    main()
