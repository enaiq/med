#!/usr/bin/env python3
"""Compare the published IgM and IgG bar geometries, separately from fluorescence panels."""
import argparse
from hashlib import sha256
import io
import json
from pathlib import Path
from urllib.request import Request,urlopen
from zipfile import ZipFile

import cv2
import fitz
import numpy as np
from PIL import Image

S=json.loads(Path(__file__).with_name('figure-sources.json').read_text())
GROUPS=['Early-LUAD','BLD','NHC']
cv2.setNumThreads(1)


def load_files(folder):
    out={}
    for name,b in S['files'].items():
        if folder: x=(folder/name).read_bytes()
        else:
            with urlopen(Request(b['url'],headers={'User-Agent':'published-research-audit/1.0'}),timeout=90) as f:
                x=f.read()
        assert sha256(x).hexdigest()==b['sha256'],name
        out[name]=x
    return out


def margin_crop(im):
    a=np.asarray(im)
    mask=a.min(-1)<245
    xs=np.flatnonzero(mask.sum(axis=0)>3)
    ys=np.flatnonzero(mask.sum(axis=1)>3)
    return np.asarray(im.crop((int(xs[0]),int(ys[0]),int(xs[-1]+1),int(ys[-1]+1))))


def panels(files):
    m=fitz.open(stream=files['lu.pdf'],filetype='pdf')
    z=ZipFile(io.BytesIO(files['lusupp.zip']))
    sf=z.read(S['locator']['supplement_member'])
    s=fitz.open(stream=sf,filetype='pdf')
    p=m[6]
    graphic=m.extract_image(464)
    raw=graphic['image']
    assert p.get_images(full=True)[0][0]==464 and graphic['ext']=='jpeg'
    ma=Image.open(io.BytesIO(raw)).convert('RGB')
    assert ma.size==(1291,2664)
    xrefs=S['locator']['supplement_objects_left_to_right']
    regs=S['locator']['regions_main_xyxy_pixels']
    assert 'IgG type' in s[0].get_text()
    ss=[i for i in s[0].get_image_info(xrefs=True) if i['xref'] in xrefs]
    assert [i['xref'] for i in sorted(ss,key=lambda d:d['bbox'][0])]==xrefs
    imgs1=[np.array(ma.crop(q)) for q in regs]
    imgs2=[]
    sm={}
    for q,j in zip(GROUPS,xrefs):
        sg=s.extract_image(j)
        x=sg['image']
        im=Image.open(io.BytesIO(x)).convert('RGB')
        sm[q]={'xref':j,'dimensions_px':list(im.size),'sha256_extracted_png':sha256(x).hexdigest()}
        im.thumbnail((700,700))
        imgs2.append(margin_crop(im))
    return imgs1,imgs2,{'main_fig3_sha256_extracted_jpeg':sha256(raw).hexdigest(),
        'supplement_pdf_sha256':sha256(sf).hexdigest(),'supplement_objects':sm}


def sift(a,d):
    g=cv2.cvtColor(a,cv2.COLOR_RGB2GRAY)
    factor=2 if a.shape[1]<400 else 1
    g=cv2.resize(g,None,fx=factor,fy=factor,interpolation=cv2.INTER_CUBIC)
    k,des=d.detectAndCompute(g,None)
    return np.array([z.pt for z in k])/factor,des


def estimate(A,B):
    if len(A)<3: return None,None
    cv2.setRNGSeed(1225)
    return cv2.estimateAffine2D(A,B,method=cv2.RANSAC,ransacReprojThreshold=1.7,
                               maxIters=8000,confidence=.999,refineIters=20)


def analyze(a,b,pa,pb):
    matcher=cv2.BFMatcher()
    good=lambda k:{(x.queryIdx,x.trainIdx) for x,y in k if x.distance<.79*y.distance}
    pairs=sorted(good(matcher.knnMatch(pa[1],pb[1],k=2)) &
                 {(v,u) for u,v in good(matcher.knnMatch(pb[1],pa[1],k=2))})
    A=np.array([pb[0][j] for i,j in pairs]); B=np.array([pa[0][i] for i,j in pairs])
    result={'mutual_descriptor_matches':len(pairs)}
    if len(pairs)<3: return result
    def stat(h,mm,aa,bb):
        if h is None or mm is None:return None
        err=np.linalg.norm(aa@h[:,:2].T+h[:,2]-bb,axis=1)
        return {'inliers':int(mm.sum()),'median_inlier_error_px':round(float(np.median(err[mm[:,0]>0])),6),
                'fit_affine':h.round(8).tolist()}
    h,m=estimate(A,B)
    result['all_points_fit']=stat(h,m,A,B)
    split=(B[:,1]>=a.shape[0]*.5)
    lo,ll=estimate(A[split],B[split])
    rr=stat(lo,ll,A[split],B[split])
    result['fit_lower_half_and_holdout_upper']={
       'lower_half_candidate_matches':int(split.sum()),'lower_fit':rr,
       'upper_half_candidate_matches':int((~split).sum())}
    if rr and (~split).any():
        ee=np.linalg.norm(A[~split]@lo[:,:2].T+lo[:,2]-B[~split],axis=1)
        result['fit_lower_half_and_holdout_upper']['upper_within_1p7_px']=int(np.sum(ee<=1.7))
    if h is None: return result
    fixed=cv2.warpAffine(b,h,(a.shape[1],a.shape[0]),flags=cv2.INTER_AREA,borderValue=(255,255,255))
    # Exclude the neighboring fluorescence tile at the left of the main crop.
    a=a[:,33:].astype(np.int16)
    f=fixed[:,33:].astype(np.int16)
    aa=np.ptp(a,axis=2)>24; bb=np.ptp(f,axis=2)>24
    inter=aa & bb
    result['coloured_silhouette_iou']=round(float(inter.sum()/(aa|bb).sum()),6)
    result['both_coloured_pixels']=int(inter.sum())
    result['main_red_supplement_blue_pixels']=int(np.sum(inter&(a[:,:,0]-a[:,:,2]>22)&(f[:,:,2]-f[:,:,0]>22)))
    result['main_blue_supplement_red_pixels']=int(np.sum(inter&(a[:,:,2]-a[:,:,0]>22)&(f[:,:,0]-f[:,:,2]>22)))
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source-dir',type=Path)
    d=load_files(ap.parse_args().source_dir)
    a,b,src=panels(d)
    siftmod=cv2.SIFT_create(nfeatures=2000,contrastThreshold=.018)
    A=[sift(t,siftmod) for t in a]
    B=[sift(t,siftmod) for t in b]
    scores={x+'/'+y:analyze(a[i],b[j],A[i],B[j]) for i,x in enumerate(GROUPS) for j,y in enumerate(GROUPS)}
    diag=[v['all_points_fit']['inliers'] for k,v in scores.items() if len(set(k.split('/')))==1]
    off=[v['all_points_fit']['inliers'] for k,v in scores.items()
         if len(set(k.split('/')))==2 and v.get('all_points_fit')]
    assert len(diag)==3 and min(diag)>max(off)
    print(json.dumps({'doi':S['doi'],'sources':src,'pairs':scores},indent=2,ensure_ascii=False,sort_keys=True))

if __name__=='__main__':
    main()
