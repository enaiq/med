#!/usr/bin/env python3
import argparse, hashlib, io, json
from pathlib import Path
from urllib.request import urlopen
import cv2, fitz, numpy as np
from PIL import Image, ImageOps
P=argparse.ArgumentParser()
P.add_argument("--cache",type=Path,default=Path("cache"))
P.add_argument("--out",type=Path,default=Path("image-results.json"))
a=P.parse_args()
src=json.loads(Path(__file__).with_name("image-source.json").read_text())
a.cache.mkdir(parents=True,exist_ok=True); f=a.cache/"wang18.pdf"
if not f.exists(): f.write_bytes(urlopen(src["url"],timeout=45).read())
assert hashlib.sha256(f.read_bytes()).hexdigest()==src["sha256"]
doc=fitz.open(f); assert src["xref"] in [x[0] for x in doc[src["page"]-1].get_images()]
raw=doc.extract_image(src["xref"])["image"]; assert hashlib.sha256(raw).hexdigest()==src["image_sha256"]
im=Image.open(io.BytesIO(raw)); assert list(im.size)==src["composite_size_px"]
cv2.setNumThreads(1);cv2.setRNGSeed(20261219)
def panel(k): return np.asarray(ImageOps.grayscale(im.crop(src["boxes_half_open"][k])))
s=cv2.SIFT_create(nfeatures=1300,contrastThreshold=.012)
def audit(left,right):
    a,da=s.detectAndCompute(left,None); b,db=s.detectAndCompute(right,None)
    pairs=[m for m,n in cv2.FlannBasedMatcher(dict(algorithm=1,trees=3),dict(checks=32)).knnMatch(da,db,k=2) if m.distance<.75*n.distance]
    u=np.float32([a[m.queryIdx].pt for m in pairs]);v=np.float32([b[m.trainIdx].pt for m in pairs])
    r={"tentative_matches":len(pairs)}
    if len(pairs)<4:return r
    h,b0=cv2.estimateAffinePartial2D(u,v,method=cv2.RANSAC,ransacReprojThreshold=3,maxIters=3000)
    r["all_matches_inliers_within_3px"]=int(b0.sum()) if h is not None else 0
    if h is None or b0.sum()<12:return r
    train=u[:,0]<left.shape[1]*.55
    h,t=cv2.estimateAffinePartial2D(u[train],v[train],method=cv2.RANSAC,ransacReprojThreshold=3,maxIters=3000)
    if h is None or t.sum()<8:return r
    res=np.linalg.norm(u[~train]@h[:,:2].T+h[:,2]-v[~train],axis=1)
    r["fit_left_side_inliers"]=int(t.sum())
    r["heldout_keypoints_within_3px"]=int((res<3).sum())
    mask=(cv2.warpAffine(np.ones_like(left,np.float32),h,right.shape[::-1])>.99).astype("uint8")
    mask=cv2.erode(mask,np.ones((11,11),np.uint8)).astype(bool)
    ww=cv2.warpAffine(left.astype("float32"),h,right.shape[::-1])
    rr=right.astype("float32")
    side=np.broadcast_to(np.arange(left.shape[1])[None,:]>=left.shape[1]*.60,left.shape)
    hold=cv2.warpAffine(side.astype("float32"),h,right.shape[::-1])>.99
    hp=lambda x:x-cv2.GaussianBlur(x,(0,0),2)
    reg=mask&hold
    if reg.sum()>100:
        r["common_pixels_after_edge_erosion"]=int(mask.sum())
        r["heldout_common_pixels"]=int(reg.sum())
        r["heldout_highpass_correlation"]=round(float(np.corrcoef(hp(ww)[reg],hp(rr)[reg])[0,1]),6)
    return r
f=panel("F"); j=panel("J"); e=panel("E")
h=cv2.getRotationMatrix2D((f.shape[1]/2,f.shape[0]/2),8,1.05)
ctrl=cv2.warpAffine(f,h,f.shape[::-1],borderMode=cv2.BORDER_REFLECT)
result={"F_J":audit(f,j),"F_E_adjacent_negative":audit(f,e),"F_known_digital_positive":audit(f,ctrl)}
a.out.write_text(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2)+"\n")
