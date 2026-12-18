#!/usr/bin/env python3
"""Offline-capable verification of the printed scale bars and displayed tissue zooms in Ni et al., Fig. 3C,D. Python 3, NumPy, OpenCV, PyMuPDF. No raw biological specimens are used."""
import json,sys,hashlib,urllib.request,pathlib,io,math,collections
from itertools import product
import cv2,fitz,numpy as np
cv2.setNumThreads(1);cv2.setRNGSeed(27319)
H=pathlib.Path(__file__).resolve().parent;S='https://pmc-oa-opendata.s3.amazonaws.com/PMC8185874.1/'
pdfu=S+'PMC8185874.1.pdf'; jpgu=S+'cbm-18-530-g003.jpg'
sha=lambda b:hashlib.sha256(b).hexdigest()
def load(src,alias,h):
 path=pathlib.Path(sys.argv[1])/alias if len(sys.argv)>1 else None
 b=path.read_bytes() if path else urllib.request.urlopen(urllib.request.Request(src,headers={'User-Agent':'Med public evidence verification'}),timeout=75).read()
 assert sha(b)==h,(src,sha(b))
 return b
pdf=load(pdfu,'hnf4.pdf','b0cb8d3c0db7b719d96f5cf7425fab3a1ed962ae9a63f7ef2b5efa35ed55ae58')
jpg=load(jpgu,'PMC8185874__cbm-18-530-g003.jpg','737faf5aad4325e4f15c6516323b112e036d441710e79c4bb08af634c3645008')
doc=fitz.open(stream=pdf,filetype='pdf');page=doc[8];xx=[x for x in page.get_images() if x[2:4]==(918,613)];assert len(xx)==1
embedded=doc.extract_image(xx[0][0])['image']; assert sha(embedded)=='194f68a11fa55cc2026605651947369861ce0b81e8be7ba32deb75c2e4e8831e'
figwords=[(round(w[0],2),round(w[1],2),w[4]) for w in page.get_text('words') if 160<w[1]<480 and w[4] in ('50µm','200µm')]
assert collections.Counter(w[-1] for w in figwords)=={'50µm':6,'200µm':6}
publisher_url='https://www.cancerbiomed.org/content/cbm/18/2/530.full.pdf'
publisher_pdf=load(publisher_url,'publisher-hnf4.pdf','a34f419c7c94dc0defe61959ad8e203b39aeab32bb44214f6ec8a2a997b81136')
pd2=fitz.open(stream=publisher_pdf,filetype='pdf');page2=pd2[8];i2=[x[0] for x in page2.get_images() if x[2:4]==(918,613)];assert len(i2)==1
p2img=pd2.extract_image(i2[0])['image'];words2=[(round(w[0],2),round(w[1],2),w[4]) for w in page2.get_text('words') if 160<w[1]<480 and w[4] in ('50µm','200µm')];assert p2img==embedded and words2==figwords

# Absolute pixel rectangles [left,top,right,bottom), in unresized, orientation-preserved carriers; annotated boundaries permit manual checks. Each pair contains overview + its inset.
rr={'pdf':[((2,225,195,417),(191,225,302,335)),((309,224,501,417),(499,224,611,335)),((612,222,806,417),(805,222,918,335)),((2,423,195,613),(190,422,303,534)),((309,422,500,613),(496,422,609,534)),((614,422,806,613),(805,422,918,536))],
 'jpg':[((21,191,174,345),(171,190,261,279)),((267,191,419,345),(418,191,505,279)),((508,190,664,345),(661,189,753,280)),((21,350,174,501),(171,349,260,438)),((266,350,419,501),(416,349,505,438)),((509,350,664,501),(662,349,753,438))]}
def sub(a,r):
 x,y,X,Y=r;return a[y:Y,x:X]
def interior(a):
 # Strip the lower 22% (text/bar) and 5% of left/right/top; each fraction is applied separately to its own displayed panel.
 h,w=a.shape[:2];return a[round(.05*h):round(.78*h),round(.05*w):round(.95*w)]
def bar(a):
 # Longest horizontal, red-dominant run in bottom 16% of each displayed photo. Width = number of consecutive pixel centres. Report sensitivity across three fixed red-difference thresholds.
 h,w=a.shape[:2]; widths=[]
 for th in (55,80,105):
  b,g,r=cv2.split(a.astype('int16'));mask=(r>140)&(r-g>th)&(r-b>th); best=0;line=None
  for i in range(round(h*.84),h):
   ix=np.flatnonzero(np.diff(np.r_[False,mask[i],False].astype('int8'))); 
   if len(ix):
    ss=ix.reshape(-1,2);lens=ss[:,1]-ss[:,0];idx=int(np.argmax(lens))
    if lens[idx]>best:best=int(lens[idx]);line=[i,int(ss[idx,0]),int(ss[idx,1])]
  widths.append(dict(delta=th,width=best,line_y_x0_x1=line))
 return widths
def g(a):return cv2.cvtColor(a,cv2.COLOR_BGR2GRAY)
def sift(o,ins,contrast):
 ff=cv2.SIFT_create(contrastThreshold=contrast,edgeThreshold=12)
 # Upsample both images by the same factor for the small published panels.
 pts=[];ds=[]
 for im in (o,ins):
  sm=cv2.resize(im,None,fx=2,fy=2,interpolation=cv2.INTER_CUBIC); k,d=ff.detectAndCompute(sm,None);pts.append(np.array([v.pt for v in k],dtype=np.float32).reshape(-1,2)/2);ds.append(d)
 if any(d is None or len(d)<4 for d in ds):return None
 def match(a,b):
  return {x[0].queryIdx:x[0].trainIdx for x in cv2.BFMatcher().knnMatch(a,b,k=2) if len(x)==2 and x[0].distance<.75*x[1].distance}
 fw=match(*ds);bw=match(*ds[::-1]);pairs=[(i,j) for i,j in fw.items() if bw.get(j)==i]; 
 if len(pairs)<4:return None
 p,q=map(np.asarray,zip(*[(pts[0][i],pts[1][j]) for i,j in pairs]));cv2.setRNGSeed(27319);A,mask=cv2.estimateAffinePartial2D(p,q,method=cv2.RANSAC,ransacReprojThreshold=1.5,maxIters=4000,confidence=.999)
 if A is None:return None
 m=mask.ravel().astype(bool);z=q[m]-(p[m]@A[:,:2].T+A[:,2]);area=cv2.contourArea(cv2.convexHull(q[m]))
 pm,qm=p[m],q[m];dsq=((pm[:,None,:]-pm[None,:,:])**2).sum(axis=2);ii,jj=np.unravel_index(dsq.argmax(),dsq.shape);v=pm[[ii,jj]];w=qm[[ii,jj]]
 return dict(farthest_landmarks_overview_crop_xy=v.round(3).tolist(),farthest_landmarks_inset_interior_xy=w.round(3).tolist(),landmark_distances=[round(float(np.linalg.norm(v[0]-v[1])),4),round(float(np.linalg.norm(w[0]-w[1])),4)],raw_pairs=len(pairs),inliers=int(m.sum()),scale=round(float(np.linalg.norm(A[0,:2])),5),deg=round(math.degrees(math.atan2(A[1,0],A[0,0])),4),rms_px=round(float(np.sqrt((z*z).sum(axis=1).mean())),4),hull_px2=round(area,2))
def grid(o,ins):
 # Use the same fixed interior patch for all groups. No features from the scale bar or annotation are used. Keep complete unlabelled overview as search field so a crop at its bottom/right edge is not ruled out.
 # Evaluate all integer output widths corresponding to 1-5x enlargement, avoiding duplicate resamplings.
 hh,ww=ins.shape; b=ins[round(.25*hh):round(.68*hh),round(.18*ww):round(.65*ww)];h,w=b.shape;hy,wx=o.shape;rr=[]
 for xi in range(max(10,int(np.ceil(w/5))),min(w,wx-2)+1):
  yi=round(h*xi/w); z=cv2.resize(b,(xi,yi),interpolation=cv2.INTER_AREA)
  if yi>hy:continue
  _,val,_,(x,y)=cv2.minMaxLoc(cv2.matchTemplate(o,z,cv2.TM_CCOEFF_NORMED));rr.append((w/xi,val,[x,y,xi,yi]))
 return rr
def itop(rr):
 sc,score,rect=max(rr,key=lambda z:z[1]);return {'scale':round(sc,5),'ncc':round(score,5),'target_in_overview_xywh':rect}
out={'doi':'10.20892/j.issn.2095-3941.2020.0131','page_one_based':9,'journal_page':538,'publisher_pdf':{'url':publisher_url,'sha256':sha(publisher_pdf),'embedded_image_identical_to_PMC':p2img==embedded,'vector_scale_labels_identical':words2==figwords},'pdf_url':pdfu,'pdf_sha256':sha(pdf),'pdf_image_sha256':sha(embedded),'jpg_url':jpgu,'jpg_sha256':sha(jpg),'pdf_vector_scale_labels_top_left_pts':figwords,'figures':{},'landmark_coordinates':'Positions in SIFT output are relative to the overview rectangle and to the trimmed inset. Add overview upper-left, or inset upper-left plus round(0.05*width,height), to map into source pixels.','method':'s = inset px / overview px for identical tissue. Labels predict 4 * inset_bar_pixels / overview_bar_pixels. Equal-material positive controls = included field in the matching overview. Negative controls = same stain, two other groups.'}
for name,b in [('pdf',embedded),('jpg',jpg)]:
 mat=cv2.imdecode(np.frombuffer(b,'uint8'),cv2.IMREAD_COLOR);pairs=[(sub(mat,o),sub(mat,i)) for o,i in rr[name]];rows=[]
 for j,(o,ins) in enumerate(pairs):
  bo,bi=bar(o),bar(ins);sratio=4*bi[1]['width']/bo[1]['width'];ga=g(o);gb=g(ins)
  run=grid(ga,gb);sifts=[sift(ga,interior(gb),v) for v in (.012,.035)];primary=itop(run)
  other=[itop(grid(g(pairs[k][0]),gb)) for k in range(3*(j//3),3*(j//3)+3) if k!=j]
  rows.append(dict(stain=('H&E','Ki67')[j//3],group=('NC','P1','P2')[j%3],regions=rr[name][j],overview_bars=bo,inset_bars=bi,expected_scale=round(sratio,5),matched=primary,sift=sifts,cross_group_sift=[sift(g(pairs[k][0]),interior(gb),.012) for k in range(3*(j//3),3*(j//3)+3) if k!=j],at_nearest_label_scale=itop([min(run,key=lambda z:abs(z[0]-sratio))]),different_groups=other))
 out['figures'][name]={'size_wh':list(mat.shape[:2][::-1]),'panels':rows}
print(json.dumps(out,ensure_ascii=False,indent=2))
