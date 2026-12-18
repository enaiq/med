#!/usr/bin/env python3
"""Local follow-up: whole-dish image reuse of printed, peer-reviewed figures. All coordinates refer to original publisher JPEGs. Requires cv2 and numpy."""
from pathlib import Path
import hashlib,json,sys,cv2,numpy as np,itertools
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
M={i['file']:i for i in json.loads((root/'manifest.json').read_text())}; cv2.setNumThreads(1);S=64
# Rectification by hand-measured circle centres/radii; primary analysis uses only the central 63% of the radius.
crops=[]
def get(file,group,pan,xs,ys,r):
 b=(root/file).read_bytes();assert hashlib.sha256(b).hexdigest()==M[file]['sha256'];im=cv2.imdecode(np.frombuffer(b,np.uint8),cv2.IMREAD_GRAYSCALE).astype(np.float32)
 for j,y in enumerate(ys):
  for i,x in enumerate(xs):
   MM=np.array([[r/30,0,x-32*r/30],[0,r/30,y-32*r/30]],dtype=np.float32)
   p=cv2.warpAffine(im,MM,(S,S),flags=cv2.INTER_LINEAR|cv2.WARP_INVERSE_MAP)
   crops.append((group,f'{file}:{pan}:{j+1},{i+1}',p))
get('40880_2018_276_Fig1_HTML.jpg','2018','c',[58,136,239,319],[287],36)
get('40880_2018_276_Fig3_HTML.jpg','2018','c',[65,125,186],[305,366],29)
get('40880_2018_276_Fig3_HTML.jpg','2018','g',[453,514,575],[305,366],29)
get('CAS-110-3110-g003.jpg','2019','B',[241,313],[48,128],31)
get('CAS-110-3110-g003.jpg','2019','D',[486,560],[48,128],31)
get('CAS-110-3110-g003.jpg','2019','K.upper',[329,402],[502],31)
get('CAS-110-3110-g003.jpg','2019','K.lower',[292,365,437],[583],31)
get('CAS-110-3110-g003.jpg','2019','L.upper',[549,623],[502],31)
get('CAS-110-3110-g003.jpg','2019','L.lower',[513,585,657],[583],31)
from scipy.optimize import minimize
def hp(p):
 p=cv2.GaussianBlur(p,(0,0),.7);return p-cv2.GaussianBlur(p,(0,0),3.5)
yy,xx=np.ogrid[:S,:S];mask=(yy-32)**2+(xx-32)**2<=19**2
def norm_rows(z):
 z=z-z.mean(1,keepdims=True);return z/np.maximum(1e-9,np.sqrt((z*z).sum(1,keepdims=True)))
B=[(n,p) for g,n,p in crops if g=='2019'];shifts=[(y,x) for y in [-2,-1,0,1,2] for x in [-2,-1,0,1,2]]
grid=[(m,r,s) for m in (0,1) for r in range(0,360,6) for s in (.92,1,1.08)]
def warp(p,m,r,s,x=0.,y=0.):
 a=cv2.getRotationMatrix2D((32,32),r,s);a[0,2]+=x;a[1,2]+=y
 return cv2.warpAffine(cv2.flip(p,1) if m else p,a,(S,S),flags=cv2.INTER_LINEAR,borderMode=cv2.BORDER_REFLECT_101)
def V(p):return norm_rows(np.stack([hp(warp(p,*g))[mask] for g in grid]))
def Q(bb):return norm_rows(np.stack([np.roll(hp(t),(dy,dx),(0,1))[mask] for _,t in bb for dy,dx in shifts]))
def refine(p,t,z):
 # optimize from the best coarse anchor, staying near it
 i,j=np.unravel_index(z.argmax(),z.shape);m,r,s=grid[i];dy,dx=shifts[j]; q=norm_rows(hp(t)[mask][None,:])[0]
 def objective(w):
  angle,scale,x,y=w
  if abs(angle-r)>8 or abs(scale-s)>.12 or abs(x+dx)>3 or abs(y+dy)>3 or scale<=0:return 2.
  a=norm_rows(hp(warp(p,m,angle,scale,x,y))[mask][None,:])[0];return -float(a@q)
 start=np.array([r,s,-dx,-dy],np.float64);simplex=np.vstack([start,start+np.diag([1.3,.024,.5,.5])]);ret=minimize(objective,start,method='Nelder-Mead',options={'maxiter':100,'xatol':2e-3,'fatol':2e-5,'initial_simplex':simplex})
 return float(max(z.max(),-ret.fun)),int(m),ret.x.tolist()
def jpeg(t,quality):
 ok,j=cv2.imencode('.jpg',np.uint8(np.clip(t,0,255)),[cv2.IMWRITE_JPEG_QUALITY,quality]);return cv2.imdecode(j,cv2.IMREAD_GRAYSCALE).astype(np.float32)
out=[];ctr=[];hold=[];Qmain=Q(B)
for g,n,p in crops:
 if g!='2018':continue
 v=V(p);zmat=(v@Qmain.T).reshape(len(grid),len(B),len(shifts))
 for j,(label,t) in enumerate(B):
  val,mirror,par=refine(p,t,zmat[:,j,:]);out.append([n,label,val,mirror,par])
 t=jpeg(.7*warp(p,1,43,.95,1,-1)+31,69);z=v@Q([('',t)]).T;val,mirror,par=refine(p,t,z);ctr.append([n,val,mirror,par])
 t2=jpeg(.82*warp(p,0,27,1.04,-1.6,1.45)+15,60);z=v@Q([('',t2)]).T;val,mirror,par=refine(p,t2,z);hold.append([n,val,mirror,par])
# Non-biological circles or borders were excluded by the mask. Rank is not a P value.
print(json.dumps({'holdout_compound_recovery':sum(a[1]>=.7 for a in hold),'holdout_scores':hold,'pairs':len(out),'nplate_2018':16,'nplate_2019':18,'grid_variants_per_pair':len(grid)*len(shifts),'rho_threshold':.70,'cross_pairs_at_threshold':sum(a[2]>=.7 for a in out),'offgrid_npositive':len(ctr),'offgrid_positive_at_threshold':sum(a[1]>=.7 for a in ctr),'offgrid_results':ctr,'top5':sorted(out,key=lambda a:-a[2])[:5]},indent=2))

