#!/usr/bin/env python3
"""Verify journal figure 5's two column charts in the original embedded JPEG."""
import hashlib,io,json,urllib.request
import fitz # PyMuPDF
import numpy as np
from PIL import Image
URL="https://journal.gxmu.edu.cn/cn/article/pdf/preview/10.16190/j.cnki.45-1211/r.2023.05.017.pdf"
PDF_SHA="26287057bcbb60061c573b9e2210aad1d61f203376decbf89a13fb5bcc5a7b3d"
JPEG_SHA="cac01ec29e63e55444ca93e3593db81814fbec829e3c7e8d8e2ecb9472078cc2"
def sha(b):return hashlib.sha256(b).hexdigest()
def pdf():
 with urllib.request.urlopen(urllib.request.Request(URL,headers={"User-Agent":"Mozilla/5.0"}),timeout=90) as f:m=f.read()
 assert sha(m)==PDF_SHA
 return fitz.open(stream=m,filetype="pdf")
def fingerprint(a,b):
 a=a.astype(float);b=b.astype(float)
 aa=a<128;bb=b<128;inter=(aa&bb).sum();U=(aa|bb).sum()
 C=np.corrcoef(a.ravel(),b.ravel())[0,1]
 return {"corr":float(C),"dark_iou":float(inter/U),"errors_gray_mae":float(np.mean(np.abs(a-b))),
      "gray_rmse":float(np.sqrt(np.mean((a-b)**2))),"same_pixel_fraction":float((a==b).mean()),
      "dark_pixels_overlap":int(inter),"dark_pixels_union":int(U),"dark_disagreement":int((aa!=bb).sum()),"pixel_count":int(a.size)}
def best(I,R,offset,radius=6):
 x0,y0,x1,y1=R;px,py=offset;a=I[y0:y1,x0:x1]
 records=[]
 for x in range(px-radius,px+radius+1):
  for y in range(py-radius,py+radius+1):
   b=I[y0+y:y1+y,x0+x:x1+x]
   if b.shape==a.shape:records.append({"dx":x,"dy":y,**fingerprint(a,b)})
 # Correlation includes all gray shades; IoU is reported as shape check.
 return max(records,key=lambda q:q["corr"])
def line_geom(I,R):
 x0,y0,x1,y1=R;V=I[y0:y1,x0:x1]<128
 def strips(v0,m,start,k=4):
  u=np.flatnonzero(v0>=m)
  groups=np.split(u,np.flatnonzero(np.diff(u)>1)+1) if len(u) else []
  return [[int(g[0]+start),int(g[-1]+start),int(v0[g].max())] for g in groups if len(g)>=k]
 return {"rowline_runs_high_support":strips(V.sum(1),50,y0,1),
         "colline_runs_high_support":strips(V.sum(0),45,x0,1)}
def main():
 d=pdf();q=d.extract_image(61);assert sha(q["image"])==JPEG_SHA
 img=Image.open(io.BytesIO(q["image"])).convert("L");K=np.array(img)
 assert img.size==(1356,945)
 # Body ROI: excludes the headings, y axis, numbers, captions, and bottom baseline.
 R=[128,591,360,875]
 z=best(K,R,(483,0));Q=[R[0]+z["dx"],R[1]+z["dy"],R[2]+z["dx"],R[3]+z["dy"]]
 # Left top WASF3 chart as unrelated same-figure negative control; same plot body and near-identical outer plotting geometry.
 no=best(K,R,(-1,-466))
 r0=d[2];line=r0.get_text().splitlines()
 tab=line.index("GSE29450")
 print(json.dumps({"article_sha256":PDF_SHA,"embedded_sha256":JPEG_SHA,"pdf_xref":61,"pixel_dimensions":list(img.size),
    "gn1":"PCDH17","gn2":"RNF128","crop_xyxy_left":R,"crop_xyxy_right":Q,"registration":z,
    "unrelated_WASF3_control_same_axis_template":no,"left_geometry":line_geom(K,R),
    "right_geometry":line_geom(K,Q),"p832_table_has_110":("110" in line),"p832_pasted_key":line[tab]},indent=2))
if __name__=="__main__":main()
