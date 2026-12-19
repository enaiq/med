#!/usr/bin/env python3
"""R75 companion: source Figure 4C ROC-domination certificates."""
from hashlib import sha256
from io import BytesIO
from itertools import product
from json import dumps
from pathlib import Path
from sys import argv
from urllib.request import urlopen
from PIL import Image

URL="https://pmc-oa-opendata.s3.amazonaws.com/PMC12418268.1/cbm-22-08-964-g004.jpg"
DIGEST="4866df4f2071ab6616d0c75ea5111a6229a6c5b6e2788700260dabac148348b8"
blob=Path(argv[1]).read_bytes() if len(argv)==2 else urlopen(URL,timeout=35).read()
assert len(blob)==212748 and sha256(blob).hexdigest()==DIGEST
im=Image.open(BytesIO(blob)).convert("RGB")
assert im.size==(728,792)
# Conservative original-pixel axis endpoint intervals, manually read from ticks.
X0,X1=(40,42),(217,220)
Y0,Y1=(501,505),(325,329)

def red(r,g,b):
 return r>g+45 and r>b+40

def bound(x):
 yy=[y for y in range(310,513) if red(*im.getpixel((x,y)))]
 assert yy and len(yy)==max(yy)-min(yy)+1
 u=[(x-a)/(b-a) for a,b in product(X0,X1)]
 v=[(a-y)/(a-b) for a,b,y in product(Y0,Y1,(min(yy),max(yy)))]
 return {"x":x,"red_y_min_max":[min(yy),max(yy)],"FPR_interval":[min(u),max(u)],"TPR_interval":[min(v),max(v)]}

def cert(pixel,fpr_low,tpr_high):
 a=bound(pixel)
 dx=fpr_low-a["FPR_interval"][1]
 dy=a["TPR_interval"][0]-tpr_high
 assert dx>0 and dy>0
 return {"source_red_segment":a,"comparison_FPR_lower":fpr_low,"comparison_TPR_upper":tpr_high,
         "separation_margin_FPR_TPR":[dx,dy]}
dev=dict(FP=124,TN=1572,TP=71,FN=47)
y={"x0_x100":[X0,X1],"y0_y100":[Y0,Y1],"development_Figure4EF_TP_FN_FP_TN":dev,
   "F4C_source_red_versus_F4EF_development_cutoff":cert(48,124/(124+1572),71/(71+47)),
   "F4C_source_red_versus_own_annotation_account_for_rounding":cert(58,1-.8905,.8735)}
print(dumps(y,ensure_ascii=False,indent=2,sort_keys=True))
