#!/usr/bin/env python3
"""Read original journal figures and infer CTM Fig. 1F's terminal event times."""
import collections,csv,gzip,hashlib,io,json,re,urllib.request
from concurrent.futures import ThreadPoolExecutor
import fitz
import numpy as np
from PIL import Image
CTM="https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC12973165.1/PMC12973165.1.pdf"
KQA="https://www.kqjbfz.com/CN/article/downloadArticleFile.do?attachType=PDF&id=831"
GEO="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE65nnn/GSE65858/matrix/GSE65858_series_matrix.txt.gz"
def h(b):return hashlib.sha256(b).hexdigest()
def dl(u):
 with urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"Mozilla/5.0"}),timeout=90) as f:return f.read()
def clinical(b):
 D=collections.defaultdict(list)
 u0="ff787eb1c3adc43aca01094d3bd9a83d120387f19a23c2b2afef3f3f715c9261"
 assert h(b)==u0
 with gzip.open(io.BytesIO(b),"rt",encoding="latin1") as f:
  for l in f:
   if l.startswith("!Sample_"):
    a,*s=next(csv.reader([l],delimiter="\t"));D[a[8:]].append(s)
   elif l.startswith("!series_matrix_table_begin"):break
 R={}
 for j,i in enumerate(D["geo_accession"][0]):
  R[i]={k.strip().lower():v.strip() for k,v in [z[j].split(":",1) for z in D["characteristics_ch1"] if ":" in z[j]]}
 oral=[v for v in R.values() if v["tumor_site"]=="Cavum Oris"]
 mx=max(int(v["os"]) for v in oral)
 idx=[{"days":int(v["os"]),"event":v["os_event"],"tumor_site":v["tumor_site"],"tumor_type":v["tumor_type"]}
      for i,v in R.items() if int(v["os"])>mx]
 return {"n":len(R),"oral_any_phase":len(oral),"oral_primary":sum(v["tumor_type"]=="Primary" for v in oral),
         "max_oral_followup_days":mx,"later_records":sorted(idx,key=lambda x:x["days"]),"site_counts":dict(collections.Counter(v["tumor_site"] for v in R.values()))}
def ct(b):
 assert h(b)=="6affccfb3f77eea170c458456f5a8ecd70028d297e9d6b0a03be15b9b97eb89f"
 d=fitz.open(stream=b,filetype="pdf")
 xrf=82
 im=d.extract_image(xrf)
 assert h(im["image"])=="3757136254c0eb78b9436652935e194373483df0973bc20ac40e712452d9d745"
 im0=Image.open(io.BytesIO(im["image"])).convert("RGB")
 assert im0.size==(1990,2650)
 X=np.array(im0).astype(int);x=[]
 # Tick centers on native JPEG scan row 1452; visually transcribed tick labels 1000/1500/2000/2500.
 radi=4;init=(1756,1827,1898,1969);darks=X[1452].mean(1)<140
 for p in init:
  idx=np.flatnonzero(darks[p-radi:p+radi+1])+p-radi
  assert len(idx)==2
  x.append(float(np.mean(idx)))
 days=np.array([1000,1500,2000,2500])
 slope,intercept=np.polyfit(days,x,1)
 R,G,B=X.transpose(2,0,1)
 orange=(R>=165)&(R-G>27)&(G-B>20)&(G<200)&(B<145)
 # Rightmost event-like vertical traces, excluding text, legend and mid-follow-up steps.
 base=1915;cnt=orange[1140:1440,base:1960].sum(0)
 where=np.flatnonzero(cnt>15)+base
 runs=np.split(where,np.flatnonzero(np.diff(where)!=1)+1)
 drops=[{"x_pixels":[int(p) for p in v],"x_center":float(v.mean()),
         "estimated_days":float((v.mean()-intercept)/slope)} for v in runs if len(v)]
 return {"pdf_sha256":h(b),"PDF_index_1_based":7,"xref":xrf,"native_sha256":h(im["image"]),"axis_labels_days":days.tolist(),
         "native_tick_x":x,"max_axis_line_residual_px":float(np.max(np.abs(slope*days+intercept-x))),
         "slope_pixels_per_day":float(slope),"axis_intercept_px":float(intercept),"late_drops":drops}
def kqa(b):
 assert h(b)=="233f8d7294b24554b47704565e4fe53369acac3062d195e5277bd551a9ddf58f"
 d=fitz.open(stream=b,filetype="pdf");p=d[4];t=p.get_text()
 if "Figure 4" not in t or "Figure 5" not in t:raise ValueError("Unexpected page")
 pairs=[tuple(map(int,q)) for q in re.findall(r"\blow (\d+)\nhigh (\d+)",t)]
 names=["AURKA","AURKB","CDC6","BIRC5","E2F7","UHRF1"];g={}
 for n,(a,b1) in zip(names,pairs):
  g[n]={"low":a,"high":b1,"total":a+b1}
 assert len(g)==6 and set(z["total"] for z in g.values())=={499}
 a,b1=re.findall(r"num（T）=(\d+)，num（N）=(\d+)",t)[0]
 assert t.count("num（T）=519，num（N）=44")==6
 vals=list(map(float,re.findall(r"logrank P=([\d.e-]+)",t)))
 for n,pv in zip(names,vals):g[n]["figure_nominal_p"]=pv;g[n]["bonferroni_16"]=min(1,pv*16)
 return {"pub_pdf_sha256":h(b),"PDF_page":5,"fig4":g,"fig5_group_counts":{"tumour":int(a),"normal":int(b1),"repeats":6}}
def main():
 with ThreadPoolExecutor(3) as p:A,B,C=p.map(dl,[CTM,KQA,GEO])
 Q=ct(A);J=clinical(C);W=kqa(B)
 assert len(Q["late_drops"])==2 and all(x["estimated_days"]>J["max_oral_followup_days"]+150 for x in Q["late_drops"])
 print(json.dumps({"CTM_Fig1F":Q,"GSE65858_OS":J,"domestic_Wang_Fig4_5":W},indent=2,ensure_ascii=False))
if __name__=="__main__":main()
