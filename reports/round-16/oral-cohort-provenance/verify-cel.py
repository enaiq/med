#!/usr/bin/env python3
"""Stream every paired GEO CEL and assert exact uncompressed bytes and recorded SHA-256."""
import argparse,csv,gzip,hashlib,urllib.request,json
from concurrent.futures import ThreadPoolExecutor

def connect(u):
 return urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"Mozilla/5.0"}),timeout=90)
def verify(pair):
 A=pair["GSE30784_CEL_gzip"];B=pair["GSE41613_CEL_gzip"]
 h=hashlib.sha256();n=0
 with connect(A) as s,connect(B) as t,gzip.GzipFile(fileobj=s) as a,gzip.GzipFile(fileobj=t) as b:
  while True:
   x,y=a.read(1048576),b.read(1048576)
   assert x==y,(pair["GSE30784_GSM"],pair["GSE41613_GSM"],n)
   if not x:break
   h.update(x);n+=len(x)
 assert n==int(pair["CEL_bytes"]) and h.hexdigest()==pair["CEL_SHA256"]
 return {"GSE30784_GSM":pair["GSE30784_GSM"],"GSE41613_GSM":pair["GSE41613_GSM"],"CEL_bytes":n,"same_bytes":True,"sha256":h.hexdigest()}

if __name__=="__main__":
 p=argparse.ArgumentParser(description=__doc__);p.add_argument("paired_manifest");p.add_argument("--workers",type=int,default=8)
 a=p.parse_args()
 with open(a.paired_manifest,newline="",encoding="utf-8") as f:R=list(csv.DictReader(f))
 assert len(R)==97 and len({v["GSE41613_GSM"] for v in R})==97
 with ThreadPoolExecutor(max_workers=min(12,max(1,a.workers))) as ex:
  for result in ex.map(verify,R):print(json.dumps(result),flush=True)
