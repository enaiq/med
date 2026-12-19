#!/usr/bin/env python3
"""Stream selected public CELs from GEO; output aggregate digest comparisons only."""
import collections,concurrent.futures,csv,gzip,hashlib,json,re,sys,time,urllib.request
from pathlib import Path
base=Path(sys.argv[1])
def md(n):
    ret={}
    with gzip.open(base/(n+".matrix.gz"),"rt",encoding="utf-8-sig") as f:
        for l in f:
            if l.startswith("!series_matrix_table_begin"):break
            if l.startswith(("!Sample_geo_accession","!Sample_supplementary_file")):
                k,*v=next(csv.reader([l],delimiter="\t"))
                ret[k]=v
    return dict(zip(ret["!Sample_geo_accession"],ret["!Sample_supplementary_file"]))
def gs(a):return int(a.removeprefix("GSM"))
def stem(a):return re.sub(r"^GSM\d+_", "",a.rsplit("/",1)[-1]).lower()
a,b,c=[md(n) for n in ["GSE28735","GSE62452","GSE183795"]]
ix={gs(g):g for g in b}
ij={stem(url):url for url in c.values()}
legacy=[(a[i],b[ix[gs(i)+815201]]) for i in sorted(a,key=gs)]
reext=[(b[i],ij[stem(b[i])]) for i in sorted(b,key=gs)]
def choose(p,top):
    return [p[(len(p)-1)*i//(top-1)] for i in range(top)]
x=choose(legacy,4); y=choose(reext,6)
zz=[(x[0][0],x[-1][1]),(y[0][0],y[-1][1])]
def get(u):
    req=urllib.request.Request(u.replace("ftp:","https:",1),headers={"User-Agent":"Mozilla/5.0"})
    for i in range(3):
        try:
            with urllib.request.urlopen(req,timeout=20) as r, gzip.GzipFile(fileobj=r) as f:
                hl=hashlib.sha256()
                count=0
                for rr in iter(lambda:f.read(65536),b""):
                    count+=len(rr);hl.update(rr)
                return (hl.digest(),count)
        except (OSError,TimeoutError):
            if i<2:time.sleep(.45)
    return None
urls=sorted({u for p in x+y+zz for u in p})
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
    dig=dict(zip(urls,ex.map(get,urls)))
def agg(ps):
    available=[(dig[u],dig[v]) for u,v in ps if dig[u] is not None and dig[v] is not None]
    return {"requested_pairs":len(ps),"downloaded_both":len(available),
            "count_same_decompressed_bytes_SHA256_and_length":sum(x==y for x,y in available),
            "n_equal_uncompressed_byte_lengths":sum(x[1]==y[1] for x,y in available)}
result={"E-GEO_public_GSE28735_GSE62452_rank_stride_4":agg(x),
        "E-GEO_public_GSE62452_GSE183795_rank_stride_6":agg(y),
        "swapped_negative_controls":agg(zz)}
print(json.dumps(result,indent=2,sort_keys=True))
