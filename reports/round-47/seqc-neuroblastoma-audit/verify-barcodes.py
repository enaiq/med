#!/usr/bin/env python3
"""Count physical Agilent subarray identifiers in two public GEO deposits."""
import collections
import concurrent.futures
import csv
import gzip
import json
import re
import sys
import tarfile
import urllib.parse
import time
import urllib.error
import urllib.request
from pathlib import Path

def meta(n):
    f=Path(sys.argv[1])/(n+".matrix.gz")
    wanted={"!Sample_description","!Sample_supplementary_file","!Sample_characteristics_ch1","!Sample_title"}
    rows=collections.defaultdict(list)
    with gzip.open(f,"rt",encoding="utf-8") as g:
        for line in g:
            if line.startswith("!series_matrix_table_begin"):break
            if line.partition("\t")[0] in wanted:
                ss=next(csv.reader([line],delimiter="\t"))
                rows[ss[0]].append(ss[1:])
    return rows

def barcode(g):
    t,n,v=[g.readline().decode("utf-8-sig").rstrip("\r\n").split("\t") for _ in range(3)]
    assert n[0]=="FEPARAMS" and v[0]=="DATA"
    d=dict(zip(n[1:],v[1:]))
    key=d["FeatureExtractor_Barcode"]
    assert re.fullmatch(r"\d+_\d+_\d+",key)
    return key

def via_archive(archive):
    found={}
    with tarfile.open(archive,mode="r|*") as tf:
        for m in tf:
            if not m.isfile() or not m.name.endswith(".txt.gz"): continue
            with tf.extractfile(m) as source, gzip.GzipFile(fileobj=source) as g:
                found[Path(m.name).name]=barcode(g)
    return [found.get(urllib.parse.urlparse(url).path.split("/")[-1]) for url in urls]

def read_first3(url):
    req=urllib.request.Request(url.replace("ftp:","https:",1),headers={"User-Agent":"Mozilla/5.0","Range":"bytes=0-16383"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req,timeout=14) as r, gzip.GzipFile(fileobj=r) as g:
                return barcode(g)
        except (OSError,TimeoutError):
            if attempt<2:time.sleep(.3*(attempt+1))
    return None

a=meta("GSE49710");b=meta("GSE45547")
urls=a["!Sample_supplementary_file"][0]
if len(sys.argv)>2:
    ar=via_archive(sys.argv[2])
else:
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as pool:
        ar=list(pool.map(read_first3,urls))
br=b["!Sample_description"][0]
assert all(re.fullmatch(r"\d+_\d+_\d+",v) for v in br)
ai={v:i for i,v in enumerate(ar) if v}
bi={v:i for i,v in enumerate(br)}
assert len(ai)==sum(v is not None for v in ar) and len(bi)==len(br)
keys=ai.keys()&bi.keys()
os_disjoint=len(urls)-len(keys)
assert len(urls)==498 and len(br)==649
def data(x,k):
    row=[l for l in x["!Sample_characteristics_ch1"] if l[0].lower().startswith(k.lower()+": ")]
    assert len(row)==1
    return [v.rsplit(": ",1)[1] for v in row[0]]
am=data(a,"mycn status")
bm=[{"1":"0","Amp":"1"}.get(x) for x in data(b,"mycn (1: not amplified; amp: amplified; n.a.:not available)")]
over=collections.Counter(am[ai[k]] for k in keys if am[ai[k]]==bm[bi[k]] and bm[bi[k]] is not None)
incl=collections.Counter(x for x in am+bm if x in ('0','1'))
uniq=incl-over
a_sex,b_sex=data(a,"Sex"),data(b,"Sex")
dif={str(i):v for i,v in collections.Counter((a_sex[ai[k]],b_sex[bi[k]]) for k in keys).items()}
res={"gse49710_requested":len(urls),"gse49710_header_retrieved":len(ai),
     "gse45547_series_description_distinct_barcodes":len(bi),
     "shared_physical_subarray_barcode":len(keys),
     "array_codes_after_one_record_per_barcode_at_most":len(ar)+len(br)-len(keys),
     "source_mycn_label_coverage":{"negative":incl["0"],"positive":incl["1"]},
     "matches_mycn_label_and_barcode":{"negative":over["0"],"positive":over["1"]},
     "after_dedup_by_barcode_mycn":{"negative":uniq["0"],"positive":uniq["1"],"n":sum(uniq.values())},
     "sex_annotation_cross_table":dif,
     "scirep_2023":{"train_pool":len(br),"train_reported":643,"test_pool":len(ar),"test_reported":493,
          "minimum_physical_overlap":max(0,len(keys)-(len(br)-643)-(len(ar)-493)),
          "maximum_test_remaining_after_excluding_this_proven_overlap":min(493,493-max(0,len(keys)-(len(br)-643)-(len(ar)-493)))}}
h=meta("GSE73517")
h_urls=h["!Sample_supplementary_file"][0]
h_barcodes=[re.search(r"(\d+_\d+_\d+)\.txt\.gz$",x) for x in h_urls]
assert all(h_barcodes) and len(h_barcodes)==105
hn={x[1] for x in h_barcodes}
assert len(hn)==105
res["henrich_105_source_array_overlap"]={"with_gse49710":len(hn&ai.keys()),
    "with_gse45547":len(hn&bi.keys()),"with_both":len(hn&ai.keys()&bi.keys()),
    "with_either":len(hn&(ai.keys()|bi.keys())),"henrich_distinct_barcodes":len(hn),
    "gse49710_arrays_after_removing_known_henrich_matches":len(ai)-len(hn&ai.keys())}
print(json.dumps(res,indent=2,sort_keys=True))
