#!/usr/bin/env python3
"""Compare raw CEL payloads of two published GEO series without retaining individual records."""
import argparse, collections, concurrent.futures, csv, gzip, hashlib, io, json, re, tarfile
from pathlib import Path, PurePosixPath
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

SMALL="GSE28571"
LARGE="GSE37745"
PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC8242334.1/"
S1_SHA="32eacb6a51ceaf07412dd7050694d9a650753506bd1b277c9d45e79506f83295"
GEO="https://ftp.ncbi.nlm.nih.gov/geo/series/"
TABLE="http://schemas.openxmlformats.org/wordprocessingml/2006/main"
def request(url):
    return urlopen(Request(url,headers={"User-Agent":"Original-source reproducibility audit/1.0"}),timeout=90)
def gee(sr,kind):
    d=sr[:-3]+"nnn"
    p=f"{GEO}{d}/{sr}/"
    return p+(f"matrix/{sr}_series_matrix.txt.gz" if kind=="matrix" else f"suppl/{sr}_RAW.tar")
def input_file(url,path):
    return path.open("rb") if path and path.exists() else request(url)
class CheckedInput:
    def __init__(self,f):
        self.f=f
        self.h=hashlib.sha256()
    def read(self,n=-1):
        b=self.f.read(n)
        self.h.update(b)
        return b
    def consume(self):
        while self.read(1<<20): pass
        return self.h.hexdigest()
def official_s1(local):
    with input_file(PMC+"mmc6.docx",local/"da-s6.docx" if local else None) as f:b=f.read()
    assert hashlib.sha256(b).hexdigest()==S1_SHA
    with ZipFile(io.BytesIO(b)) as z: d=ET.fromstring(z.read("word/document.xml"))
    ns={"w":TABLE}
    tr={}
    for row in d.findall(".//w:tbl/w:tr",ns):
        values=["".join(x.text or "" for x in c.findall(".//w:t",ns)) for c in row.findall("w:tc",ns)]
        if values and re.fullmatch(r"GSE\d+",values[0]): tr[values[0]]=int(values[-1])
    assert len(tr)==13 and sum(tr.values())==1916
    return tr
def source_meta(sr,local):
    keys=("!Sample_geo_accession","!Sample_title","!Sample_supplementary_file","!Sample_characteristics_ch1")
    with input_file(gee(sr,"matrix"),local/f"{sr}-mat.gz" if local else None) as f:
        gz=io.TextIOWrapper(gzip.GzipFile(fileobj=f))
        d={}
        for ln in gz:
            if ln.startswith("!series_matrix_table_begin"):break
            if not ln.startswith(keys):continue
            rec=next(csv.reader([ln],delimiter="\t"))
            key=rec[0]
            if key=="!Sample_characteristics_ch1":
                if not rec[1].lower().startswith("histology:"):continue
                key="histology"
                rec[1:]=[v.partition(":")[2].strip().lower() for v in rec[1:]]
            d[key]=rec[1:]
    ids=d["!Sample_geo_accession"]
    titles=d["!Sample_title"]
    locs=d["!Sample_supplementary_file"]
    kind=d["histology"]
    out={}
    for accession,title,url,k in zip(ids,titles,locs,kind):
        if sr==SMALL:
            hit=re.search(r"_sample_(\d+[A-Z]+)(?:[_-](\d+))?$",title,re.I)
        else:
            hit=re.search(r"_PA\d+_(?:human_)?(\d+[A-Z]+)(?:[_-](\d+))?_\d{6}[_.]",url,re.I)
        key=hit.group(1).upper()+("_"+hit.group(2) if hit.group(2) else "") if hit else None
        out[accession]=(key,k)
    return out
def raw_hashes(sr,local):
    loc=local/f"{sr}-raw.tar" if local else None
    z={}
    with input_file(gee(sr,"raw"),loc) as base:
        f=CheckedInput(base)
        with tarfile.open(fileobj=f,mode="r|") as arc:
            for member in arc:
                if not member.isfile(): continue
                name=PurePosixPath(member.name).name
                m=re.search(r"(GSM\d+).*?[.]CEL[.]gz$",name,re.I)
                if not m: continue
                accession=m.group(1).upper()
                if accession in z:raise ValueError("Multiple CEL records="+accession)
                with arc.extractfile(member) as g, gzip.GzipFile(fileobj=g) as cel:
                    h=hashlib.sha256(); n=0
                    while b:=cel.read(1<<20):
                        h.update(b); n+=len(b)
                z[accession]={"uncompressed_cel_sha256":h.hexdigest(),"uncompressed_cel_bytes":n}
        return z,f.consume()
def group_label(label):
    l=re.sub(r"[^a-z]+","",label)
    if l in {"adeno","adenocarcinoma","ac","adc"}:return "ADC"
    if l in {"squamous","squamouscellcarcinoma","scc","sq"}:return "SCC"
    if l in {"large","largecell","largecellcarcinoma","lcc"}:return "LCC"
    return l
def literal_compare(cache,hits):
    if cache is None:
        raise ValueError("--compare-bytes requires the two original tar archives in --cache-dir.")
    with tarfile.open(cache/f"{SMALL}-raw.tar",mode="r:") as big1, tarfile.open(cache/f"{LARGE}-raw.tar",mode="r:") as big2:
        def index(tar):
            ans={}
            for m in tar:
                v=re.search(r"(GSM\d+).*?[.]CEL[.]gz$",PurePosixPath(m.name).name,re.I)
                if v and m.isfile():ans[v.group(1).upper()]=m
            return ans
        i,j=index(big1),index(big2)
        count=0
        for x,y in hits:
            with gzip.GzipFile(fileobj=big1.extractfile(i[x])) as a, gzip.GzipFile(fileobj=big2.extractfile(j[y])) as b:
                while True:
                    aa,bb=a.read(1<<20),b.read(1<<20)
                    if aa!=bb:raise ValueError("Literal byte comparison mismatch on matched hash.")
                    if not aa:break
            count+=1
    return count

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache-dir",type=Path)
    p.add_argument("--compare-bytes",action="store_true",help="Also compare every matching pair chunk for chunk; requires local caches.")
    opts=p.parse_args()
    a=opts.cache_dir
    tab=official_s1(a)
    meta={k:source_meta(k,a) for k in [SMALL,LARGE]}
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        x,y=list(pool.map(lambda k: raw_hashes(k,a),(SMALL,LARGE)))
    u,hu=x; v,hv=y
    assert len(u)==tab[SMALL] and len(v)==tab[LARGE] and set(u)==set(meta[SMALL]) and set(v)==set(meta[LARGE])
    by=collections.defaultdict(list)
    for k,t in v.items(): by[t["uncompressed_cel_sha256"]].append(k)
    hits=[(p,q) for p,h in u.items() for q in by[h["uncompressed_cel_sha256"]]]
    def eg(i,j):
        n,m=u[i],v[j]
        return {SMALL:i,LARGE:j,"same_uncompressed_bytes":n==m,"first_cel_sha256":n["uncompressed_cel_sha256"],
        "second_cel_sha256":m["uncompressed_cel_sha256"],"first_CEL_bytes":n["uncompressed_cel_bytes"],
        "second_CEL_bytes":m["uncompressed_cel_bytes"]}
    ranked=sorted(hits)
    hist=collections.Counter((group_label(meta[SMALL][p][1]),group_label(meta[LARGE][q][1])) for p,q in hits)
    both=[(p,q) for p,q in hits if meta[SMALL][p][0] and meta[LARGE][q][0]]
    out={"doi":"10.1016/j.gpb.2019.02.003",
          "published_training_series":tab,"published_training_rows_total":sum(tab.values()),
          "inter_series_raw_comparisons":len(u)*len(v),"identical_uncompressed_CEL_pairs":len(hits),
          "distinct_matched_arrays_in_first_series":len({p for p,q in hits}),
          "distinct_matched_arrays_in_second_series":len({q for p,q in hits}),
          "unique_RAW_CEL_in_first_series":len({t["uncompressed_cel_sha256"] for t in u.values()}),
          "unique_RAW_CEL_in_second_series":len(by),
          "unique_RAW_CEL_in_two_series_combined":len({z["uncompressed_cel_sha256"] for z in list(u.values())+list(v.values())}),
          "distinct_arrays_upper_bound_for_all_13_series":sum(tab.values())+len({z["uncompressed_cel_sha256"] for z in list(u.values())+list(v.values())})-len(u)-len(v),
          "metadata_tissue_key_available_both":len(both),
          "metadata_tissue_key_exact_matches":sum(meta[SMALL][p][0]==meta[LARGE][q][0] for p,q in both),
          "histology_label_crosswalk_counts":[[p,q,n] for (p,q),n in sorted(hist.items())],
          "original_GEO_archives":{SMALL:{"url":gee(SMALL,"raw"),"sha256":hu},LARGE:{"url":gee(LARGE,"raw"),"sha256":hv}},
          "positive_control_matching_raw_accessions":eg(ranked[0][0],ranked[0][1]),
          "second_matching_example":eg(ranked[len(ranked)//2][0],ranked[len(ranked)//2][1]),
          "negative_control_different_raw_accessions":eg(ranked[0][0],ranked[1][1])}
    if opts.compare_bytes:out["literal_chunk_by_chunk_identical_matches"]=literal_compare(a,ranked)
    print(json.dumps(out,indent=2))
if __name__=="__main__":main()
