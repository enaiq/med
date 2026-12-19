#!/usr/bin/env python3
"""Public GEO cervical array lineage, probe sensitivity and optional raw-stream check."""
import argparse,csv,gzip,hashlib,json
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from pathlib import Path
from re import fullmatch
from statistics import mean,stdev
from urllib.request import Request,urlopen

SRC = {
 "GSE39001-GPL201":("GSE39nnn","GSE39001","a6d5c03d13ccb3d400670416a28faf5ca6a12ddbe5123476c3eabca2ff107865","204126_s_at"),
 "GSE39001-GPL6244":("GSE39nnn","GSE39001","2e02bda0b46088777b482b22d89472d87017f32385e50a2fd0cdc5fadba83678","8071212"),
 "GSE52903":("GSE52nnn","GSE52903","1508b6976df62e7d18e6c7956fa215698d51b562642d314a0f49c8ef3d734a20","8071212"),
 "GSE29570":("GSE29nnn","GSE29570","83f9b54029670a47ccbc08d5c34222dc14513925c3ce3901be8d53dc631b535e","8071212")
}
A,B,C,D=SRC

def request(url,cap=12_000_000):
    with urlopen(Request(url,headers={"User-Agent":"Mozilla/5.0"}),timeout=22) as f:
        raw=f.read(cap+1)
    assert len(raw)<=cap and raw.startswith(b"\x1f\x8b")
    return raw

def load(label,path):
    parent,series,sha,probe=SRC[label]
    b=((path/(label+".gz")).read_bytes() if path
       else request(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{parent}/{series}/matrix/{label}_series_matrix.txt.gz"))
    assert hashlib.sha256(b).hexdigest()==sha,label
    data=defaultdict(list)
    scores=None
    for line in gzip.decompress(b).decode("utf-8").splitlines():
        if line.startswith("!Sample_"):
            x=next(csv.reader([line],delimiter="\t"))
            if len(x)>1:data[x[0]].append(x[1:])
        elif line.partition("\t")[0].strip('"')==probe:
            scores=list(map(float,line.split("\t")[1:]))
    titles=data["!Sample_title"][0]
    desc=data["!Sample_description"][0] if data["!Sample_description"] else [""]*len(titles)
    ss=data["!Sample_supplementary_file"][0]
    keys={}
    assert len(titles)==len(scores)
    for title,gsm,url,phen,d,v in zip(titles,data["!Sample_geo_accession"][0],ss,
                                     data["!Sample_source_name_ch1"][0],desc,scores):
        tissue_key=title.split()[-1].removesuffix("ST")
        assert fullmatch(r"R\d+|CEXO-\d+|CN\d+[EX]",tissue_key),label
        assert tissue_key not in keys,label
        # Identifiers are transient; results contain only counts and score summaries.
        keys[tissue_key]={"kind":"case" if tissue_key.startswith("R") else "control",
                         "gsm":gsm,"phenotype":phen,"desc":d,"score":v,
                         "file":url.replace("ftp://","https://",1)}
    return keys

def summarize(d):
    ps=[r["score"] for r in d.values() if r["kind"]=="case"]
    ns=[r["score"] for r in d.values() if r["kind"]=="control"]
    n=len(ps); m=len(ns)
    u2=sum(2*(p>q)+(p==q) for p in ps for q in ns)
    return {"case":n,"control":m,"wins_plus_half_ties_numerator_times_2":u2,
            "pair_denominator_times_2":2*n*m,"AUC_high_expression_fixed":round(u2/(2*n*m),10),
            "mean_case_minus_control_log_expression":round(mean(ps)-mean(ns),10),
            "positive_sd":round(stdev(ps),10),"negative_sd":round(stdev(ns),10)}

def raw_verify(data):
    b,c,d=[data[k] for k in (B,C,D)]
    ab=b.keys() & c.keys()
    jobs=sorted({group[k]["file"] for group in (b,c,d)
                 for k in ab if k in group})
    def worker(url):
        for _ in range(3):
            try:
                a=gzip.decompress(request(url,8_000_000))
                return hashlib.sha256(a).hexdigest(),len(a)
            except (OSError,AssertionError,EOFError):
                pass
        return None
    with ThreadPoolExecutor(max_workers=10) as ex:
        v=dict(zip(jobs,ex.map(worker,jobs)))
    def cmp(x,y):
        k=x.keys()&y.keys()&ab
        pairs=[(v[x[i]["file"]],v[y[i]["file"]]) for i in k]
        return {"requested":len(pairs),"both_present":sum(a is not None and b is not None for a,b in pairs),
                "same_decompressed_digest":sum(a is not None and a==b for a,b in pairs)}
    assert all(v.values()),"Some public CEL objects could not be populated"
    return {"attempted_objects":len(jobs),"successful_objects":sum(v is not None for v in v.values()),
            "same_platform_A_B":cmp(b,c),"same_platform_A_C":cmp(b,d),
            "same_platform_B_C_subset":cmp(c,d)}

def audit(data):
    a,b,c,d=[data[k] for k in (A,B,C,D)]
    by={k:dict(Counter(row["kind"] for row in v.values())) for k,v in data.items()}
    inter={}
    for (p,x),(q,y) in combinations(data.items(),2):
        common=x.keys()&y.keys()
        assert all(x[k]["kind"]==y[k]["kind"] for k in common)
        inter[p+":"+q]={"keys":len(common),
                        "same_GSM":sum(x[k]["gsm"]==y[k]["gsm"] for k in common),
                        "class_counts":dict(Counter(x[k]["kind"] for k in common))}
    parent={r["gsm"]:k for k,r in d.items()}
    explicit=[(k,r["desc"].split()[-1]) for k,r in c.items() if r["desc"].startswith("re-analysis of GSM")]
    linked=[(k,g) for k,g in explicit if g in parent and parent[g]==k]
    keycount=Counter(k for grp in (a,b,c) for k in grp)
    kinds={k:r["kind"] for grp in (a,b,c) for k,r in grp.items()}
    multip=Counter((kinds[k],n) for k,n in keycount.items())
    out={"by_matrix":by,"pairwise":inter,"GSE52903_explicit_GSE29570_links_that_agree":len(linked),
         "GSE52903_explicit_cross_accession_links":len(explicit),
         "Hao_pooled_printed_sources":{"expression_columns":sum(keycount.values()),
             "unique_tissue_keys":len(keycount),"excess_columns":sum(keycount.values())-len(keycount),
             "biopsy_key_multiplicities_by_label_appearance":{f"{k}:{v}":n for (k,v),n in sorted(multip.items())}},
         "CDC45":{
           "He_discovery_GSE39001_GPL201_204126_s_at":summarize(a),
           "He_validation_GSE52903_8071212_as_deposited":summarize(c),
           "validation_minus_He_discovery_GPL201_matching_biopsy_keys":
                summarize({k:r for k,r in c.items() if k not in a}),
           "sensitivity_validation_minus_in_all_GSE39001_any_platform":
                summarize({k:r for k,r in c.items() if k not in (a.keys()|b.keys())}),
           "comparison_GSE39001_GPL6244_8071212":summarize(b)}}
    assert len(linked)==59 and len(keycount)==108
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir",type=Path)
    p.add_argument("--cel",action="store_true",help="Fetch 68 public raw CEL streams into memory; return only pooled equality counts.")
    args=p.parse_args()
    with ThreadPoolExecutor(max_workers=4) as ex:
        data=dict(zip(SRC,ex.map(lambda k:load(k,args.source_dir),SRC)))
    print(json.dumps(raw_verify(data) if args.cel else audit(data),sort_keys=True,indent=2))

if __name__=="__main__":
    main()
