#!/usr/bin/env python3
"""HCC raw-input and meta-analysis audit. Python 3.10+; scipy for p values."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import io
import itertools
import json
from math import sqrt
from pathlib import Path
import re
from statistics import NormalDist, mean, stdev
import struct
import time
from urllib.request import Request, urlopen
from scipy import stats

Z95 = NormalDist().inv_cdf(.975)
HERE = Path(__file__).resolve().parent


def sha(b):
    return hashlib.sha256(b).hexdigest()


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read(name, url, digest, local):
    if local is not None:
        b = (local / name).read_bytes()
        check(sha(b) == digest, "updated/corrupt source: " + name)
        return b
    for _ in range(3):
        try:
            req = Request(url, headers={"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) Chrome/135.0"})
            with urlopen(req, timeout=35) as r:
                b = r.read()
            check(sha(b) == digest, "updated/corrupt source: " + name)
            return b
        except OSError:
            time.sleep(1)
    raise OSError("source unavailable: " + url)


def download_sources(source_records, kinds, local):
    def get(pair):
        name, rec = pair
        return name, read(name, rec["url"], rec["sha256"], local)
    with ThreadPoolExecutor(max_workers=8) as p:
        return dict(p.map(get, ((k,v) for k,v in source_records.items() if v["kind"] in kinds)))


def read_metadata(soft):
    found = {}
    for x in soft.decode("utf-8").split("^SAMPLE = ")[1:]:
        lines = x.splitlines()
        acc = lines[0]
        fields = {}
        for ln in lines[1:]:
            if ln.startswith("!Sample_characteristics_ch1 = "):
                _, _, content = ln.partition(" = ")
                a, sep, b = content.partition(":")
                if sep:
                    fields[a.lower().strip()] = b.strip()
            if re.search(r"!Sample_supplementary_file = .+\.CEL\.gz$", ln, re.I):
                path = ln.split(" = ",1)[1].replace("ftp://", "https://", 1)
                fields["cel_url"] = path
                fields["cel_file"] = re.sub(r"^GSM[0-9]+_", "", path.rsplit("/",1)[1])
        found[acc] = fields
    return found


def reconstruct_groups(meta):
    cx = {}
    for s in ("GSE45267","GSE45434","GSE45435","GSE45436"):
        h = Counter(v["tissue"] for v in meta[s].values())
        cx[s] = {"specimens": len(meta[s]), "normal": h["Normal"], "tumour": h["Tumor"]}
    a,b,c = (set(meta[s]) for s in ("GSE45267","GSE45434","GSE45435"))
    d = set(meta["GSE45436"])
    union_ok = (a | b | c) == d and len(a)+len(b)+len(c)==len(d)
    check(union_ok, "GSM child lists do not form the expected partition")
    return cx


def audit_cel_pairs(pair_data, meta, local, download):
    a_series = pair_data["match_selection"]["left"]
    compare = pair_data["match_selection"]["right"]
    cels = {s:{v["cel_file"]:(acc,v["cel_url"]) for acc,v in meta[s].items() if "cel_file" in v}
            for s in [a_series] + compare}
    observed_tests = set()
    summary = defaultdict(lambda: {"same_basename_candidates": 0, "identical_GSM": 0,
                                   "different_gzip_sha256": 0, "identical_CEL_sha256": 0,
                                   "identical_intensity_sha256": 0})
    for q in pair_data["comparisons"]:
        a,b = q["files"]
        check(a["series"] == a_series and b["series"] in compare, "unexpected series pairing")
        for x in (a,b):
            acc,url = cels[x["series"]][q["file"]]
            check(acc == x["GSM"] and url == x["url"], "CEL source mapping differs from GEO")
        y=summary[b["series"]]
        y["same_basename_candidates"]+=1
        y["identical_GSM"]+=a["GSM"]==b["GSM"]
        y["different_gzip_sha256"] += a["sha_gzip"] != b["sha_gzip"]
        y["identical_CEL_sha256"] += a["sha_CEL"] == b["sha_CEL"]
        y["identical_intensity_sha256"] += bool(a["intensity_sha"] and a["intensity_sha"] == b["intensity_sha"])
        observed_tests.add((b["series"],q["file"]))
    expected={(s,k) for s in compare for k in cels[a_series].keys() & cels[s].keys()}
    check(observed_tests == expected, "same-filename candidate set is incomplete")
    if download:
        urls = {f["url"]: f for q in pair_data["comparisons"] for f in q["files"]}
        def get(x):
            name=x["url"].rsplit("/",1)[1]
            compressed=read(name, x["url"], x["sha_gzip"], local)
            raw=gzip.decompress(compressed)
            check(sha(raw)==x["sha_CEL"] and len(raw)==x["cel_bytes"], "decompressed CEL differs " + name)
            if x["intensity_sha"]:
                check(raw[:8]==b"@\x00\x00\x00\x04\x00\x00\x00", "expected XDA v4 CEL " + name)
                cols,rows,n=struct.unpack_from("<iii", raw, 8)
                offset=20
                for _ in range(3): offset+=4+struct.unpack_from("<i",raw,offset)[0]
                offset+=16
                cell_bytes=b"".join(raw[j:j+4] for j in range(offset,offset+10*n,10))
                check([cols,rows,n]==x["shape"] and sha(cell_bytes)==x["intensity_sha"], "CEL intensity hash changed " + name)
        with ThreadPoolExecutor(max_workers=8) as p:
            list(p.map(get,urls.values()))
    return dict(summary)


def forest(rows):
    ys=[r["tumour_mean"]-r["nontumour_mean"] for r in rows]
    vv=[r["tumour_sd"]**2/r["tumour_n"]+r["nontumour_sd"]**2/r["nontumour_n"] for r in rows]
    w=[1/x for x in vv]
    sw=sum(w)
    mu=sum(u*v for u,v in zip(ys,w))/sw
    q=sum((u-mu)**2*v for u,v in zip(ys,w))
    df=len(rows)-1
    tau2=max(0.,(q-df)/(sw-sum(x*x for x in w)/sw))
    ww=[1/(v+tau2) for v in vv]
    rmu=sum(y*v for y,v in zip(ys,ww))/sum(ww)
    def fint(z,wt):
        h=Z95/sqrt(wt)
        return [z,z-h,z+h]
    return {"sources":[r["cohort"] for r in rows],"fixed":fint(mu,sw),"random_DL":fint(rmu,sum(ww)),
            "Q":q,"I_squared_pct":100*max(0.,1-df/q),"tau_squared_DL":tau2,
            "fixed_weights_pct":[100*x/sw for x in w]}


def t_rebuild(r):
    x,s,n = (r[k] for k in ("tumour_mean","tumour_sd","tumour_n"))
    y,t,m = (r[k] for k in ("nontumour_mean","nontumour_sd","nontumour_n"))
    pooled_var=((n-1)*s*s+(m-1)*t*t)/(n+m-2)
    return (x-y)/sqrt(pooled_var*(1/n+1/m)), (x-y)/sqrt(s*s/n+t*t/m)


def data_probe(b, accession):
    ids=None
    with gzip.open(io.BytesIO(b),"rt",encoding="utf-8") as f:
        for line in f:
            k,_,tail=line.partition("\t")
            if k=="!Sample_geo_accession":
                ids=next(csv.reader([tail],delimiter="\t"))
            elif k.strip('"')==accession:
                values=next(csv.reader([tail],delimiter="\t"))
                check(ids is not None and len(ids)==len(values), "GEO probe matrix dimensions do not match")
                return {i:float(v) for i,v in zip(ids,values) if v not in ("null","NA","")}
    raise ValueError("probe not found: " + accession)


def summary(x):
    return {"n":len(x),"mean":mean(x),"SD":stdev(x)}


def comparison(t,n,paired=False):
    check(not paired or len(t)==len(n),"paired groups have different sizes")
    q=stats.ttest_rel(t,n) if paired else stats.ttest_ind(t,n,equal_var=True)
    m=mean(t)-mean(n)
    output={"tumour":summary(t),"nontumour":summary(n),"difference":m,"t":float(q.statistic),"p":float(q.pvalue)}
    if paired:
        d=[a-b for a,b in zip(t,n)]
        h=float(stats.t.ppf(.975,len(d)-1))*stdev(d)/sqrt(len(d))
        output["paired_diff_95ci"]=[m-h,m+h]
    return output


def validate_expression(data, m, meta, cel):
    p=m["cohort_GAS5"]["probe"]
    expr={k:data_probe(data[k+".series-matrix.txt.gz"],p) for k in ("GSE45267","GSE45436","GSE55092")}
    out={}
    for s in ("GSE45267","GSE45436"):
        ys=expr[s]
        labels=meta[s]
        check(ys.keys()==labels.keys(),"metadata and expression GEO GSM lists differ")
        n=[ys[g] for g in ys if labels[g]["tissue"]=="Normal"]
        t=[ys[g] for g in ys if labels[g]["tissue"]=="Tumor"]
        out[s]={"official_labels":comparison(t,n)}
        if s=="GSE45436":
            remove={q["files"][1]["GSM"] for q in cel["comparisons"]
                    if q["files"][1]["series"]=="GSE45434" and q["files"][0]["sha_CEL"]==q["files"][1]["sha_CEL"]}
            out[s]["discard_identical_training_II_arrays"]=comparison(
                [ys[g] for g in ys if labels[g]["tissue"]=="Tumor" and g not in remove],n)
    ys=expr["GSE55092"]
    roles=meta["GSE55092"]
    check(ys.keys()==roles.keys(),"metadata and expression GEO GSM lists differ")
    tissue=defaultdict(list)
    for k,x in roles.items():
        g=x["distance from the tumor center"]
        check(g.startswith(("tumor area","non-tumor area")),"unexpected anatomical area")
        tissue[g.startswith("tumor area")].append(ys[k])
    raw=comparison(tissue[True],tissue[False])
    out["GSE55092"]={"GEO_source_declared_donors":m["cohort_GAS5"]["donors_declared_by_GEO"],"specimen_level":raw}
    for whole,name in ((False,"paired_aggregate_literal_labels"),(True,"paired_aggregate_literal_labels_whole_tissue_only")):
        by=defaultdict(lambda:defaultdict(list))
        for k,x in roles.items():
            if whole and x.get("sample type")!="whole liver tissue (WLT)":
                continue
            c=x["distance from the tumor center"].startswith("tumor area")
            by[x["patient id"]][c].append(ys[k])
        both=[d for _,d in sorted(by.items()) if d.keys()=={True,False}]
        out["GSE55092"][name]=comparison([mean(d[True]) for d in both],[mean(d[False]) for d in both],paired=True)
    return out


def audit(m,cel,args):
    kinds={"GEO_metadata"}
    if args.verify_publications or args.all: kinds.add("publication")
    if args.expression_matrices or args.all: kinds.add("GEO_matrix")
    data=download_sources(m["sources"],kinds,args.source_dir)
    meta={k.split(".")[0]:read_metadata(v) for k,v in data.items() if k.endswith(".samples.soft")}
    counts=reconstruct_groups(meta)
    cel_out=audit_cel_pairs(cel,meta,args.source_dir,args.raw_cel or args.all)
    r=m["forest_rows"]
    b={"GEO_specimen_variation":counts,"cel_pair_tests":cel_out,
       "upper_bound_distinct_CELs_in_GSE45436":counts["GSE45436"]["specimens"]-cel_out["GSE45434"]["identical_CEL_sha256"],
       "meta":{"all":forest(r),"remove_parent_GSE45436":forest(r[:1]+r[2:]),
               "remove_child_GSE45267":forest(r[1:]),
               "remove_parent_and_GSE55092":forest(r[:1]+r[3:]),
               "remove_child_and_GSE55092":forest(r[1:2]+r[3:])},
       "two_sample_t_tests_using_printed_group_stats":{i["cohort"]:dict(zip(("pooled_t","Welch_t"),t_rebuild(i))) for i in r}}
    if "GEO_matrix" in kinds:
        b["expression"]=validate_expression(data,m,meta,cel)
    return b


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest",type=Path,default=HERE/"sources.json")
    ap.add_argument("--cel-pairs",type=Path,default=HERE/"cel-pairs.json")
    ap.add_argument("--source-dir",type=Path,help="Local originals named as in metadata or raw URL basenames")
    ap.add_argument("--verify-publications",action="store_true")
    ap.add_argument("--expression-matrices",action="store_true")
    ap.add_argument("--raw-cel",action="store_true",help="Fetch and verify all original files, about 220 MB")
    ap.add_argument("--all",action="store_true",help="Verify all originals, about 330 MB")
    args=ap.parse_args()
    m=json.loads(args.manifest.read_text(encoding="utf-8"))
    c=json.loads(args.cel_pairs.read_text(encoding="utf-8"))
    print(json.dumps(audit(m,c,args),indent=2,sort_keys=True,ensure_ascii=False))


if __name__=="__main__":
    main()
