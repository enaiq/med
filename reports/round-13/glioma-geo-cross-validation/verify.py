#!/usr/bin/env python3
"""Reproduce the cohort and raw-chip audit. Python 3.10+, NumPy; --figure adds PyMuPDF.
  python verify.py --figure --raw --csv matched-ids.csv > results.json
Optional --cache DIRECTORY stores public input archives; raw CEL are streamed.
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import urllib.request

import numpy as np

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/"
ORIGINAL = "https://gxyxzz.gxmsi.cn/web/doc/download/77839"
ORIGINAL_SHA = "05303b0ff204ed9a1318ebc11fd2909c4046fb67a46fb5302b24c2274e19052f"
FIG7_SHA = "4649f55914002675d91a191286c6ac5ee393693eb1e18a1d53236edc6e9b7941"
FIG6_SHA = "eccbe2c9c03756cc784994e842d19f75cd2aaa0f49d2e18fb1b17d8398b84a37"
MATRIX = {
    "GSE4290": "d5c2c6deb425a3e198b9b79532ed5f75930aa6afe1117e86195c03873ceabe45",
    "GSE50161": "01be5efa65e7e9cda2f1b0213c8dbf4ffaa5dc0deedab54bef64c041c1065af5",
    "GSE66354": "bd83998667302bbf3d2e32acba484b1219800bd7c9291364fdd38a24e1d9d919",
    "GSE11650": "83ad6e389f2830fe8df906a5b5346ae27865bb8685249a448b14fb1f1111a62c",
    "GSE116520": "d245cf4e3cc6f8d3423f8c63abe4e7c8925dc1e6073a14bdaaec3e5b5efb84be",
    "GSE15824": "c5274bb7f6c928623002b3ba0e0fd43d497a0b6159f7535695e7f87fba3570b4",
    "GSE108474": "6fc61e4c7355f9451ac7e40a4e41f66373e0e9c3adf891789ac18e78a4d2abd3",
    "GSE68848": "cd0cd7e365dea0ce4ee17e082013b59578c4fd3809621d4a54446dd7996e2ae0",
}
PANEL = {
    "A": {"series": ["GSE4290", "GSE50161"], "case":111, "control":36, "auc":.952, "ci":[.921,.979]},
    "B": {"series": ["GSE66354"], "case":19, "control":13, "auc":1.000, "ci":[1.000,1.000]},
    "C": {"series": ["GSE11650"], "case":17, "control":8, "auc":.993, "ci":[.956,1.000]},
    "D": {"series": ["GSE15824"], "case":12, "control":2, "auc":.958, "ci":[.875,1.000]},
}


def matrix_url(g):
    return f"{BASE}series/{g[:-3]}nnn/{g}/matrix/{g}_series_matrix.txt.gz"


def open_url(url):
    return urllib.request.urlopen(urllib.request.Request(url, headers={
        "User-Agent":"Mozilla/5.0", "Referer":"https://gxyxzz.gxmsi.cn/web/doc/77839"
        if "gxmsi.cn" in url else "https://www.ncbi.nlm.nih.gov/geo/",
    }), timeout=75)


def fetch(url, expected, cache, name=None):
    target = cache / (name or url.split("/")[-1]) if cache else None
    if target and target.exists():
        b = target.read_bytes()
    else:
        with open_url(url) as h:
            b = h.read()
    digest = hashlib.sha256(b).hexdigest()
    if digest != expected:
        raise ValueError(f"{url}: SHA256 {digest}, expected {expected}")
    if target and not target.exists():
        target.write_bytes(b)
    return b


def matrix(g, cache, expr=False):
    u=matrix_url(g)
    b=fetch(u,MATRIX[g],cache)
    fields, info = defaultdict(list), defaultdict(list)
    vals={}
    with gzip.open(io.BytesIO(b), "rt", encoding="latin1", newline="") as f:
        for line in f:
            if line.startswith("!Sample_"):
                a=next(csv.reader([line],delimiter="\t"))
                fields[a[0][8:]].append(a[1:])
            elif line.startswith("!Series_"):
                a=next(csv.reader([line],delimiter="\t"))
                info[a[0][8:]].extend(a[1:])
            elif line.startswith("!series_matrix_table_begin"):
                break
        ids=fields["geo_accession"][0]
        if expr:
            probehead=next(csv.reader([next(f)],delimiter="\t"))
            assert ids==probehead[1:]
            for line in f:
                if line.startswith("!series_matrix_table_end"):
                    break
                a=next(csv.reader([line],delimiter="\t"))
                if len(a)!=1+len(ids): continue
                v=np.array([float(x) if x.lower() not in {"na","nan","null",""} else np.nan
                            for x in a[1:]],dtype=np.float32)
                assert a[0] not in vals
                vals[a[0]]=v
    assert len(ids)==len(set(ids))
    samples={s:{k:[col[i] for col in rows] for k,rows in fields.items()} for i,s in enumerate(ids)}
    return {"samples":samples,"vals": vals,"title":info["title"][0], "platform":info["platform_id"],
            "organisms":sorted(set(x for s in samples.values() for x in s["organism_ch1"])),
            "file":u,"sha256":MATRIX[g]}


def title(x):
    return x["title"][0]


def label(g, x):
    t=title(x).lower()
    c="|".join(x["characteristics_ch1"]).lower()
    if g=="GSE4290":
        if "diagnostic: glioblastoma" in c: return "gbm"
        if re.search(r"non.tumor|non.neoplastic", c): return "normal"
    if g=="GSE50161":
        if "tissue: glioblastoma" in c: return "gbm"
        if "disease state: normal" in c: return "normal"
    if g=="GSE66354":
        if t.startswith("gbm_") and "high grade glioma" in c: return "gbm"
        if "disease state: normal brain" in c: return "normal"
    if g=="GSE116520":
        if "tissue: tumour core" in c: return "gbm"
        if "tissue: non-neoplastic brain tissue" in c: return "normal"
    if g=="GSE15824":
        if re.fullmatch(r"glioblastoma_\d+",t): return "gbm"
        if re.fullmatch(r"normal brain_\d+",t): return "normal"
    if g in ("GSE108474","GSE68848"):
        if re.search(r"glioblastoma|\bgbm\b",c): return "gbm"
        if re.search(r"non.tumor|non.neoplastic|normal.tissue|normal.brain|not.tumor",c): return "normal"
    return "other"


def cel(x):
    return next((l.replace("ftp://","https://") for l in x.get("supplementary_file",[])
                 if l.lower().endswith(".cel.gz")),"")


def cel_key(x):
    return re.sub(r"^GSM[0-9]+_","",cel(x).rsplit("/",1)[-1],flags=re.I).upper()


def file_fingerprint(url):
    for attempt in range(3):
        try:
            with open_url(url) as f,gzip.GzipFile(fileobj=f) as raw:
                digest=hashlib.sha256()
                n=0
                while b:=raw.read(2**20):
                    n+=len(b)
                    digest.update(b)
                return n,digest.hexdigest()
        except (OSError,TimeoutError):
            if attempt == 2: raise
            time.sleep(.5)


def verify_cels(jobs):
    with ThreadPoolExecutor(max_workers=8) as p:
        fs={u:p.submit(file_fingerprint,u) for u in sorted(set(u for z in jobs for u in z))}
        res={u:x.result() for u,x in fs.items()}
    return [dict(training_n=res[l][0],training_sha256=res[l][1],validation_n=res[r][0],
                 validation_sha256=res[r][1],exact=res[l]==res[r]) for l,r in jobs]


def roc_overlap(y, is_shared):
    n=Counter(y)
    nz=Counter(a for a,b in zip(y,is_shared) if not b)
    overlap=Counter(a for a,b in zip(y,is_shared) if b)
    all_pairs=n["gbm"]*n["normal"]
    disjoint_pairs=nz["gbm"]*nz["normal"]
    both_shared=overlap["gbm"]*overlap["normal"]
    return {"all_classes":dict(n),"shared_classes":dict(overlap),
            "disjoint_classes":{x:nz[x] for x in ("gbm","normal")},
            "all_case_control_pairs":all_pairs,"both_shared_pairs":both_shared,
            "one_shared_pairs":all_pairs-both_shared-disjoint_pairs,
            "neither_shared_pairs":disjoint_pairs,"independent_AUC_defined":bool(disjoint_pairs)}


def corrs(a,b,pairs):
    ar,br=a["vals"],b["vals"]
    p=sorted(set(ar)&set(br))
    l,r=np.stack([ar[q] for q in p]),np.stack([br[q] for q in p])
    ok=np.isfinite(l).all(1)&np.isfinite(r).all(1)
    l,r=l[ok].astype(np.float64),r[ok].astype(np.float64)
    ai={x:i for i,x in enumerate(a["samples"])}
    bi={x:i for i,x in enumerate(b["samples"])}
    result={}
    individual={}
    for center in (False,True):
        u,v=l.copy(),r.copy()
        if center:
            u-=u.mean(1,keepdims=True)
            v-=v.mean(1,keepdims=True)
        u-=u.mean(0,keepdims=True)
        v-=v.mean(0,keepdims=True)
        cor=(u/np.linalg.norm(u,axis=0)).T@(v/np.linalg.norm(v,axis=0))
        arank,brank=np.argmax(cor,axis=1),np.argmax(cor,axis=0)
        k="probe_centered" if center else "ordinary"
        score=[float(cor[ai[i],bi[j]]) for i,j in pairs]
        matches=[bool(arank[ai[i]]==bi[j] and brank[bi[j]]==ai[i]) for i,j in pairs]
        result[k]={"common_probes":len(p),"complete_probes":int(ok.sum()),
                   "range":[min(score),max(score)],"median":float(np.median(score)),
                   "mutual_nearest_pairs":sum(matches)}
        for (i,j),s,m in zip(pairs,score,matches):
            individual.setdefault((i,j),{}).update({f"{k}_pearson":s,f"{k}_mutual_nearest":m})
    return result,individual


def direct_parent(v):
    desc={m.group(1) for s in v.get("description",[]) 
          if (m:=re.fullmatch(r"reanalysis of (GSM\d+)",s.strip(),flags=re.I))}
    rel={m.group(1) for s in v.get("relation",[]) 
         if (m:=re.fullmatch(r"reanalysis of:\s*(GSM\d+)",s.strip(),flags=re.I))}
    assert desc==rel
    return next(iter(rel)) if rel else None


def official_figure(cache):
    import fitz
    b=fetch(ORIGINAL,ORIGINAL_SHA,cache,"Guangxi-Medical-Li-2023.pdf")
    doc=fitz.open(stream=b,filetype="pdf")
    assert len(doc)==8
    f6,f7=doc.extract_image(62),doc.extract_image(64)
    h6,h7=[hashlib.sha256(x["image"]).hexdigest() for x in (f6,f7)]
    assert (h6,h7)==(FIG6_SHA,FIG7_SHA)
    return {"url":ORIGINAL,"sha256":ORIGINAL_SHA,"pages":len(doc),"PDF_page_Fig7":5,
            "Fig6_decoded_image_sha256":h6,"Fig7_decoded_image_sha256":h7,
            "Fig7_px":[f7["width"],f7["height"]],"transcribed_below":PANEL}


def main(args):
    if args.cache: args.cache.mkdir(exist_ok=True,parents=True)
    names=list(MATRIX if args.rembrandt or args.rembrandt_csv else list(MATRIX)[:6])
    d={g:matrix(g,args.cache,g in ("GSE50161","GSE66354")) for g in names}
    train,val=d["GSE50161"],d["GSE66354"]
    a,b=train["samples"],val["samples"]
    parents={k:direct_parent(x) for k,x in b.items()}
    pairs=sorted(((i,j) for j,i in parents.items() if i in a),key=lambda p:p[1])
    assert len(pairs)==64
    assert not (set(a)&set(b))
    cf,ci=corrs(train,val,pairs)
    identity=[]
    for i,j in pairs:
        x,y=a[i],b[j]
        L=label("GSE50161",x)
        R=label("GSE66354",y)
        back="Reanalyzed by: "+j in x["relation"]
        assert back
        identity.append({"training":i,"validation":j,"training_title":title(x),"validation_title":title(y),
                         "training_label":L,"validation_label":R,"annotation":"reanalysis of "+i,
                         "training_reverse_relation":int(back),"both_used_in_binary_task":int(L==R and L!="other"),
                         "training_CEL":cel(x),"validation_CEL":cel(y),**ci[i,j]})
    claimed=[z for z in identity if z["both_used_in_binary_task"]]
    assert len(claimed)==30
    raw=[]
    if args.raw:
        raw=verify_cels([(z["training_CEL"],z["validation_CEL"]) for z in claimed])
        assert all(x["exact"] for x in raw)
        for x,r in zip(claimed,raw): x.update(r)
    if args.csv:
        keys=list(identity[0])+[x for r in raw[:1] for x in r if x not in identity[0]]
        # The first registered pair can itself be a raw-verified record.
        extras=[k for r in raw[:1] for k in r if k not in keys]
        with args.csv.open("w",encoding="utf-8",newline="") as f:
            w=csv.DictWriter(f,fieldnames=keys+extras,lineterminator="\n")
            w.writeheader();w.writerows(identity)
    yy={s:label("GSE66354",x) for s,x in b.items()}
    yy={s:l for s,l in yy.items() if l!="other"}
    shared={z["validation"] for z in claimed}
    result={"source_zip":{k:{f:x[f] for f in ("title","file","platform","organisms","sha256")} for k,x in d.items()},
            "figure7_transcription":PANEL,"PN_NBM_in_selected_datasets":{},
            "GSE66354_fig7B":roc_overlap(list(yy.values()),[s in shared for s in yy]),
            "GSE66354_binary_residual_accessions":[i for i in yy if i not in shared],
            "direct_GSE50161_GSE66354_pairs":len(pairs),"all_direct_pairs_reverse_relations":all(z["training_reverse_relation"] for z in identity),
            "direct_binary_pairs_all":len(claimed),"processed_expression_controls":cf,
            "raw_confirmed":sum(r["exact"] for r in raw),"raw_requested":bool(args.raw)}
    for g,u in d.items():
        c=Counter(label(g,x) for x in u["samples"].values())
        result["PN_NBM_in_selected_datasets"][g]={"GBM":c["gbm"],"normal":c["normal"],
                                                 "other":c["other"],"all_rows":len(u["samples"])}
    assert result["GSE66354_fig7B"]["neither_shared_pairs"]==0
    for g,n in (("GSE4290",(77,23)),("GSE50161",(34,13)),("GSE66354",(19,13)),
                ("GSE116520",(17,8)),("GSE15824",(12,2)),("GSE11650",(0,0))):
        counts=result["PN_NBM_in_selected_datasets"][g]
        assert (counts["GBM"],counts["normal"])==n, (g,counts)
    if args.figure:
        result["publisher_assets"]=official_figure(args.cache)
    if args.rembrandt or args.rembrandt_csv:
        r,s=d["GSE108474"]["samples"],d["GSE68848"]["samples"]
        rfile,sfile=[{cel_key(x): k for k,x in z.items() if cel_key(x)} for z in (r,s)]
        shared=set(rfile)&set(sfile)
        assert len(rfile)==len(r) and len(sfile)==len(s)
        assert len(shared)==550
        labels=Counter((label("GSE108474",r[rfile[k]]),label("GSE68848",s[sfile[k]])) for k in shared)
        def duplicate(x):
            return any("duplicate specimen: no data in matrix." in y.lower() for y in x.get("description",[]))
        marked={k for k,x in r.items() if duplicate(x)}
        counts=Counter(label("GSE108474",r[k]) for k in marked)
        if any("data_row_count" in r[k] for k in marked):
            assert set(["0"]).issuperset({r[k]["data_row_count"][0] for k in marked})
        assert counts==Counter({"gbm":7,"other":1})
        eligible_r={k for k,x in r.items() if k not in marked and label("GSE108474",x)!="other"}
        eligible_s={k for k,x in s.items() if label("GSE68848",x)!="other"}
        eligible_k={cel_key(x) for k,x in r.items() if k in eligible_r}
        eligible_h={cel_key(x) for k,x in s.items() if k in eligible_s}
        assert eligible_k.issubset(eligible_h)
        raw_samples=[]
        for kind in ("gbm","normal","other"):
            key=next(k for k in sorted(shared) if label("GSE108474",r[rfile[k]])==kind
                     and label("GSE68848",s[sfile[k]])==kind and rfile[k] not in marked)
            raw_samples.append((rfile[key],sfile[key],kind,key,cel(r[rfile[key]]),cel(s[sfile[key]])))
        rem_raw=[]
        if args.raw:
            obs=verify_cels([(l,u) for a0,b0,k,j,l,u in raw_samples])
            assert all(o["exact"] for o in obs)
            rem_raw=[dict(gs108474=a0,gs68848=b0,label=k,cel_key=j,gs108474_cel=l,gs68848_cel=u,**o)
                     for (a0,b0,k,j,l,u),o in zip(raw_samples,obs)]
        result["REMBRANDT_same_CEL_key"]={"n_108474":len(r),"n_68848":len(s),"both":len(shared),
             "raw_accession_GSM_intersection":len(set(r)&set(s)),
             "same_CEL_both_GBM":labels["gbm","gbm"],"same_CEL_both_normal":labels["normal","normal"],
             "GSE108474_duplicate_specimen_marked_counts":dict(counts),
             "GSE108474_duplicate_specimen_marked_GSM":sorted(marked),
             "GSE108474_eligible_after_excluding_archive_marked":len(eligible_r),
             "GSE68848_eligible":len(eligible_s),"nominal_rows_if_stacked":len(eligible_r)+len(eligible_s),
             "unique_chip_keys_if_stacked":len(eligible_k|eligible_h),
             "raw_examples":rem_raw}
        if args.rembrandt_csv:
            with args.rembrandt_csv.open("w",encoding="utf-8",newline="") as f:
                w=csv.writer(f,lineterminator="\n")
                w.writerow(["original_CEL_basename","GSE108474","GSE68848","GSE108474_label","GSE68848_label",
                            "GSE108474_marked_duplicate_with_blank_matrix","GSE108474_confirmed_binary_input",
                            "GSE68848_confirmed_binary_input"])
                for k in sorted(shared):
                    i,j=rfile[k],sfile[k]
                    w.writerow([k,i,j,label("GSE108474",r[i]),label("GSE68848",s[j]),int(i in marked),
                                int(i in eligible_r),int(j in eligible_s)])
    print(json.dumps(result,indent=2,sort_keys=True,allow_nan=False))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",type=Path)
    p.add_argument("--csv",type=Path)
    p.add_argument("--raw",action="store_true")
    p.add_argument("--figure",action="store_true")
    p.add_argument("--rembrandt",action="store_true")
    p.add_argument("--rembrandt-csv",type=Path)
    main(p.parse_args())
