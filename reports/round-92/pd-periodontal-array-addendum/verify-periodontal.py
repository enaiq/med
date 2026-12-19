#!/usr/bin/env python3
"""Reconcile public gingival arrays. The output contains aggregate figures only."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import re
from pathlib import Path
from urllib.request import urlopen
import numpy as np

A,B,C="GSE10334","GSE16134","GSE23586"
U,V="GSE173078","GSE173082"

def get(url, path):
    with urlopen(url,timeout=50) as r,path.open("wb") as w:
        for block in iter(lambda:r.read(1<<20),b""):w.write(block)

def src(folder,g,offline):
    p=folder/(g+".soft")
    if not p.exists():
        if offline:raise RuntimeError("Public GEO metadata cached file missing.")
        get(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}&targ=all&form=text&view=brief",p)
    rows={}
    for s in p.read_text().split("^SAMPLE = ")[1:]:
        ident=s.splitlines()[0]
        tit=re.search(r"^!Sample_title = (.*)$",s,re.M).group(1)
        geo=re.search(r"^!Sample_platform_id = (.*)$",s,re.M).group(1)
        archive=re.search(r"^!Sample_supplementary_file = (.*)$",s,re.M)
        rows[ident]=(tit,geo,archive.group(1) if archive else None)
    return rows

def pairable(r):
    out={}
    for sid,(t,_,url) in r.items():
        i,subject,phenotype=re.search(r"[Ss]ample (\d+) from patient (\d+), (Affected|Unaffected) site",t).groups()
        out[(int(subject),int(i))]=(sid,phenotype,url)
    assert len(out)==len(r)
    return out

def matrix(p,k,offline):
    path=p/(k+"-matrix.gz")
    if not path.exists():
        if offline:raise RuntimeError("Public GEO matrix cached file missing.")
        middle="GSE10nnn" if k==A else "GSE16nnn"
        get(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{middle}/{k}/matrix/{k}_series_matrix.txt.gz",path)
    with gzip.open(path,"rt") as f:
        for l in f:
            if l.startswith("!series_matrix_table_begin"): break
        cols=[x.strip('"') for x in next(f).strip().split("\t")[1:]]
        rows=[];probes=[]
        for line in f:
            if line.startswith("!series_matrix_table_end"):break
            a,_,b=line.rstrip().partition("\t")
            probes.append(a.strip('"'))
            rows.append(np.fromstring(b,sep="\t",dtype="f8"))
    return cols,probes,np.asarray(rows)

def exact_pair(cache,offline,group,n,r1,r2):
    def fetch(url,j):
        f=cache/f"{group}-{n}-{j}.cel.gz"
        if not f.exists():
            if offline:raise RuntimeError("Public CEL cached file missing.")
            get(url.replace("ftp://","https://",1),f)
        with gzip.open(f,"rb") as x:
            h=hashlib.sha256()
            for block in iter(lambda:x.read(1<<20),b""):h.update(block)
        return h.digest()
    return fetch(r1[2],0)==fetch(r2[2],1)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",type=Path,required=True);p.add_argument("--offline",action="store_true")
    args=p.parse_args();q=args.cache;q.mkdir(parents=True,exist_ok=True)
    om={g:src(q,g,args.offline) for g in (A,B,C,U,V)}
    a,b=map(pairable,(om[A],om[B]))
    same=sorted(set(a)&set(b))
    changed=[k for k in same if a[k][1]!=b[k][1]]
    one={(k[0]) for k in a};two={(k[0]) for k in b}
    with ThreadPoolExecutor(max_workers=4) as pool:
        check_a=pool.map(lambda z:exact_pair(q,args.offline,"cp-probe",z[0],a[z[1]],b[z[1]]),
                         enumerate((same[0],same[len(same)//2],same[-1])))
        check_b=pool.map(lambda z:exact_pair(q,args.offline,"cp-flip",z[0],a[z[1]],b[z[1]]),enumerate(changed))
        ids,pr,x=matrix(q,A,args.offline);j,ps,y=matrix(q,B,args.offline)
        assert pr==ps
        ia={v:i for i,v in enumerate(ids)};ib={v:i for i,v in enumerate(j)}
        u=x[:,[ia[a[k][0]] for k in same]];v=y[:,[ib[b[k][0]] for k in same]]
        eq=int(np.sum(u==v))
        u0=u-u.mean(axis=0);v0=v-v.mean(axis=0)
        r=np.sum(u0*v0,axis=0)/np.sqrt(np.sum(u0**2,axis=0)*np.sum(v0**2,axis=0))
        flips=[float(r[same.index(k)]) for k in changed]
        count_a=sum(check_a);count_b=sum(check_b)
    out={
        "source_counts":[len(a),len(b),len(om[C])],
        "within_study_donor_counts":[len(one),len(two)],
        "position_key_matches":len(same),"strict_key_and_label_matches":len(same)-len(changed),
        "donor_key_overlap":len(one&two),"validation_donor_keys_outside_shared_consortium":len(one-two),
        "old_label_rows_of_positional_matches":dict(Counter(a[k][1] for k in same)),
        "site_label_differences":dict(Counter(a[k][1]+"->"+b[k][1] for k in changed)),
        "pair_matrix_probe_count":len(pr),"exact_numeric_cells":eq,"all_comparable_cells":u.size,
        "matrix_Pearson_min_median_max":[round(float(v),9) for v in (r.min(),np.median(r),r.max())],
        "changed_label_pair_correlation_min_max":[round(v,9) for v in (min(flips),max(flips))],
        "byte_identical_after_gzip_fixed_first_middle_last":count_a,
        "byte_identical_after_gzip_changed_label_pairs":count_b,
        "yang_input_rows_in_three_gingival_series":len(a)+len(b)+len(om[C]),
        "yang_maximum_connected_groups_under_position_keys":len(a)+len(b)+len(om[C])-len(same),
        "rna_subseries_intersection_with_assay_mixed_superseries":len(set(om[U])&set(om[V])),
        "rna_subseries_size":len(om[U]),
        "assay_mix_parent_platform_counts":dict(Counter(r[1] for r in om[V].values())),
    }
    print(json.dumps(out,indent=2,sort_keys=True))
if __name__=="__main__":main()
