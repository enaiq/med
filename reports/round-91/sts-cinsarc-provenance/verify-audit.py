#!/usr/bin/env python3
"""Aggregate GEO lineage, risk counts, and deterministic CEL spot checks.

On-disk downloaded sources are public GEO, not part of the deliverable.
Subject/sample keys only enter temporary joins, never appear in output.
"""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal, InvalidOperation
import gzip
import hashlib
import json
from pathlib import Path
import re
from statistics import median
from urllib.request import urlopen

SERIES=("GSE21050","GSE71118","GSE71119")
A,B,C=SERIES
ROOT="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
D=Decimal

def download(url, path):
    with urlopen(url, timeout=50) as r, path.open("wb") as w:
        for block in iter(lambda:r.read(1<<20), b""):
            w.write(block)

def soft(cache,g,offline):
    f=cache/(g+"-brief.soft")
    if not f.is_file():
        if offline:
            raise RuntimeError("Public audit source missing in cache")
        download(f"{ROOT}?acc={g}&targ=all&form=text&view=brief", f)
    rows={}
    cur=None
    for line in f.read_text(encoding="utf-8").splitlines():
        h,sep,v=line.partition(" = ")
        if not sep: continue
        if h=="^SAMPLE":
            cur={"characteristics":{},"supplementary":[]}
            rows[v]=cur
        elif cur is not None and h.startswith("!Sample_"):
            key=h[len("!Sample_"):]
            if key=="characteristics_ch1":
                x,_,y=v.partition(": ")
                cur["characteristics"][x]=y
            elif key=="supplementary_file":
                cur["supplementary"].append(v)
            else:
                cur[key]=v
    expected={A:310,B:312,C:136}
    if len(rows)!=expected[g]:
        raise RuntimeError("GEO series cardinality changed or response not valid SOFT")
    return rows

def ratio(n,d):
    return round(n/d,9)

def field(rec,k):
    return rec["characteristics"].get(k)

def time(rec):
    try:
        u=field(rec,"time")
        return D(u) if u else None
    except InvalidOperation:
        return None

def event(rec):
    return (field(rec,"metastasis") or "").casefold()

def serialize_agreement(x,y,pairs):
    event_counts=Counter((event(x[a]) or "missing",event(y[b]) or "missing")
                         for a,b in pairs)
    t=[(time(x[a]),time(y[b])) for a,b in pairs
       if time(x[a]) is not None and time(y[b]) is not None]
    delta=[float(q-p) for p,q in t]
    return {"pairs":len(pairs),"events_left_x_right":{
                l:{r:event_counts[l,r] for r in ("no","yes","missing")} for l in ("no","yes","missing")},
            "time_complete_pairs":len(t),"time_exact":sum(p==q for p,q in t),
            "time_within_0_01":sum(abs(p-q)<=D(".01") for p,q in t),
            "time_median_absolute_difference":round(median(abs(v) for v in delta),9)}

def thresholds(g,main):
    z=main["wang_pcm_figure_3"]["p_rocs"][g]
    return z["years"],[a+b for a,b in zip(z["high_risk"],z["low_risk"])]

def choose_bounded(full,n,overlap):
    a,b=full
    u,v=n
    return [max(0,overlap-(a-u)-(b-v)),min(u,v,overlap)]

def risk_row(rows, chosen, expected_years, expected):
    def calc(keys):
        return [sum(time(rows[k]) is not None and time(rows[k])>=t for k in keys)
                for t in expected_years]
    zeros=Counter(event(v) for v in rows.values() if time(v)==0)
    chosen_events=Counter(event(rows[k]) for k in chosen)
    times=[time(v) for v in rows.values() if time(v) is not None]
    positive=[t for t in times if t>0]
    full_risk=calc(rows)
    chosen_risk=calc(chosen)
    return {
        "axis_time_years":expected_years,"figure_total":expected,"source_all_numeric_time":len(times),
        "source_time_positive":len(positive),"source_events":dict(Counter(event(v) or "missing" for v in rows.values())),
        "source_zero_time_event_labels":dict(zeros),"at_risk_all_with_numeric_time":full_risk,
        "selection_candidate_n":len(chosen),"selection_candidate_events":dict(chosen_events),
        "selection_candidate_at_risk":chosen_risk,"figure_equal_all_risk_times":full_risk==expected,
        "figure_equal_candidate_risk_times":chosen_risk==expected,
    }

def cel_url(rec):
    v=next(z for z in rec["supplementary"] if z.upper().endswith(".CEL.GZ"))
    return v.replace("ftp://","https://",1)

def cel_proof(a,b,ab,cache,offline):
    ordered=sorted(ab.items(),key=lambda q:int(q[0][3:]))
    ks=[0,len(ordered)//2,len(ordered)-1]
    def job(t):
        i,rank=t
        q,p=ordered[rank]
        digests=[]
        for k,r in enumerate((a[p],b[q])):
            f=cache/f"test-{i}-{k}.cel.gz"
            if not f.exists():
                if offline:
                    raise RuntimeError("A public CEL spot-check input is missing.")
                download(cel_url(r),f)
            with gzip.open(f,"rb") as stream:
                h=hashlib.sha256()
                for block in iter(lambda:stream.read(1<<20), b""):
                    h.update(block)
            digests.append(h.digest())
        return digests[0]==digests[1]
    with ThreadPoolExecutor(max_workers=3) as ex:
        flags=list(ex.map(job,enumerate(ks)))
    return {"number_of_predefined_spot_pairs":len(ks),"byte_identical_uncompressed_pairs":sum(flags),
            "rule":"first, upper-middle, last of direct reanalyses in ascending GSE71118 GSM order"}

def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--cache",type=Path,required=True)
    parser.add_argument("--offline",action="store_true")
    args=parser.parse_args()
    args.cache.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=3) as ex:
        a,b,c=list(ex.map(lambda g:soft(args.cache,g,args.offline),SERIES))
    tx=json.loads(Path(__file__).with_name("figure-transcription.json").read_text())
    title_b={v["title"]:k for k,v in b.items()}
    title_c={v["title"]:k for k,v in c.items()}
    ab={k:m.group(1) for k,v in b.items()
        if (m:=re.fullmatch(r"Reanalysis of (GSM\d+)",v.get("description",""))) and m.group(1) in a}
    c_to_b={k:title_b[z] for k,v in c.items() if (z:=field(v,"paired microarray")) in title_b}
    b_to_c={k:title_c[z] for k,v in b.items() if (z:=field(v,"paired rna-seq")) in title_c}
    assert len(set(ab.values()))==len(ab) and len(b_to_c)==len(c_to_b)
    assert all(c_to_b.get(v)==k for k,v in b_to_c.items())
    assert len(title_b)==len(b) and len(title_c)==len(c)
    all_c=len(set(b_to_c)&set(ab))
    bnd_ab=choose_bounded((len(a),len(b)),(289,312),len(ab))
    bnd_bc=choose_bounded((len(b),len(c)),(312,123),len(b_to_c))
    cand_a={k for k,v in a.items() if time(v) is not None and time(v)>0}
    cand_c={k for k,v in c.items() if time(v) is not None and time(v)>0}
    cand_ab={k:v for k,v in ab.items() if v in cand_a}
    cand_bc={k:v for k,v in b_to_c.items() if v in cand_c}
    cand_triple=len(set(cand_ab)&set(cand_bc))
    n=len(cand_a)+len(b)+len(cand_c)
    total_full=len(a)+len(b)+len(c)
    n_groups=n-len(cand_ab)-len(cand_bc)
    ret={
        "public_series_cardinality":dict(zip(SERIES,(len(a),len(b),len(c)))),
        "public_totals":{
            "sum_of_record_rows":total_full,"ABC_triple_components":all_c,
            "GSE71118_to_GSE21050_direct_reanalyses":len(ab),
            "GSE71118_to_GSE71119_reciprocal_same_biospecimen":len(b_to_c),
            "components_at_documented_links":total_full-len(ab)-len(b_to_c),
        },
        "endpoint_versions": {
            "all_A_B_direct":serialize_agreement(a,b,[(v,k) for k,v in ab.items()]),
            "all_B_C_pairs":serialize_agreement(b,c,list(b_to_c.items())),
            "candidate_A_B_direct":serialize_agreement(a,b,[(v,k) for k,v in cand_ab.items()]),
            "candidate_B_C_pairs":serialize_agreement(b,c,list(cand_bc.items())),
        },
        "pcm_bounded_from_published_n_289_312_123": {
            "AB_direct_overlap_min_max":bnd_ab,"BC_explicit_pair_min_max":bnd_bc,
            "documented_components_min_max":[n-bnd_ab[1]-bnd_bc[1],n-bnd_ab[0]-bnd_bc[0]],
            "triple_lower_bound":max(0,all_c-(len(a)-289)-(len(c)-123))
        },
        "pcm_original_fields_risk_set_replay": {
            "candidate_rule":"A and C require archived time > 0, B keep all archive rows",
            "risk_sets":{
                A:risk_row(a,cand_a,*thresholds(A,tx)),
                B:risk_row(b,set(b),*thresholds(B,tx)),
                C:risk_row(c,cand_c,*thresholds(C,tx))},
            "AB":len(cand_ab),"BC":len(cand_bc),"triple":cand_triple,
            "components":n_groups,"input_record_rows":n,"redundant_rows":n-n_groups,
            "single_components":n_groups-len(cand_ab)-len(cand_bc)+cand_triple,
            "twice_components":len(cand_ab)+len(cand_bc)-2*cand_triple,
            "early_event_fraction_full_B_zero_time":ratio(sum(time(v)==0 and event(v)=="yes" for v in b.values()),len(b)),
            "high_risk_fraction":[ratio(d["high_risk"][0],d["high_risk"][0]+d["low_risk"][0])
                                  for d in tx["wang_pcm_figure_3"]["p_rocs"].values()],
        },
        "bmc_2021_AB_overlap_min_max_if_subsets_of_archives":
            choose_bounded((len(a),len(b)),tuple(tx["song_2021_table1"].values()),len(ab)),
        "raw_cel_spot":cel_proof(a,b,ab,args.cache,args.offline),
        "printed_roc_and_km":tx,
    }
    print(json.dumps(ret,ensure_ascii=False,sort_keys=True,indent=2))

if __name__=="__main__":
    main()
