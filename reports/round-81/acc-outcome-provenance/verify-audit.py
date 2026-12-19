#!/usr/bin/env python3
"""Replicate ACC endpoint, probe and risk-table audits from published public GEO data."""
import argparse
from collections import Counter
import csv
import gzip
from hashlib import sha256
from io import BytesIO, TextIOWrapper
import json
from math import erfc, isfinite, sqrt
from pathlib import Path
import re
from statistics import mean, median
from urllib.request import Request,urlopen
from xml.etree import ElementTree as ET

GEO="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
FTP="https://ftp.ncbi.nlm.nih.gov/geo"
PM="https://pmc-oa-opendata.s3.amazonaws.com"
C="PMC11291411.1"
J="PMC12491137.1"
A="1559965_at"
B="1559966_a_at"
AP="1559965_PM_at"
BP="1559966_PM_a_at"
M={
  10927:("years to last followup","dead or alive at last followup",(A,B)),
  33371:("years to last followup","dead or alive at last followup",(A,B)),
  19750:("survival in years","survival status",(A,B)),
  76019:("efs.time","efs.event",(AP,BP)),
  76021:("efs.time","efs.event",()),
}
FIG_RISK={
 10927:([11,3,1,1,1,1,1,1,1,0,0],[13,12,9,4,4,2,1,1,1,1,1]),
 33371:([11,3,1,1,1,1,1,1,1,1,1],[12,11,8,6,6,5,4,3,2,1,1]),
 76021:([14,10,5,3,2,2,2,2,2,1,1],[15,13,11,10,10,10,8,8,8,6,4]),
 19750:([10,7,6,2,1,1,1,1,1,1,1],[12,10,9,8,8,8,7,6,5,4,3]),
}
CHEN_GROUPS={ 10927:([0,2.5,5,7.5,10,12.5],[9,5,2,1,0,0],[15,2,1,1,1,0]),
              19750:([0,5,10,15,20],[15,7,4,2,0],[7,2,0,0,0]),
              76019:([0,2,4,6,8],[23,16,11,1,0],[11,3,2,0,0]) }
S={
  **{f"GSE{g}.matrix.gz": f"{FTP}/series/GSE{str(g)[:-3]}nnn/GSE{g}/matrix/GSE{g}_series_matrix.txt.gz" for g in M},
  **{f"GSE{g}.series": f"{GEO}?acc=GSE{g}&targ=self&form=text&view=full" for g in (7062,70621,17674,76021)},
  "GPL570.soft":f"{GEO}?acc=GPL570&targ=self&form=text&view=full",
  "GPL13158.soft":f"{GEO}?acc=GPL13158&targ=self&form=text&view=full",
  **{f:f"{PM}/{C}/{f}" for f in (C+".xml","tau-13-07-1188-f2.jpg","tau-13-07-1188-supplementary.pdf")},
  **{f:f"{PM}/{J}/{f}" for f in (J+".xml","12672_2025_3649_Fig2_HTML.jpg")},
}

def q(n):return round(n,9)
def mat(blob,probes):
    meta={}; chars=[]; x={}
    with TextIOWrapper(gzip.GzipFile(fileobj=BytesIO(blob)),encoding="utf-8") as f:
        for l in f:
            if l.startswith("!series_matrix_table_begin"):break
            if l.startswith(("!Sample_geo_accession", "!Sample_title","!Sample_source_name_ch1","!Sample_characteristics_ch1")):
                k,*v=next(csv.reader([l],delimiter="\t"))
                if k=="!Sample_characteristics_ch1":chars.append(v)
                else:meta[k]=v
        if probes:
            for l in f:
                p=l.partition("\t")[0].strip('"')
                if p in probes:
                    k,*v=next(csv.reader([l],delimiter="\t"))
                    x[k]=[number(a) for a in v]
            assert set(x)==set(probes)
    info=[]
    for i,(_,title,source) in enumerate(zip(meta["!Sample_geo_accession"],meta["!Sample_title"],meta["!Sample_source_name_ch1"])):
        y={"title":title,"source":source}
        for c in chars:
            a,sep,b=c[i].partition(":")
            if sep:y[a.strip().lower()]=b.strip()
        info.append(y)
    return info,x

def number(t):
    try:return float(t)
    except (ValueError,TypeError):return float("nan")

def efs(rec,tkey,ekey):
    t=number(rec.get(tkey))
    e={"alive":0,"dead":1,"0":0,"1":1}.get(rec.get(ekey))
    return (t,e) if isfinite(t) and e is not None else None

def auc(t,e,x,day,strict=True):
    cases=[i for i in range(len(t)) if e[i]==1 and (t[i]<day if strict else t[i]<=day)]
    controls=[i for i in range(len(t)) if t[i]>day]
    pairs=[]
    for i in cases:
        g=1.
        for u in sorted({a for a,b in zip(t,e) if a<t[i] and not b}):
            g*=1-sum(a==u and b==0 for a,b in zip(t,e))/sum(a>=u for a in t)
        p=mean(float(x[i]>x[j])+.5*(x[i]==x[j]) for j in controls)
        pairs.append((p,1/g))
    return q(sum(p*w for p,w in pairs)/sum(w for _,w in pairs))

def lr(t,e,g):
    oe=var=0.
    for s in sorted({v for v,k in zip(t,e) if k}):
        at=[i for i in range(len(t)) if t[i]>=s]
        death=[i for i in at if t[i]==s and e[i]]
        nn,dd=len(at),len(death)
        if nn<=1:continue
        hi=sum(g[i] for i in at)
        oe+=sum(g[i] for i in death)-dd*hi/nn
        var+=dd*hi*(nn-hi)*(nn-dd)/(nn*nn*(nn-1))
    return q(erfc(abs(oe)/sqrt(2*var))) if var else 1.

def ris(t,grid,strict=False):
    return [len(t) if s==0 else sum(v>s if strict else v>=s for v in t) for s in grid]

def series(raw,n):
    rows=raw.decode(errors="replace").splitlines()
    assert f"^SERIES = GSE{n}" in rows
    tit,=[x.partition(" = ")[2] for x in rows if x.startswith("!Series_title = ")]
    return {"archive":f"GSE{n}","title":tit,
      "n":sum(s.startswith("!Series_sample_id = ") for s in rows),
      "platforms":[s.partition(" = ")[2] for s in rows if s.startswith("!Series_platform_id = ")]}

def main():
    cli=argparse.ArgumentParser()
    cli.add_argument("--inputs",type=Path)
    cli.add_argument("--offline",action="store_true")
    arg=cli.parse_args()
    def get(k,u):
        p=arg.inputs/k if arg.inputs else None
        if p and p.exists():return p.read_bytes()
        if arg.offline:raise FileNotFoundError(k)
        with urlopen(Request(u,headers={"User-Agent":"Public research data audit/1.0"}),timeout=90) as f:return f.read()
    files={k:get(k,v) for k,v in S.items()}
    platform={}
    for pl,ids in [(570,(A,B)),(13158,(AP,BP))]:
        hits={}
        for line in TextIOWrapper(BytesIO(files[f"GPL{pl}.soft"]),encoding="utf-8",errors="replace"):
            k=line.partition("\t")[0]
            if k in ids:
                cs=next(csv.reader([line],delimiter="\t"))
                assert cs[1]=="BC037827"
                hits[k]={"representative_GenBank_clone":cs[1],"official_gene_symbol":cs[10],"official_Entrez":cs[11]}
        assert len(hits)==2
        platform[f"GPL{pl}"]=hits
    raw={}; co={}; data={}
    for g,(tk,ek,ps) in M.items():
        raw[g],data[g]=mat(files[f"GSE{g}.matrix.gz"],ps)
        co[g]={i:efs(r,tk,ek) for i,r in enumerate(raw[g]) if efs(r,tk,ek) is not None}
    chen={}
    printed={10927:[.859,.610,.603],19750:[.729,.611,.628],76019:[.792,.778,.925]}
    for g in CHEN_GROUPS:
        ts,lo,hi=CHEN_GROUPS[g]
        ps=data[g].copy()
        ps["mean_of_two"]=[mean(a) for a in zip(*ps.values())]
        table={}
        for k,v in ps.items():
            idx=list(co[g])
            thr=sorted(v[i] for i in idx)[lo[0]-1]
            for case in ("all_readable_OS_or_EFS","exclude_under_30_days_fixed_threshold"):
                ix=idx if case=="all_readable_OS_or_EFS" else [i for i in idx if co[g][i][0]>=30/365.25]
                t,e=map(list,zip(*(co[g][i] for i in ix)))
                f=[v[i] for i in ix]
                groups=[a>thr for a in f]
                cut=median(f)
                out=table.setdefault(k,{})
                out[case]={"n":len(ix),"events":sum(e),"high_risk_table":ris([z for z,j in zip(t,groups) if j],ts),
                           "low_risk_table":ris([z for z,j in zip(t,groups) if not j],ts),
                           "logrank_p":lr(t,e,groups),"median_split_logrank_p":lr(t,e,[a>cut for a in f]),
                           "AUC_1_3_5_years":[auc(t,e,f,z) for z in [1,3,5]],
                           "at_risk_at_5_years":sum(z>=5 for z in t)}
        chen[g]={"archive_n":len(raw[g]),"complete_n":len(co[g]),
               "n_under_30_days":sum(t<30/365.25 for t,_ in co[g].values()),
               "events_under_30_days":sum(e for t,e in co[g].values() if t<30/365.25),
               "printed_AUC_1_3_5_years":printed[g],"printed_risk_time_years":ts,"printed_low_risk":lo,
               "printed_high_risk":hi,"reanalysis":table}
    for g in (10927,19750):
        cfg=chen[g]; z=cfg["reanalysis"][A]["all_readable_OS_or_EFS"]
        assert all(round(v,3)==p for v,p in zip(z["AUC_1_3_5_years"],printed[g]))
        assert z["high_risk_table"]==cfg["printed_high_risk"] and z["low_risk_table"]==cfg["printed_low_risk"],g
    age_22=[number(raw[19750][i].get("age in years")) for i in co[19750]]
    chen[19750]["supplement_S1_age_65"]={
       "printed_LE_and_GT_65":[5,17],"archive_LE_and_GT_65":[sum(a<=65 for a in age_22),sum(a>65 for a in age_22)]}
    stages=Counter(raw[19750][i].get("stage") for i in co[19750])
    chen[19750]["supplement_S1_staging"]={
       "printed_I_II_and_III_IV":[8,14],"archive_literal_I_II_and_III_IV":[stages["1"]+stages["2"],stages["3"]+stages["4"]],
       "source_stage_recurrence":stages["Recurrence"]}
    def tagged(g):
        return {re.search(r"Adrenocortical Carcinoma (\d+)",raw[g][i]["title"]).group(1):te for i,te in co[g].items()}
    old,new=tagged(10927),tagged(33371)
    c=old.keys()&new.keys()
    asym=sum(old[x]!=new[x] for x in c)
    rows={}
    rate_lo=0.
    rate_hi=float("inf")
    for g,pair in FIG_RISK.items():
        p=[a+b for a,b in zip(*pair)]
        tt=[t for t,_ in co[g].values()]
        obs=ris(tt,range(11))
        strict=ris(tt,range(11),strict=True)
        rounded=ris([round(t*12)/12 for t in tt],range(11),strict=True)
        converted=ris([t*365.25/30.5 for t in tt], [12*i for i in range(11)])
        ordered=sorted(tt)
        for year,risk in enumerate(p[1:],1):
            boundary=len(ordered)-risk
            if risk:rate_lo=max(rate_lo,12*year/ordered[boundary])
            if boundary and ordered[boundary-1]>0:rate_hi=min(rate_hi,12*year/ordered[boundary-1])
        rows[g]={"printed_risk_each_group":pair,"printed_total_at_risk":p,"at_risk_by_GEO_endpoints_GTE":obs,
         "at_risk_by_GEO_endpoints_GT_after_baseline":strict,
         "at_risk_by_GEO_endpoints_round_months_then_GT_after_baseline":rounded,
         "at_risk_years_times_365_25_divided_by_30_5_months":converted,
         "matches_365_25_over_30_5":sum(x==y for x,y in zip(p,converted)),
         "matches_GTE":sum(x==y for x,y in zip(p,obs)),
         "matches_GT_after_baseline":sum(x==y for x,y in zip(p,strict)),
         "matches_rounded_months_GT_after_baseline":sum(x==y for x,y in zip(p,rounded))}
    assert rows[10927]["matches_GTE"]==rows[33371]["matches_GTE"]==11
    assert all(v["matches_365_25_over_30_5"]==11 for v in rows.values())
    assert rate_lo <= 365.25/30.5 < rate_hi
    assert len(c)==23
    acl=Counter(raw[76021][i]["histology"] for i in co[76021])
    event_by_hist=Counter()
    for i,(_,e) in co[76021].items():event_by_hist[raw[76021][i]["histology"]]+=e
    # The published discussion distinguishes model survival and endpoint-classification roles.
    cx=ET.fromstring(files[C+".xml"]).find("body")
    s=" ".join(" ".join("".join(p.itertext()).split()) for p in cx.iter("p"))
    for phrase in ("less than 30 days","GSE19750 (n=22)","optimal cutoff"):
        assert phrase in s,phrase
    j=ET.fromstring(files[J+".xml"]).find("body")
    jbody=" ".join(" ".join("".join(p.itertext()).split()) for p in j.iter("p"))
    assert "GSE7062" in jbody and "four independent" in jbody
    fj=next(f for f in j.iter("fig") if f.get("id") in ("Fig2","fig2"))
    cap=" ".join("".join(fj.find("caption").itertext()).split())
    assert "GSE17674" in cap and "GSE70621" in cap
    return {"chen_original_pubmed":39100837,"chen_subcohorts":chen,
      "platform_gene_mapping":platform,
      "jin_figure2_public_cohort_checks":{
         "printed_risk_series_and_candidates":rows,
         "official_caption_or_results_crosschecks":{f"GSE{g}":series(files[f"GSE{g}.series"],g) for g in (7062,70621,17674,76021)},
         "source_shared_adult_followup_case_keys":len(c),"shared_followup_time_event_field_pairs_changed":asym,
         "shared_binary_event_flag_changed":sum(old[k][1]!=new[k][1] for k in c),
         "compatible_months_per_reported_year_interval_left_closed_right_open":[q(rate_lo),q(rate_hi)],
         "gse76021_full_histology":dict(acl),"gse76021_EFS_events":dict(event_by_hist)},
      "source_sha256":{k:sha256(v).hexdigest() for k,v in files.items()}}
if __name__=="__main__":
    print(json.dumps(main(),indent=2,ensure_ascii=False,sort_keys=True))
