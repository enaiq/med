#!/usr/bin/env python3
"""Match aggregate risk and event lines from Fig 5C to public GSE44001 DFS."""
import argparse,csv,gzip,hashlib,json,math
from collections import Counter
from pathlib import Path
from statistics import mean,stdev
from urllib.request import Request,urlopen

SOURCES={
 "GSE44001.gz":("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE44nnn/GSE44001/matrix/GSE44001_series_matrix.txt.gz",
                "73c48eb6a39f6584eabd762f1d011279a1ac3b0e76fd79c65de310b9adb0ac0c",48_000_000),
 "ren-fig5.jpg":("https://html.rhhz.net/ZGYKDXXB/html/2024/5/PIC/zgykdxxb-53-5-385-5.jpg",
                "a4769c3f3d9d4695d37fe9c67a842e5e67a473f7f49842029ca082b66307a946",300_000),
 "ren-fig6.jpg":("https://html.rhhz.net/ZGYKDXXB/html/2024/5/PIC/zgykdxxb-53-5-385-6.jpg",
                "dae202df06cb2d0f1474312f0624b8982f923f3e18a7a27732602c76a23a2240",300_000)}
FIG5C={
 "risk_high":[66,64,57,53,50,48,43,40,34,31,29,23,19,12,10,10,8,7,4,1,1],
 "risk_low":[234,228,224,215,210,197,185,166,142,127,113,95,82,67,54,41,32,25,12,5,2],
 "events_high":[0,0,5,8,9,10,11,12,14,14,15,17,17,17,17,17,17,17,18,18,18],
 "events_low":[0,1,3,8,9,11,12,13,15,15,16,19,19,20,20,20,20,20,20,20,20]}
FIG6C={"Prior malignancy":".524","Stage T":".523","Figo stage":".529","Risk score":".707"}
HR={"GTPBP2":1.029668,"HELLS":.891381,"HLF":.721200,"ROR1":1.744559,"SBDS":1.009061}
# GPL14951 publisher's public platform table: Symbol and ID columns.
PROBES={"GTPBP2":["ILMN_1694475"],"HELLS":["ILMN_2202423","ILMN_1783610"],
        "HLF":["ILMN_1722829"],"ROR1":["ILMN_1655904"],"SBDS":["ILMN_1679045"]}

def get(where,name):
    url,digest,cap=SOURCES[name]
    if where:
        b=(where/name).read_bytes()
    else:
        with urlopen(Request(url,headers={"User-Agent":"Mozilla/5.0"}),timeout=25) as f:
            b=f.read(cap+1)
    assert len(b)<=cap and hashlib.sha256(b).hexdigest()==digest,name
    return b

def read_matrix(source):
    meta,rows={},{}
    wanted={x for xs in PROBES.values() for x in xs}
    for line in gzip.decompress(source).decode("utf-8").splitlines():
        if line.startswith("!Sample_characteristics_ch1"):
            _,*values=next(csv.reader([line],delimiter="\t"))
            k=values[0].split(":",1)[0].lower()
            assert k not in meta and all(x.split(":",1)[0].lower()==k for x in values)
            vals=[x.split(":",1)[1].strip() for x in values]
            meta[k]=vals
        elif line.startswith('"ILMN_'):
            k,_,rest=line.partition("\t")
            k=k.strip('"')
            if k in wanted:
                rows[k]=list(map(float,rest.split("\t")))
    return meta,rows

def km_reverse(t,e):
    survival=1.0; at=len(t);left={}
    groups=Counter(zip(t,e))
    for x in sorted(set(t)):
        left[x]=survival
        d=groups[x,0]; q=groups[x,1]
        survival*=1-d/at
        at-=d+q
    return left

def logrank(t,e,high):
    observed=expected=var=0.0
    for x in sorted({a for i,a in enumerate(t) if e[i]}):
        r=sum(y>=x for y in t); rh=sum(t[i]>=x for i in high)
        d=sum(y==x and z for y,z in zip(t,e)); dh=sum(t[i]==x and e[i] for i in high)
        observed+=dh; expected+=d*rh/r
        if r>1:var+=rh*(r-rh)*d*(r-d)/(r*r*(r-1))
    return math.erfc(abs(observed-expected)/math.sqrt(2*var))

def survival_roc_km(t,e,s,tau):
    """KM option of Heagerty et al cumulative/dynamic time-specific ROC."""
    tt=sorted({a for a,b in zip(t,e) if b and a<=tau})
    def surv(indices):
        out=1.
        for u in tt:
            d=sum(t[i]==u and e[i] for i in indices)
            if d:
                r=sum(t[i]>=u for i in indices)
                out*=1-d/r
        return out
    subjects=list(range(len(t)))
    pool=surv(subjects)
    points=[(1.,1.)]
    for x in sorted(set(s)):
        sub=[i for i,v in enumerate(s) if v>x]
        q=len(sub)/len(t)
        ss=surv(sub)
        points.append((ss*q/pool,(1-ss)*q/(1-pool)))
    return sum((x0-x1)*(y0+y1)/2 for (x0,y0),(x1,y1) in zip(points,points[1:]))

def roc(labels,t,e,weights,s):
    out={}
    for tau in labels:
        aa=[i for i,x in enumerate(t) if x<=tau and e[i]]
        bb=[i for i,x in enumerate(t) if x>tau]
        per_case=[sum((s[i]>s[j])+0.5*(s[i]==s[j]) for j in bb)/len(bb) for i in aa]
        w=[1/weights[t[i]] for i in aa]
        out[str(tau)]={"events":len(aa),"still_at_risk_after":len(bb),
                       "cumulative_dynamic_IPCW":round(sum(a*b for a,b in zip(w,per_case))/sum(w),8),
                       "uncensored_comparable_AUC":round(mean(per_case),8),
                       "survivalROC_KM":round(survival_roc_km(t,e,s,tau),8)}
    return out

def score_sensitivity(t,e,rows,month_grid):
    before=km_reverse(t,e)
    out={}
    for mode,hells in (("mean_probes",PROBES["HELLS"]),("probe_2202423",PROBES["HELLS"][:1]),
                       ("probe_1783610",PROBES["HELLS"][1:]),("cohort_gene_zscore_sensitivity",PROBES["HELLS"])):
        used={**PROBES,"HELLS":hells}
        genes={g:list(map(mean,zip(*(rows[p] for p in gg)))) for g,gg in used.items()}
        if mode=="cohort_gene_zscore_sensitivity":
            for g,y in genes.items():
                mu,sd=mean(y),stdev(y)
                genes[g]=[(v-mu)/sd for v in y]
        s=[sum(math.log(HR[g])*genes[g][i] for g in genes) for i in range(len(t))]
        h=set(sorted(range(len(t)),key=lambda i:(-s[i],i))[:FIG5C["risk_high"][0]])
        r=[sum(t[i]>=tau for i in h) for tau in month_grid]
        d=[sum(t[i]<=tau and e[i] for i in h) for tau in month_grid]
        out[mode]={"auc_by_month_DFS":roc([12,24,36],t,e,before,s),
                   "top66_high_events_any_time":sum(e[i] for i in h),
                   "top66_logrank_DFS":round(logrank(t,e,h),10),
                   "top66_n_months_matching_published_high_risk_row":sum(x==y for x,y in zip(r,FIG5C["risk_high"])),
                   "top66_n_months_matching_published_high_event_row":sum(x==y for x,y in zip(d,FIG5C["events_high"]))}
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir",type=Path)
    path=p.parse_args().source_dir
    b={k:get(path,k) for k in SOURCES}
    meta,rows=read_matrix(b["GSE44001.gz"])
    t=[float(x) for x in meta["disease_free_survival_(dfs)_(months)"]]
    e=[int(x) for x in meta["status_of_dfs"]]
    assert len(t)==len(e)==300 and sum(e)==38
    grid=list(range(0,101,5))
    risk=[sum(x>=tau for x in t) for tau in grid]
    events=[sum(z and x<=tau for x,z in zip(t,e)) for tau in grid]
    published_risk=list(map(sum,zip(FIG5C["risk_high"],FIG5C["risk_low"])))
    published_events=list(map(sum,zip(FIG5C["events_high"],FIG5C["events_low"])))
    assert published_risk==risk and published_events==events
    print(json.dumps({
        "source_sha256":{k:hashlib.sha256(v).hexdigest() for k,v in b.items()},
        "public_source_metadata_keys":sorted(meta),"n":len(t),"events":sum(e),
        "stage_counts":dict(Counter(meta["stage"])),"months":grid,
        "fig_5C_axis":"PFS/month","fig_5C_transcribed":FIG5C,
        "fig_5C_summed_risk_equals_GEO_DFS":risk,
        "fig_5C_summed_events_equals_GEO_DFS":events,
        "fig_5C_total_columnwise_matches":len(grid)*2,
        "fig_5D_printed_auc":[.64,.64,.60],"fig_6C_label_value":FIG6C,
        "audit_only_DFS_score_sensitivity_fixed_logHR":score_sensitivity(t,e,rows,grid),
        "fixed_audit_score_probe_mapping":PROBES,"fixed_audit_score_multivariable_HR":HR
    },indent=2,sort_keys=True))

if __name__=="__main__":
    main()
