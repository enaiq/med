#!/usr/bin/env python3
"""Reproduce underived ACRG identities and decode the published survival vector objects."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import re
import time
import urllib.request
import zipfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import zip_longest

import fitz
import numpy as np
import xlrd

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/"
SUP = "https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC13237151.1/41598_2026_47456_MOESM1_ESM.zip"
NM = "https://static-content.springer.com/esm/art%3A10.1038%2Fnm.3850/MediaObjects/41591_2015_BFnm3850_MOESM31_ESM.xls"
GPL = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz"
H = {
    "GSE66229":"cff264857a79011a7a0509f27ad16dfb0226380ec4b346df3aa7bfc3fc2b10cd",
    "GSE62254":"dfd3622a445c0487596e182906e80fbeaf8930ab1ecca120137dba6207945145",
    "GSE66222":"fd3ddbe46e7f161130a24e757af527724915e3282daa653088d54b4e782c9830",
    "GSE84426":"191b734860dda0a0496fdf56e46166a904a0ffa4be4c66e221ebc09e9f9f0090",
    "GSE84433":"20bc16e5f7b51a0e485c4466d8c732f7fdbac45131e9f6097ce36188bec29b79",
    "GSE84437":"bcb5097075c9ebc11925fece9a1ce7c0d0c447e8551fad256337b2460aeb59e7",
    "paper_supp":"abc0f67f3d49d47379a8b6fd484beea7f06ae56ebccaa5f5fd9063e8a6b144fa",
    "acrg_original_os":"4c07ceb65f4701ed763a850575f7a4599fc91480b2c39caeed39e39a933b834b",
    "GPL570":"d7cd44352127b1e34f3a720ebea86093ef255a38f1612a85a2962b71bde8f394",
}
URL = {k:f"{GEO}{k[:-3]}nnn/{k}/matrix/{k}_series_matrix.txt.gz" for k in H if k.startswith("GSE")}
URL.update(paper_supp=SUP,acrg_original_os=NM,GPL570=GPL)
COEF = {"GRP":0.21581671009974, "CD36":0.194053058353721,
        "MUC15":0.163048172879568, "ELANE":0.134385812045779,
        "APOA1":0.0725231159848461, "ASCL2":-0.0607909887795409}
TARGET = {"GSE62254":.9172028,"GSE66229":.915334,"GSE84426":4.388249}


def sha(b):
    return hashlib.sha256(b).hexdigest()


def get(k):
    for n in range(3):
        try:
            q = urllib.request.Request(URL[k], headers={"User-Agent":"Mozilla/5.0"})
            with urllib.request.urlopen(q,timeout=60) as g:
                b = g.read()
            assert sha(b)==H[k], (k,sha(b))
            return b
        except (OSError,TimeoutError):
            if n==2:
                raise
            time.sleep(n+1)


def geo(b):
    it = csv.reader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(b)),encoding="utf8"),
                    delimiter="\t")
    meta, ch = {}, {}
    for row in it:
        if not row:
            continue
        k, *v = row
        if k in ("!Sample_geo_accession","!Sample_title","!Sample_supplementary_file"):
            meta[k[8:]] = v
        elif k=="!Sample_characteristics_ch1":
            for i, x in enumerate(v):
                if ':' in x:
                    a, z = x.split(':',1)
                    ch.setdefault(a.strip().lower(),{})[i] = z.strip()
        elif k=="ID_REF":
            assert v==meta["geo_accession"]
            break
    def rows():
        for row in it:
            if row and row[0]=="!series_matrix_table_end":
                break
            if row:
                assert len(row)==len(meta["geo_accession"])+1
                yield row
    return meta,ch,rows()


def parent_case(name,field="patient"):
    return {s:int(name[1][field][i]) for i,s in enumerate(name[0]["geo_accession"])
            if name[1].get(field,{}).get(i,"").isdigit()}


def paired(parent,children,keys):
    P,pc,pt = parent
    families = []
    mask = set()
    for k, name in zip(keys,children):
        m,c,t = name
        i = {s:j for j,s in enumerate(P["geo_accession"])}
        assert len(i)==len(P["geo_accession"])
        indices = [i[s]+1 for s in m["geo_accession"]]
        ids=set(m["geo_accession"])
        assert not mask & ids
        mask.update(ids)
        event = c.get("death",{})
        survival = c.get("duration overall survival",{})
        identical_fields = {
            "geo_samples":len(ids),"probes":0,"value_cells":0,"exact_value_cells":0,
            "complete_os_rows":sum(str(event.get(j)) in ("0","1") and str(survival.get(j,"")).isdigit()
                                   for j in range(len(ids))),
            "published_os_fields_exact_at_shared_gsm":sum(pc.get("death",{}).get(i[s])==event.get(j)
                and pc.get("duration overall survival",{}).get(i[s])==survival.get(j)
                for j,s in enumerate(m["geo_accession"])) if event else None,
        }
        families.append((k,indices,iter(t),next(t,None),identical_fields))
    stats={}
    chosen={}
    for row in pt:
        for j,(k,idx,it,n,d) in enumerate(families):
            if n is not None and row[0]==n[0]:
                d["probes"]+=1
                d["value_cells"]+=len(idx)
                d["exact_value_cells"]+=sum(row[p]==v for p,v in zip(idx,n[1:]))
                families[j]=(k,idx,it,next(it,None),d)
                if keys[0]=="GSE62254" and row[0] in PROBE_TO_SYMBOL:
                    chosen.setdefault(k,{})[row[0]]=(np.array(row[1:],dtype=float),
                                                     np.array(n[1:],dtype=float))
    for k,idx,it,n,d in families:
        assert n is None,(k,"unconsumed source feature")
        stats[k]=d
    return stats,chosen,mask


def annotate(b):
    mp={}
    for row in csv.reader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(b)),encoding="utf8"),
                          delimiter="\t"):
        if len(row)>2:
            match = [i.strip() for i in row[2].split("///") if i.strip() in COEF]
            if len(match)==1 and row[0].endswith("_at"):
                mp[row[0]]=match[0]
    return mp


def circles(p,n,tag):
    d=p.get_drawings()
    # Legend samples center at 66.24 points; plotted rank 1 starts above x=69.33.
    c=[]
    for v in d:
        q=v.get("fill")
        if v["type"]=="fs" and q and len(v["items"])==4 and q!=(1.,1.,1.):
            box=v["rect"]
            x=(box.x0+box.x1)/2
            y=(box.y0+box.y1)/2
            if x>69.4:
                c.append((x,y,int(q[0]>.6)))
    c.sort()
    assert len(c)==n,(n,len(c))
    assert len({round(x,2) for x,_,_ in c})==n
    tick_y=sorted({q["items"][0][1].y for q in d if q.get("color")==(0.,0.,0.)
                   and len(q["items"])==1 and q["items"][0][0]=="l"
                   and abs(q["items"][0][1].x-57.6)<.01 and abs(q["items"][0][2].x-50.4)<.01})
    ax_words=[x for x in p.get_text("words") if 20 < x[0] < 35 and re.fullmatch(r"\d+(?:\.\d+)?",x[4])]
    labs=[]
    for y in tick_y:
        q=min(ax_words,key=lambda x:abs((x[1]+x[3])/2-y))
        assert abs((q[1]+q[3])/2-y)<1
        labs.append(float(q[4]))
    slope,ic=np.polyfit(tick_y,labs,1)
    return [(float(slope*y+ic),g,round(y,2)) for _,y,g in c],{"tick_pairs":list(zip(tick_y,labs)),
                                                                "n":n,"slope":float(slope)}


def logs(rt,ev,hi):
    t=np.asarray(rt);e=np.asarray(ev,dtype=bool);hi=np.asarray(hi,dtype=bool)
    U=V=0.
    for q in np.unique(t[e]):
        risk=(t>=q)
        fail=(t==q)&e
        d,n,g=fail.sum(),risk.sum(),(risk&hi).sum()
        U+=(fail&hi).sum()-d*g/n
        if n>1:
            V+=d*(n-d)*g*(n-g)/(n*n*(n-1))
    c=U*U/V
    return {"chisq":float(c),"p":math.erfc(math.sqrt(c/2.))}


def cindex(t,e,s):
    t=np.asarray(t);e=np.asarray(e,dtype=bool);s=np.asarray(s)
    comp=e[:,None] & (t[:,None]<t)
    n=comp.sum()
    win=((s[:,None]>s)&comp).sum()
    ties=((s[:,None]==s)&comp).sum()
    return {"C":float((win+.5*ties)/n),"pairs":int(n),"concordant_pairs":int(win),"score_ties":int(ties)}


def pick_risk(z,k):
    meta={}
    allvec={}
    for tag in ("risk_score_plot","survival_status_plot","roc","KM"):
        n=next(q for q in z.namelist() if q.endswith(k+"_"+tag+".pdf"))
        b=z.read(n)
        doc=fitz.open(stream=b,filetype="pdf")
        p=doc[0]
        s=" ".join(p.get_text().split())
        meta[tag]={"zip_member":n,"sha256":sha(b)}
        if tag in ("risk_score_plot","survival_status_plot"):
            lst,ax=circles(p,76 if k=="GSE84426" else 300,tag)
            allvec[tag]=lst
            meta[tag]["axis"]=ax
        elif tag=="roc":
            meta[tag]["legends"]={int(i):float(x) for i,x in re.findall(r"AUC at (\d+) years? ([\d.]+)",s)}
        else:
            meta[tag]["p_label"]=re.search(r"p [<=] [\d.]+",s)[0]
            meta[tag]["risk_table_and_tail"]=s.rsplit(k,1)[-1].split("Time (Days)")[0].strip()
    return allvec,meta


def clinical_os(b):
    sh=xlrd.open_workbook(file_contents=b).sheet_by_name("ACRG")
    d={int(sh.cell_value(i,0)):(float(sh.cell_value(i,1)),1-int(sh.cell_value(i,2)))
       for i in range(1,sh.nrows)}
    assert len(d)==300 and set(e for _,e in d.values())=={0,1}
    return d


def match_times(status,clin,slope=1/12):
    by_event=defaultdict(list);pools=defaultdict(list)
    for r,(t,e,_) in enumerate(status,1):
        by_event[e].append((t,r))
    for k,(m,e) in clin.items():
        pools[e].append((slope*m,k))
    assert {k:len(v) for k,v in pools.items()}=={k:len(v) for k,v in by_event.items()}
    diffs=[]; matched={}; ambiguity=0
    for e in by_event:
        x,y=sorted(by_event[e]),sorted(pools[e])
        for (t,r),(m,k) in zip(x,y):
            diffs.append(abs(t-m))
            matched[r]=k
        ambiguity+=sum(v for v in Counter(m for m,k in y).values() if v>1)
    return matched,{"mean_residual_years":sum(diffs)/len(diffs),"max_residual_years":max(diffs),
                    "matches_within_0_001_year":sum(d<.001 for d in diffs),
                    "source_tied_time_event_patients":ambiguity}



def km_at(t,e,h):
    result=1.
    for u in np.unique(t[e & (t<=h)]):
        result*=1.-sum((t==u)&e)/sum(t>=u)
    return result


def cumulative_dynamic_km_auc(days,events,scores,h):
    t=np.asarray(days); e=np.asarray(events,dtype=bool); x=np.asarray(scores)
    st=km_at(t,e,h); ys=[1.]; xs=[1.]
    for cut in sorted(np.unique(x)):
        hi=x>cut; p=float(hi.mean())
        sth=km_at(t[hi],e[hi],h) if p else 0.
        ys.append(p*(1-sth)/(1-st)); xs.append(p*sth/st)
    return float(abs(sum((xs[i+1]-xs[i])*(ys[i+1]+ys[i])/2 for i in range(len(xs)-1))))


def run(csv_path=None,yonsei=False):
    series=["GSE66229","GSE62254","GSE66222","GSE84426"]
    if yonsei:
        series+=["GSE84437","GSE84433"]
    keys=series+["paper_supp","acrg_original_os","GPL570"]
    with ThreadPoolExecutor(len(keys)) as p:
        b=dict(zip(keys,p.map(get,keys)))

    global PROBE_TO_SYMBOL
    PROBE_TO_SYMBOL=annotate(b["GPL570"])
    mats={k:geo(b[k]) for k in series}
    ss,cp,covered=paired(mats["GSE66229"],[mats[k] for k in ("GSE62254","GSE66222")],
                         ["GSE62254","GSE66222"])
    cases={k:parent_case(mats[k]) for k in ("GSE66229","GSE62254","GSE66222")}
    assert set(mats["GSE66229"][0]["geo_accession"])==covered
    clin=clinical_os(b["acrg_original_os"])
    tumor=cases["GSE62254"]; id_t={p:g for g,p in tumor.items()}
    assert (set(id_t)==set(clin))
    assert sorted(tumor.values())==sorted(set(tumor.values()))

    Z=zipfile.ZipFile(io.BytesIO(b["paper_supp"]))
    labels=("GSE62254","GSE66229","GSE84426")
    raw={k:pick_risk(Z,k) for k in labels}
    stats={"original_ACRG":{"n":len(clin),"deaths":sum(e for _,e in clin.values()),
              "patient_keys_in_both_tumor_and_adjacent_normal":len(set(cases["GSE66222"].values()) & set(id_t))},
           "acrg_parent_child":ss,"m7G":{"source":SUP,"coefficients":COEF,
               "cutoffs_reported":TARGET,"cohort_nominal_rows":676,"unique_people_upper_bound":376,
               "cohorts":{}},}
    per={}
    for k in labels:
        v,info=raw[k]
        t0,sc=v["survival_status_plot"],v["risk_score_plot"]
        tm=[t for t,e,y in t0]; ev=[e for t,e,y in t0]
        scores=[x for x,g,y in sc]; grp=[g for x,g,y in sc]
        assert grp==sorted(grp)
        q={"pdf":info,"n":len(ev),"deaths":sum(ev),"high":sum(grp),"low":len(grp)-sum(grp),
           "last_low_score_from_vector":scores[grp.count(0)-1],
           "first_high_score_from_vector":scores[grp.count(0)],
           "logrank_from_rendered_vector":logs(tm,ev,grp),
           "harrell_c_from_rendered_vector":cindex(tm,ev,scores)}
        if k!="GSE84426":
            fit=[(f,match_times(t0,clin,f)) for f in [1/12,30/365,30/365.25]]
            best=min(fit,key=lambda a:a[1][1]["mean_residual_years"])
            chosen=best[1][0]
            q["year_factors_against_2015_OS_months"]={str(f):bb[1] for f,bb in fit}
            q["best_factor_prediction"]=best[0]
            exact_tm=[clin[chosen[i]][0] for i in range(1,len(t0)+1)]
            q["logrank_using_2015_source_times_and_figure_groups"]=logs(exact_tm,ev,grp)
            q["harrell_c_using_2015_source_times"]=cindex(exact_tm,ev,scores)
            per[k]=(chosen,t0,sc,grp)
        stats["m7G"]["cohorts"][k]=q

    a,d=per[labels[0]],per[labels[1]]
    # Use explicit rank keys because each event stratum built its dictionary separately.
    a_id={p:i for i,p in a[0].items()}
    d_id={p:i for i,p in d[0].items()}
    keyA=[(y,e) for _,e,y in a[1]]
    keyD=[(y,e) for _,e,y in d[1]]
    nA,nD=Counter(keyA),Counter(keyD)
    uni=[k for k in nA if nA[k]==nD[k]==1]
    ranksA={p:i for i,p in enumerate(keyA,1)}
    ranksD={p:i for i,p in enumerate(keyD,1)}
    gA=Counter(ky for ky,g in zip(keyA,a[3]) if g)
    gD=Counter(ky for ky,g in zip(keyD,d[3]) if g)
    same_rank=sum(x==y for x,y in zip(keyA,keyD))
    min_group_swaps=sum(abs(gA[p]-gD[p]) for p in nA.keys() | nD.keys())
    unique_reorder=sum(ranksA[p]!=ranksD[p] for p in uni)
    unique_moves=[(p,ranksA[p],ranksD[p]) for p in uni
                  if a[3][ranksA[p]-1]!=d[3][ranksD[p]-1]]
    stats["m7G"]["status_coordinates_crosscheck"]={
        "matched_timings_and_events_multiset":sum((nA&nD).values()),"matched_with_same_sort_rank":same_rank,
        "distinct_time_event_pairs_unique_in_both":len(uni),"rank_shift_among_unique":unique_reorder,
        "minimum_group_membership_changes":min_group_swaps,
        "group_membership_changes_uniquely_identified_by_time_event":len(unique_moves),
        "source_id_map_among_unique_crossers":
            [{"tumor_GSM":id_t[a[0][j]],"tumor_key":a[0][j],"rank_GSE62254":j,"rank_GSE66229":l,
              "two_panel_match_same_2015_ID":a[0][j]==d[0][l]} for _,j,l in unique_moves],
    }
    # Public-cohort effect on equally cohort-weighted reporting, a sensitivity rather than a published estimate.
    aucs={k:{int(i):v for i,v in raw[k][1]["roc"]["legends"].items()} for k in labels}
    stats["m7G"]["equal_cohort_weights_mean_auc_sensitivity"]={
        "nominal_three_panels":{y:sum(aucs[k][y] for k in labels)/3 for y in (1,3,5)},
        "two_distinct_cohorts_using_GSE62254":{y:(aucs[labels[0]][y]+aucs[labels[2]][y])/2 for y in (1,3,5)},
        "two_distinct_cohorts_using_GSE66229":{y:(aucs[labels[1]][y]+aucs[labels[2]][y])/2 for y in (1,3,5)},
    }

    sel=cp["GSE62254"]
    groups={g:[p for p in sel if PROBE_TO_SYMBOL[p]==g] for g in COEF}
    runrows={}
    direct_scores_by_variant={}
    for method in ["mean_probes","max_mean_per_tumor","max_mean_all_parent_samples"]:
        x=[]
        used={}
        for g,probes in groups.items():
            assert probes
            if method=="mean_probes":
                used[g]=probes
                xx=np.mean([sel[q][1] for q in probes],axis=0)
            else:
                j=0 if method=="max_mean_all_parent_samples" else 1
                pick=max(probes,key=lambda q:sel[q][j].mean())
                used[g]=[pick]
                xx=sel[pick][1]
            x.append(xx*COEF[g])
        score=np.sum(x,axis=0)
        scored={s:float(w) for s,w in zip(tumor,score)}
        direct_scores_by_variant[method]=scored
        q={}
        for k in labels[:2]:
            tab,v,ss,gg=per[k]
            exact_unique=[i for i,t0 in enumerate(v,1)
                          if (nA if k==labels[0] else nD)[(t0[2],t0[1])]==1]
            u=np.array([scored[id_t[tab[i]]] for i in exact_unique])
            v=np.array([ss[i-1][0] for i in exact_unique])
            q[k]={"pearson_unique_time_event":float(np.corrcoef(u,v)[0,1]),
                  "mean_absolute_score_difference":float(np.mean(abs(u-v))),
                  "max_absolute_score_difference":float(max(abs(u-v)))}
        runrows[method]={"probe_ids":used,"against_figure":q}
    stats["experimental_probe_aggregation_checks"]={"all_available_GPL570_probes":groups,"methods":runrows}

    days_by_gsm={g:round(clin[p][0]*30) for g,p in tumor.items()}
    event_by_gsm={g:clin[p][1] for g,p in tumor.items()}
    direct={}
    for k,method in [("GSE62254","max_mean_per_tumor"),("GSE66229","max_mean_all_parent_samples")]:
        scores=direct_scores_by_variant[method]
        ranking=sorted(scores,key=scores.get)
        groups={g:int(i>=180) for i,g in enumerate(ranking)}
        gs=[groups[g] for g in ranking]
        ze=[event_by_gsm[g] for g in ranking]
        zd=[days_by_gsm[g] for g in ranking]
        rx=[scores[g] for g in ranking]
        tab,stat,dig,vec_g=per[k]
        figure_sorted=[v for v,_,_ in dig]
        pub={"high":sum(gs),"threshold_last_low_at_rank_180":rx[179],
             "first_high_at_rank_181":rx[180],
             "published_cutoff":TARGET[k],
             "number_strictly_above_published_rounded_cutoff":sum(x>TARGET[k] for x in rx),
             "max_abs_sorted_score_vs_rendered_300":float(max(abs(np.array(rx)-figure_sorted))),
             "direct_logrank_p":logs(zd,ze,gs)["p"],
             "direct_harrell_c":cindex(zd,ze,rx),
             "direct_cumulative_dynamic_KM_AUC":{y:cumulative_dynamic_km_auc(zd,ze,rx,365*y) for y in (1,3,5)},
             "full_plot_event_order_matches":sum(e==u[1] for e,u in zip(ze,stat)),
             "full_plot_time_order_within_0_001_year":sum(abs(t/365.-u[0])<0.001 for t,u in zip(zd,stat)),
             "same_rank_from_source_time_matching_or_tied_time_event":sum(
                 (g==id_t[tab[i]] or clin[tumor[g]]==clin[tab[i]]) for i,g in enumerate(ranking,1))}
        direct[k]=(pub,groups,ranking)
    stats["m7G"]["direct_reconstructed_score"]= {k:v[0] for k,v in direct.items()}
    stats["m7G"]["direct_high_low_changed_GSMs"]=sorted(g for g in tumor if
        direct["GSE62254"][1][g]!=direct["GSE66229"][1][g])
    stats["m7G"]["ACRG_two_panel_probe_selection_difference"]={
        g:[runrows["max_mean_per_tumor"]["probe_ids"][g],runrows["max_mean_all_parent_samples"]["probe_ids"][g]]
        for g in COEF if runrows["max_mean_per_tumor"]["probe_ids"][g]!=
                         runrows["max_mean_all_parent_samples"]["probe_ids"][g]}
    if yonsei:
        p=mats["GSE84437"]
        vals,_unused,covered=paired(p,[mats[k] for k in ("GSE84426","GSE84433")],["GSE84426","GSE84433"])
        ids=set(p[0]["geo_accession"])
        ym,yf=p[:2]
        rest=[j for j,k in enumerate(ym["geo_accession"]) if k not in covered]
        assert covered <= ids
        stats["yonsei_parent_child"]={
            "parent_GEO_samples":len(ids),"two_legacy_children":vals,
            "remaining_third_series_samples":len(rest),
            "remaining_third_series_public_usable_OS":sum(
                yf.get("death",{}).get(j) in ("0","1") and str(yf.get("duration overall survival",{}).get(j,"")).isdigit()
                for j in rest),
            "retained_PFS_vs_OS_label_note":"Fields inspected are death and duration overall survival."
        }

    if csv_path:
        with open(csv_path,"w",encoding="utf-8",newline="") as ff:
            ow=csv.writer(ff,lineterminator="\n")
            ow.writerow(["GSM","public_ACRG_tumor_key","in_GSE62254","in_GSE66229","matched_normal_GSM",
                         "published_GSE62254_rank_if_unique_time_event","published_GSE66229_rank_if_unique_time_event",
                         "risk_group_GSE62254_if_unique_time_event","risk_group_GSE66229_if_unique_time_event"])
            ng={v:k for k,v in cases["GSE66222"].items()}
            for g,t in tumor.items():
                j,l=a_id[t],d_id[t]
                u=(keyA[j-1] in uni and keyD[l-1]==keyA[j-1])
                ow.writerow([g,t,1,1,ng.get(t,""),j if u else "",l if u else "",
                             a[3][j-1] if u else "",d[3][l-1] if u else ""])
    return stats


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--crosswalk")
    p.add_argument("--with-yonsei",action="store_true")
    q=p.parse_args()
    print(json.dumps(run(q.crosswalk,q.with_yonsei),ensure_ascii=False,indent=2))
