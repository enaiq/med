#!/usr/bin/env python3
"""Verify Parkinson's disease series provenance, source grouping and AUC.

GEO experiment keys and provider-local donor designations are joined only in
memory. Output is limited to group aggregates and DOI/published probe names.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
import gzip
import json
from pathlib import Path
import re
from statistics import mean, pstdev
from urllib.request import urlopen

A, B, C, D = "GSE20168","GSE20291","GSE20292","GSE20295"
INNER = ("GSE20163","GSE20164","GSE8397",A)
ALL = (*INNER,B,C,D,"GSE49036","GSE20141","GSE7621")
PROBES={"FGF13":"205110_s_at","IL17RB":"219255_x_at"}
FTP="https://ftp.ncbi.nlm.nih.gov/geo/"
URLS={
    f"{D}-matrix.gz":FTP+f"series/GSE20nnn/{D}/matrix/{D}_series_matrix.txt.gz",
    f"{C}-matrix.gz":FTP+f"series/GSE20nnn/{C}/matrix/{C}_series_matrix.txt.gz",
    "GPL96.annot.gz":FTP+"platforms/GPLnnn/GPL96/annot/GPL96.annot.gz",
}
for g in ALL:
    URLS[g+".soft"]=f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}&targ=all&form=text&view=brief"

def get(item):
    name,url,cache,offline=item
    f=cache/name
    if not f.is_file():
        if offline:raise RuntimeError("Required public source missing in cache.")
        with urlopen(url,timeout=90) as r, f.open("wb") as w:
            for block in iter(lambda:r.read(1<<20),b""): w.write(block)
    return f

def soft(f):
    out={};r=None
    for l in f.read_text().splitlines():
        key,sep,x=l.partition(" = ")
        if not sep:continue
        if key=="^SAMPLE":
            r={};out[x]=r
        elif r is not None:
            if key=="!Sample_characteristics_ch1":
                sub, _, v=x.partition(": ");r[sub]=v
            elif key in ("!Sample_title","!Sample_source_name_ch1","!Sample_platform_id"):
                r[key.removeprefix("!Sample_")]=x
    return out

def project_samples(s):
    # The provider gives each member of this SuperSeries a title
    # with one shared case designation, one region and one diagnostic class.
    # Cross-project case labels are never joined.
    out={}
    for k,v in s.items():
        donor,region,cb=v["title"].split()
        assert cb[0] in "PC"
        assert region in ("BA9","PT","SN")
        diagnosis = v["disease state"].casefold()
        out[k]={"donor":donor,"region":region,"pd":cb[0]=="P",
                "gender":v["gender"],"disease_state":diagnosis,
                "age":v["age"]}
    return out

def source_label_counts(s):
    return dict(Counter(v["source_name_ch1"] for v in s.values()))

def cls(rows):
    n=sum(z["pd"] for z in rows)
    return {"pd":n,"control":len(rows)-n,"n":len(rows)}

def count_by_key(groups,r):
    return cls([r[x] for x in groups])

def donor_count(groups,r):
    vals={}
    for k in groups:
        a=r[k]
        if a["donor"] in vals:
            assert vals[a["donor"]]["pd"]==a["pd"]
        vals[a["donor"]]=a
    return cls(list(vals.values()))

def annotation(f):
    check=defaultdict(list)
    with gzip.open(f,"rt") as g:
        for l in g:
            s=l.split("\t")
            if len(s)>2 and s[2] in PROBES:
                check[s[2]].append(s[0])
    assert all(check[k]==[p] for k,p in PROBES.items())
    return dict(PROBES)

def matrix_head(f):
    r=gzip.open(f,"rt")
    for l in r:
        if l.startswith("!series_matrix_table_begin"):break
    return r,[v.strip('"') for v in next(r).rstrip().split("\t")[1:]]

def matrix_to_scores(c, d):
    """Check duplicate matrix cells independently from the GEO identifier join."""
    fs,C_ids=matrix_head(c)
    ft,D_ids=matrix_head(d)
    idx={k:i+1 for i,k in enumerate(D_ids)}
    loc=[idx[k] for k in C_ids]
    score={}
    n=0; cells_unequal=0; cells_nonfinite=0; each=Counter()
    with fs,ft:
        for l,r in zip(fs,ft,strict=True):
            if l.startswith("!series_matrix_table_end"):
                assert r.startswith("!series_matrix_table_end");break
            la=l.rstrip().split("\t")
            ra=r.rstrip().split("\t")
            p=la[0].strip('"')
            assert p==ra[0].strip('"') and len(la)==len(C_ids)+1 and len(ra)==len(D_ids)+1
            n+=1
            for i,j in enumerate(loc):
                if la[i+1]==ra[j]:
                    continue
                try:
                    equal=Decimal(la[i+1])==Decimal(ra[j])
                except Exception:
                    equal=False
                if not equal:
                    cells_unequal += 1
                    each[C_ids[i]]+=1
                if not la[i+1] or not ra[j]:cells_nonfinite+=1
            if p in PROBES.values():
                score[p] = {k:float(v) for k,v in zip(D_ids,ra[1:])}
    return score,{"mother_matrix_columns":len(D_ids),"child_matrix_columns":len(C_ids),
                  "probes":n,"paired_cells":n*len(C_ids),"unequal_cells":cells_unequal,
                  "columns_with_any_difference":len(each),"unparsed_mismatched_empty_cells":cells_nonfinite}

def auc(scores, y):
    pp=[s for s,t in zip(scores,y) if t]
    neg=[s for s,t in zip(scores,y) if not t]
    if not pp or not neg: return {"auc":None,"U":None,"class_pairs":0}
    n=len(pp)*len(neg)
    u=sum(1 if a>b else .5 if a==b else 0 for a in pp for b in neg)
    return {"auc":round(u/n,9),"U":u,"class_pairs":n}

def score_groups(scen,info,score,donor):
    if donor:
        by=defaultdict(list)
        for k in scen:by[info[k]["donor"]].append(k)
        y=[info[q[0]]["pd"] for q in by.values()]
        return {gene:auc([mean(s[k] for k in q) for q in by.values()],y) for gene,s in score.items()}
    return {gene:auc([s[k] for k in scen],[info[k]["pd"] for k in scen]) for gene,s in score.items()}

def gse8397_details(raw):
    sn={k:v for k,v in raw.items() if v["platform_id"]=="GPL96" and "substantia nigra" in v["title"].casefold()}
    dx={}
    people=defaultdict(list)
    for k,v in sn.items():
        t=v["title"].casefold()
        x=("PD" if "parkinson's disease case" in t else "explicit_disease_control" if "disease-control case" in t else "other_control")
        donor=re.search(r"case\s+([^ ]+)",t).group(1)
        people[(x,donor)].append(k)
        dx[k]=x
    return {"raw_all_platforms":len(raw),"GPL96_all_regions":sum(v["platform_id"]=="GPL96" for v in raw.values()),
            "GPL96_substantia_nigra_rows":len(sn),"row_class_in_SN":dict(Counter(dx.values())),
            "groups_by_within_project_case_code":dict(Counter(k[0] for k in people)),
            "number_of_repeat_case_groups":sum(len(r)>1 for r in people.values())}

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--cache",type=Path,required=True);p.add_argument("--offline",action="store_true")
    arg=p.parse_args();arg.cache.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as e:
        list(e.map(get,[(k,v,arg.cache,arg.offline) for k,v in URLS.items()]))
    ds={k:soft(arg.cache/(k+".soft")) for k in ALL}
    assert [len(ds[k]) for k in INNER]==[17,11,94,29]
    ch,pt,sn,mo=(ds[k] for k in (A,B,C,D))
    a,b,c,d=(project_samples(x) for x in (ch,pt,sn,mo))
    assert (len(a),len(b),len(c),len(d))==(29,35,29,93)
    assert not(set(a)&set(b) or set(a)&set(c) or set(b)&set(c))
    assert set(a)|set(b)|set(c)==set(d)
    agree=defaultdict(list)
    for z in d.values():agree[z["donor"]].append(z)
    assert all(len({v["pd"] for v in x})==1 for x in agree.values())
    table_classes={}
    for region in ("BA9","PT","SN"):
        table_classes[region]=cls([v for v in d.values() if v["region"]==region])
    printed=json.loads(Path(__file__).with_name("printed-values.json").read_text())
    g8397=gse8397_details(ds["GSE8397"])
    inner_pd=sum("PD" in v["source_name_ch1"] for g in INNER[:2] for v in ds[g].values())+g8397["row_class_in_SN"]["PD"]+cls(list(a.values()))["pd"]
    inner_count=len(ds[INNER[0]])+len(ds[INNER[1]])+g8397["GPL96_substantia_nigra_rows"]+len(a)
    assert [inner_pd,inner_count-inner_pd]==printed["li_chinese_journal_2026"]["internal_groups_PD_control"]
    internal_donors={v["donor"] for v in a.values()}
    full=list(d)+list(c)
    same_donor_extra=[k for k in d if k not in a and d[k]["donor"] in internal_donors]
    scenarios={
        "as_reported_concat_mother_and_repeated_SN_subseries":full,
        "collapse_duplicate_GSM_only":list(d),
        "also_remove_exact_training_GSM":sorted(set(d)-set(a)),
        "also_remove_all_donors_shared_with_GSE20168":[k for k,v in d.items() if v["donor"] not in internal_donors],
        "donor_disjoint_and_SN_only":[k for k,v in c.items() if v["donor"] not in internal_donors],
    }
    val,exact=matrix_to_scores(arg.cache/f"{C}-matrix.gz",arg.cache/f"{D}-matrix.gz")
    gene_score={"FGF13_fixed_lower_PD":{k:-x for k,x in val[PROBES["FGF13"]].items()},
                "IL17RB_fixed_higher_PD":val[PROBES["IL17RB"]]}
    # Deliberately fixed equal signed Z weights; reference moments are computed
    # on the 93 distinct mother archive matrices, no case labels are used.
    u=list(gene_score.values())
    mu=[mean(s.values()) for s in u];sd=[pstdev(s.values()) for s in u]
    gene_score["equal_signed_Z_sensitivity_not_published_nomogram"]={
        k:sum((r[k]-m)/s for r,m,s in zip(u,mu,sd)) for k in d}
    summary={}
    for m,group in scenarios.items():
        summary[m]={"records":count_by_key(group,d),"different_GSM":len(set(group)),
                    "provider_donor_groups":donor_count(group,d),
                    "public_matrix_scores_AUC":score_groups(group,d,gene_score,False),
                    "mean_of_distinct_region_scores_per_donor_AUC":
                        score_groups(sorted(set(group)),d,gene_score,True)}
    result={
        "published":printed,
        "parent_and_child":{
            "series_counts":{k:cls(list(v.values())) for k,v in zip((A,B,C,D),(a,b,c,d))},
            "source_group_by_region":table_classes,
            "study_class_field_direction_agree":
                sum((z["disease_state"].replace("\u0027","")=="parkinsons disease")==z["pd"] for z in d.values()),
            "all_three_children_disjoint_union_equals_mother":True,
            "mother_donors_with_multiple_regions":sum(len(x)>1 for x in agree.values()),
            "all_same_case_fields_agree_on_diagnosis_and_gender":
                sum(len({(n["pd"],n["gender"]) for n in z})==1 for z in agree.values()),
            "all_same_case_fields_agree_on_age":
                sum(len({n["age"] for n in z})==1 for z in agree.values()),
            "exact_same_GSM_as_internal":len(a),
            "distinct_additional_tissues_from_those_internal_donors":count_by_key(same_donor_extra,d),
            "matrix_duplicate_direct":exact,
        },
        "four_internal_series":{
            "candidate_predicted_PD_control":[inner_pd,inner_count-inner_pd],
            "GSE20163_source_label_counts":source_label_counts(ds["GSE20163"]),
            "GSE20163_platform_counts":dict(Counter(v["platform_id"] for v in ds["GSE20163"].values())),
            "GSE20164_source_label_counts":source_label_counts(ds["GSE20164"]),
            "GSE8397_GPL96":g8397,"GSE20168_PD_control":cls(list(a.values())),
        },
        "GSE49036_original_disease_states":dict(Counter(v["disease state"] for v in ds["GSE49036"].values())),
        "GSE20141_original_disease_states":dict(Counter(v["disease state"] for v in ds["GSE20141"].values())),
        "GSE7621_original_counts":dict(Counter("PD" if " PD " in v["title"] else "control" for v in ds["GSE7621"].values())),
        "R92_external_scenarios":summary,
        "probes":annotation(arg.cache/"GPL96.annot.gz"),
    }
    print(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False))

if __name__=="__main__":main()
