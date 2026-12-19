#!/usr/bin/env python3
"""Source, panel and fold-bound audit for reused gastric-cancer serum profiles."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import math
import pathlib
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
from PIL import Image

csv.field_size_limit(sys.maxsize)
PARENT = 211692
OLD = (164174, 112264, 106817)
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series"
PLATFORM = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL21263&targ=self&form=text&view=full"
WJFIG = "https://f6publishing.blob.core.windows.net/13d8ab16-24c6-4555-8829-84c1d9aecdf9"
SUPP = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41416-025-02984-9/MediaObjects/41416_2025_2984_MOESM1_ESM.docx"
LUREPO = "https://raw.githubusercontent.com/ljc7878/ESGCmiRD/9738a2ceeec5b7ee8ca9e0f1c831c18b80894edb/Code_RandomForest.R"
PATEL = "https://raw.githubusercontent.com/naisarg14/cancer-miRNA/d45a78f1272ed3333f259e92573b6e878c618076/check_overlap.py"
SRC = {f"{n}.gz": f"{GEO}/GSE{n//1000}nnn/GSE{n}/matrix/GSE{n}_series_matrix.txt.gz" for n in (*OLD, PARENT)}
SRC.update({"211692-processed.gz":f"{GEO}/GSE211nnn/GSE211692/suppl/GSE211692_processed_data_matrix.txt.gz",
            "GPL21263.txt":PLATFORM,"wjgo-fig001.png":f"{WJFIG}/103679-g001.png",
            "wjgo-fig004.png":f"{WJFIG}/103679-g004.png","lu-supp.docx":SUPP,
            "lu-rf.R":LUREPO, "gastric-check_overlap.py":PATEL})
KEY=re.compile(r"\[([a-z]+[0-9]+)\]|^([a-z]+[0-9]+)(?:\s|$)|\s([a-z]+[0-9]+)$")
WJNUM={211692:(1418,5643),112264:(50,41),106817:(115,2759)}  # Fig. 1 and Table 2.
FILTER = {"early_gastric_parent_stages": ("0","1","2"), "same_code_profile_Pearson_at_least": .99}


def ff(x):
    return float(f"{x:.11g}")


def q3(x):
    return [] if len(x)==0 else [ff(z) for z in np.quantile(x,[0,.5,1])]


def digest(file):
    h=hashlib.sha256()
    with file.open("rb") as f:
        for b in iter(lambda:f.read(2**20),b""):
            h.update(b)
    return h.hexdigest()


def ensure(cache,fetch):
    cache.mkdir(parents=True,exist_ok=True)
    out={}
    for n,url in SRC.items():
        p=cache/n
        if not p.exists():
            if not fetch:
                raise FileNotFoundError(f"{p}; provide a cache or use --fetch")
            temp=p.with_suffix(p.suffix+".download")
            subprocess.run(["curl","-fLsS","--retry","2","--connect-timeout","15","--max-time","210",url,"-o",str(temp)],check=True)
            temp.replace(p)
        out[n]={"url":url,"bytes":p.stat().st_size,"sha256":digest(p)}
    return out


def read_header(path):
    h=collections.defaultdict(list)
    wanted={"!Sample_title","!Sample_geo_accession","!Sample_platform_id","!Sample_characteristics_ch1"}
    with gzip.open(path,"rt") as f:
        for l in f:
            if l.startswith("!series_matrix_table_begin"):break
            if l.split("\t",1)[0] in wanted:
                row=next(csv.reader([l],delimiter="\t"))
                h[row[0]].append(row[1:])
    ids=h["!Sample_geo_accession"][0]
    titles=h["!Sample_title"][0]
    assert len(ids)==len(set(ids))==len(titles)
    assert set(h["!Sample_platform_id"][0])=={"GPL21263"}
    key=[]
    m=[]
    for i,(gid,title) in enumerate(zip(ids,titles)):
        title=title.lower().strip()
        k=KEY.search(title)
        assert k is not None, "unexpected stripped title, inspect source before using"
        key.append(next(group for group in k.groups() if group is not None))
        item={"gsm":gid}
        for v in h["!Sample_characteristics_ch1"]:
            field=v[i].lower().strip()
            if ": " in field:
                u,w=field.split(": ",1)
                item[u]=w
        group=item.get("disease state",item.get("disease status",""))
        if not group:
            matched=re.match(r"(.+?)\s+[a-z]+[0-9]+$",title)
            group=(matched[1] if matched is not None else title)
        item["condition"]=group
        if group=="gastric cancer":
            item["class"]="gastric_cancer"
        elif "benign" in group or group=="negative prostate biopsy":
            item["class"]="benign"
        elif re.search("non.?cancer|no cancer",group):
            item["class"]="no_cancer"
        else:
            item["class"]="other"
        m.append(item)
    assert len(key)==len(set(key))
    return key,dict(zip(key,m))


def id_map(path):
    h=collections.defaultdict(set)
    with path.open("rt",errors="replace") as f:
        for l in f:
            a=l.rstrip("\r\n").split("\t")
            if len(a)!=3 or not re.fullmatch(r"MIMAT\d+",a[0]):
                continue
            for symbol in re.findall(r"hsa-[a-z0-9_-]+",a[2],re.I):
                h[symbol.lower()].add(a[0])
    return {s:next(iter(p)) for s,p in h.items() if len(p)==1}


def vals(text, n):
    arr=np.fromstring(text,sep="\t",dtype=np.float64)
    if len(arr)!=n:
        arr=np.asarray([math.nan if v in ("NA","NaN","null","") else float(v) for v in text.split("\t")])
    assert len(arr)==n
    return arr


def parent_matrix(path,lookup,expect,required,mm_path):
    out={}
    raw_n=0
    with gzip.open(path,"rt") as f:
        key=f.readline().strip().lower().split("\t")[1:]
        assert len(key)==len(set(key)) and set(key)==set(expect)
        keep=np.array([j for j,k in enumerate(key) if k in required])
        mm=np.memmap(mm_path,mode="w+",dtype="float64",shape=(2700,len(keep)))
        for l in f:
            l=l.rstrip()
            if not l: continue
            raw_n+=1
            sym,v=l.split("\t",1)
            if sym.lower() in lookup:
                k=lookup[sym.lower()]
                assert k not in out
                j=len(out)
                out[k]=j
                mm[j]=vals(v,len(key))[keep]
    mm.flush()
    return [key[j] for j in keep],out,raw_n,mm


def cov_corr(n,sx,sy,qx,qy,cross):
    x=qx-sx*sx/n; y=qy-sy*sy/n
    return np.clip((cross-sx*sy/n)/np.sqrt(x*y),-1.,1.)


def compare(n,path,P,A,porder,pmeta,odata):
    old_k,metadata=odata
    iold={k:j for j,k in enumerate(old_k)}
    iparent={k:j for j,k in enumerate(porder)}
    common=sorted(iold.keys()&iparent.keys())
    ix=np.array([iold[k] for k in common])
    iy=np.array([iparent[k] for k in common])
    assert list(pmeta)==porder
    group=collections.defaultdict(list)
    detailed=collections.Counter()
    for j,k in enumerate(common):
        aa,bb=metadata[k]["class"],pmeta[k]["class"]
        group[(aa,bb)].append(j)
        detailed[f"{metadata[k]['condition']} -> {pmeta[k]['condition']}"]+=1
    group={ab:np.asarray(i) for ab,i in group.items()}
    g0=group["gastric_cancer","gastric_cancer"]
    gp=[j for j,k in enumerate(porder) if pmeta[k]["class"]=="gastric_cancer"]
    gps={pos:j for j,pos in enumerate(gp)}
    gp0=np.array([gps[iy[j]] for j in g0])
    gp=np.asarray(gp)
    ag=np.empty((2700,len(g0)),np.float32)
    bg=np.empty((2700,len(gp)),np.float32)
    cyclic=np.arange(len(common))
    for g in group.values():
        cyclic[g]=np.roll(g,1)
    sx,sy,qx,qy,xy,wrong,err=(np.zeros(len(common)) for _ in range(7))
    row_n=0
    with gzip.open(path,"rt") as f:
        for l in f:
            if l.startswith("!series_matrix_table_begin"):break
        hdr=next(csv.reader(f,delimiter="\t"))
        assert hdr[0]=="ID_REF" and hdr[1:]==[metadata[v]["gsm"] for v in old_k]
        for l in f:
            if l.startswith("!series_matrix_table_end"):break
            k,v=l.rstrip().split("\t",1);k=k.strip('"')
            if k not in P:continue
            x=vals(v,len(old_k))[ix]
            yp=A[P[k]];y=yp[iy]
            assert np.isfinite(x).all() and np.isfinite(y).all()
            sx+=x;sy+=y;qx+=x*x;qy+=y*y;xy+=x*y;wrong+=x*y[cyclic]
            np.maximum(err,np.abs(x-y),out=err)
            ag[row_n]=x[g0];bg[row_n]=yp[gp]
            row_n+=1
    r=cov_corr(row_n,sx,sy,qx,qy,xy)
    w=cov_corr(row_n,sx,sy[cyclic],qx,qy[cyclic],wrong)
    def nc(Z):
        W=Z[:row_n].T
        W-=W.mean(axis=1)[:,None]
        W/=np.linalg.norm(W,axis=1)[:,None]
        return W
    gv=nc(bg);gu=nc(ag)
    margin=[]
    for i in range(0,len(gu),128):
        m=gu[i:i+128]@gv.T
        ii=np.arange(len(m));jj=gp0[i:i+len(m)]
        z=m[ii,jj].copy()
        m[ii,jj]=-np.inf
        margin.extend((z-m.max(axis=1)).tolist())
    artifacts={}
    for (aa,bb),j in sorted(group.items()):
        u=r[j];e=err[j]
        out={"n":len(j),"same_key_Pearson_min_median_max":q3(u),
             "same_key_r_ge_0_99":int(np.count_nonzero(u>=.99)),
             "same_key_r_ge_0_9999":int(np.count_nonzero(u>=.9999)),
             "rotated_wrong_key_Pearson_min_median_max":q3(w[j]) if len(j)>1 else [],
             "exact_numeric_vectors_on_all_aligned_probes":int(np.count_nonzero(e==0)),
             "whole_vectors_within_half_unit_of_old_3_decimal_rounding":int(np.count_nonzero(e<=.00050001)),
             "absolute_per_vector_max_error_min_median_max":q3(e)}
        if aa==bb=="gastric_cancer":
            out.update(matched_code_is_unique_parent_nearest_in_matched_phenotype=sum(v>1e-6 for v in margin),
                       correlation_margin_on_next_parent_vector_min_median_max=[round(x,6) for x in q3(margin)])
        for field in ("sex","age"):
            a=[(metadata[common[g]].get(field),pmeta[common[g]].get(field)) for g in j]
            missing=(None,"","na","n/a","uncertain","unknown","#value!")
            have=[(x,y) for x,y in a if x not in missing and y not in missing]
            out[f"agreeing_nonmissing_{field}"]=[sum(x==y for x,y in have),len(have)]
        artifacts[f"{aa}|{bb}"]=out
    ready={k for k,v in zip(common,r) if v>=FILTER["same_code_profile_Pearson_at_least"]}
    labels=collections.Counter(metadata[j]["class"] for j in metadata)
    assert len(set(k["gsm"] for k in metadata.values())&set(k["gsm"] for k in pmeta.values()))==0
    stages=collections.Counter(f"{metadata[k].get('stage','NA')} -> {pmeta[k].get('stage','NA')}" for k in ready
                               if metadata[k]["class"]==pmeta[k]["class"]=="gastric_cancer")
    return {"public_total":len(old_k),"public_coarse_phenotypes":dict(labels),
            "same_GSM_intersection":0,"same_title_source_code_intersection":len(common),
            "same_source_code_and_r_ge_.99":len(ready),"aligned_probes":row_n,
            "all_title_pair_codes_label_count":dict(detailed),"same_code_spectrum_by_old_new_class":artifacts,
            "gastric_stage_labels_through_matched_source_keys":dict(stages)}, ready


def lu_table(path):
    with zipfile.ZipFile(path) as z:
        root=ET.fromstring(z.read("word/document.xml"))
    table=root.findall(".//{*}tbl")[0]
    def text(cell):
        return "".join(t.text or "" for t in cell.findall(".//{*}t")).strip()
    data=[[text(c) for c in tr.findall("./{*}tc")] for tr in table.findall("./{*}tr")]
    assert data[0][1:3]==["GSE164174","GSE211692"] and data[2][0]=="ESGC" and data[4][0]=="Normal"
    return {data[0][i]:dict(early_GC=int(data[2][i]),control=int(data[4][i]),total=int(data[5][i])) for i in range(1,5)}


def strip_counts(o,p,ready,cases):
    masks = {"gastric_cancer": {k for k in o if o[k]["class"]=="gastric_cancer"},
             "no_cancer": {k for k in o if o[k]["class"]=="no_cancer"}}
    out={}
    for label, keys in masks.items():
        hit=keys & ready
        hit_train={k for k in hit if p[k]["class"]==label}
        assert len(keys)==cases[0 if label=="gastric_cancer" else 1]
        out[label]={"printed_source_total":len(keys),"same_code_and_spectrum_in_full_parent":len(hit),
                    "spectrum_matched_to_article_eligible_same_class_training":len(hit_train),
                    "remaining_overlapping_training_removed":len(keys)-len(hit_train)}
    return out


def wjfig(path):
    a=np.asarray(Image.open(path).convert("RGB"))
    assert a.shape[:2]==(1377,1386)
    im=a.astype(np.int16)
    pink=(im[:,:,0]>235)&(im[:,:,1]>130)&(im[:,:,1]<223)&(im[:,:,2]>153)&(im[:,:,2]<245)&(im[:,:,0]-im[:,:,1]>24)
    x0,x1,y0,y1=(161.5,637.5,755.,1230.)
    counts=[]
    for j in range(41):
        xx=round(x0+(x1-x0)*(j+.5)/41)
        u=np.flatnonzero(pink[int(y0):int(y1)+1,xx])
        assert len(u)
        counts.append(round((y1-int(u[0])-y0)/(y1-y0)*50))
    return {"panel":"Fig4C / Cohort 4 / GSE112264","recovered_false_positive_count_columns":len(counts),
            "image_integer_grid_equivalent_concordant_pairs":sum(counts),"pair_denominator":2050,
            "ROC_rank_AUC_from_image":ff(sum(counts)/2050),"printed_AUC":.995,
            "ROC_plotted_score_cutoffs_B_C_D":[.129,.518,.494],
            "fig4C_printed_operating_point_specificity_and_sensitivity":[1.,.940]}


def statement_code(lu,pat):
    lu=lu.read_text()
    pat=pat.read_text()
    return {"Lu_R_script_loads_separate_split_csv":bool(re.search(r'read\.csv\("164174_split\.csv"\)',lu)),
            "Lu_R_script_subsets_train_and_test":all(k in lu for k in ("split_data$Train","split_data$Test")),
            "Lu_R_script_random_seed_control_is_after_split_read":lu.find("set.seed(")>lu.find("164174_split.csv"),
            "Patel_public_helper_reads_GEO_accession_column":bool(re.search(r"['\"]GEO accession['\"]",pat)),
            "Patel_public_helper_uses_pairwise_accession_set_intersection":".intersection(dataset_accessions" in pat}


def main():
    arg=argparse.ArgumentParser()
    arg.add_argument("--cache",type=pathlib.Path,default=pathlib.Path("serum-parent-cache"))
    arg.add_argument("--fetch",action="store_true")
    opts=arg.parse_args()
    c=opts.cache
    sources=ensure(c,opts.fetch)
    meta={n:read_header(c/f"{n}.gz") for n in (*OLD,PARENT)}
    required=set().union(*(meta[n][1] for n in OLD))
    p=meta[PARENT][1]
    required|={k for k,v in p.items() if v["class"]=="gastric_cancer"}
    results={}; ok={}
    with tempfile.TemporaryDirectory(dir=c,prefix="aggregate-work-") as scratch:
        op,pp,raw_probe,mm=parent_matrix(c/"211692-processed.gz",id_map(c/"GPL21263.txt"),meta[PARENT][0],required,pathlib.Path(scratch)/"aligned.dat")
        subset={k:p[k] for k in op}
        for n in OLD:
            results[n],ok[n]=compare(n,c/f"{n}.gz",pp,mm,op,subset,meta[n])
        del mm
    zz=collections.Counter(xx["class"] for xx in p.values())
    pg={k for k,xx in p.items() if xx["class"]=="gastric_cancer"}
    pc={k for k,xx in p.items() if xx["class"]=="no_cancer"}
    early={k for k in pg if p[k].get("stage","") in FILTER["early_gastric_parent_stages"]}
    old=meta[164174][1]
    lg={k for k,xx in old.items() if xx["class"]=="gastric_cancer"}
    lc={k for k,xx in old.items() if xx["class"]=="no_cancer"}
    lu=lu_table(c/"lu-supp.docx")
    assert (len(early),len(pc))==(lu["GSE211692"]["early_GC"],lu["GSE211692"]["control"])
    assert (len(lg),len(lc))==(lu["GSE164174"]["early_GC"],lu["GSE164174"]["control"])
    ng=len(early & lg & ok[164174]); nc=len(pc & lc & ok[164174])
    N=len(lg)+len(lc)
    printed_test_n=math.ceil(.30*N)
    min_train=N-printed_test_n
    lu_result={"published_supplement_Table_S1":lu,"public_parent_stage_0_I_II_gastric_n":len(early),
               "whole_training_source_gastric_overlap_with_external_early_gastric":ng,
               "whole_training_source_NC_overlap_with_external_NC":nc,
               "external_early_gastric_n_after_source_exclusion":len(early)-ng,
               "external_NC_n_after_source_exclusion":len(pc)-nc,
               "if_70_30_on_full_published_source_train_n_floor":min_train,
               "whole_source_same_measure_lower_bound_overlapping_any_70pct_train_and_external":max(0,min_train+(ng+nc)-N),
               "whole_source_gastric_lower_bound_overlapping_any_70pct_train_and_external":max(0,min_train+ng-N),
               "external_five_feature_printed_AUC":{"GSE211692":.977,"TCGA_STAD":.815,"independent_collection":.811},
               "used_GSE211692_for_DE_feature_screen_and_later_validation":True}
    ma={f"GSE{n}":strip_counts(meta[n][1],p,ok[n],WJNUM[n]) for n in (112264,106817)}
    series_four=json.loads(json.dumps(ma))
    assert not (set(meta[112264][0])&set(meta[106817][0]))
    ma["combined_public_cohorts_as_reported"]={
        "published_GC_column_count":sum(v[0] for v in WJNUM.values()),
        "published_NC_column_count":sum(v[1] for v in WJNUM.values()),
        "unique_GC_after_training_match_exclusion":WJNUM[211692][0]+sum(x["gastric_cancer"]["remaining_overlapping_training_removed"] for x in series_four.values()),
        "remaining_no_cancer_after_training_match_exclusion":WJNUM[211692][1]+sum(x["no_cancer"]["remaining_overlapping_training_removed"] for x in series_four.values())}
    wj=wjfig(c/"wjgo-fig004.png")
    assert (len(pg),len(pc))==WJNUM[211692]
    # Patel Table 1 uses 15,323 GSE211692 rows, retaining NC and the 12 listed cancer groups.
    # The 100 older active cancers besides stomach carry CRC/oesophagus and are included here.
    pgroups={k for k,v in p.items() if v["class"]!="benign" and v["condition"]!="intraparenchymal brain tumors"}
    pmatched=pgroups&ok[164174]
    assert len(pgroups)==15323
    pu={"published_Table_1_parent_rows":15323,"published_Table_1_earlier_rows":2934,
        "earlier_rows_also_in_parent_table_cohort_by_source_code_and_r_ge_.99":len(pmatched),
        "of_which_gastric_cancer":len(pmatched&lg),"of_which_non_cancer":len(pmatched&lc),
        "of_which_other_cancers":len(pmatched-lg-lc),
        "earlier_NO_cancer_assigned_parent_benign":len({k for k in lc&ok[164174] if p[k]["class"]=="benign"}),
        "clinical_source_211692_stage_observed_counts_gastric":dict(collections.Counter(p[k].get("stage","NA") for k in pg))}
    out={"public_files":sources,"match_criteria":FILTER,"parent_profile_file_n_rows":raw_probe,
         "parent_exact_unique_platform_probe_mapping":len(pp),"parent_public_assays":len(p),
         "serum_ancestry":{f"GSE{n}":x for n,x in results.items()},"Ma_2025_WJGO_external_cohorts":ma,
         "Ma_2025_WJGO_Fig4C_image":wj,"Lu_2025_ESGCmiRD":lu_result,
         "Patel_2025_Serum_MiR_CanPred":pu,"public_code_checks":statement_code(c/"lu-rf.R",c/"gastric-check_overlap.py")}
    print(json.dumps(out,sort_keys=True,indent=2,allow_nan=False))

if __name__=="__main__":
    main()
