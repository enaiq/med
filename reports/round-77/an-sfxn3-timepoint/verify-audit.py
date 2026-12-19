#!/usr/bin/env python3
"""Aggregate declared labels and SFXN3 by released GEO timepoint."""
from argparse import ArgumentParser
from collections import Counter
from csv import reader
from gzip import open as gzopen
from hashlib import sha256
from pathlib import Path
from re import fullmatch, search
from shutil import copyfileobj
from statistics import mean
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen
import json
from openpyxl import load_workbook
from scipy.stats import mannwhitneyu, ttest_ind

ASSETS={
 "GSE40020.gz":("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE40nnn/GSE40020/matrix/GSE40020_series_matrix.txt.gz","5d7ce6377b5554f7190d3fd59af2aa600f6cf21f938710c3d835e35926aa8362"),
 "GSE210287.gz":("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE210nnn/GSE210287/matrix/GSE210287_series_matrix.txt.gz","8ac3f018997b66e2488ba9f53d4f547e2452d7c00562894b6451ec01af96ba94"),
 "GSE210287.xlsx":("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE210nnn/GSE210287/suppl/GSE210287_CPM_normalized_counts_18_0606.xlsx","8033d90b9610477d552cfb9da25cf27e9f593ee3e17536b6c5dafacba7aba495"),
}

def load_geo(p):
    out={}
    with gzopen(p,"rt") as f:
        for row in reader(f,delimiter="\t"):
            if not row: continue
            if row[0]=="!series_matrix_table_begin": break
            if row[0]=="!Sample_characteristics_ch1":
                key=row[1].split(": ",1)[0]
                assert all(x.startswith(key+": ") for x in row[1:])
                out[key]=[x.split(": ",1)[1] for x in row[1:]]
            if row[0]=="!Sample_title": out["title"]=row[1:]
    return out

def effect(rows):
    r=[x for e,x in rows if e=="R"]
    nr=[x for e,x in rows if e=="NR"]
    assert len(r)+len(nr)==len(rows) and min(len(r),len(nr))>=2
    st=ttest_ind(nr,r,equal_var=True)
    we=ttest_ind(nr,r,equal_var=False)
    mw=mannwhitneyu(nr,r,alternative="two-sided",method="exact")
    delta=mean(nr)-mean(r)
    return {"R":len(r),"NR":len(nr),"SFXN3_mean_R":mean(r),"SFXN3_mean_NR":mean(nr),
          "difference_NR_minus_R":delta,"Welch_P":float(we.pvalue),
          "Welch_95_CI_difference":[float(we.confidence_interval().low),float(we.confidence_interval().high)],
          "Student_P":float(st.pvalue),"Mann_Whitney_exact_P":float(mw.pvalue),
          "probability_NR_greater_than_R_plus_half_ties":float(mw.statistic/(len(r)*len(nr)))}

def audit(p, allow_fetch):
    for f,(url,h) in ASSETS.items():
        if not (p/f).exists():
            if not allow_fetch: raise FileNotFoundError(p/f)
            with urlopen(Request(url,headers={"User-Agent":"Mozilla/5.0"}),timeout=45) as response,(p/f).open("wb") as w:
                copyfileobj(response,w)
        assert sha256((p/f).read_bytes()).hexdigest()==h, f
    micro=load_geo(p/"GSE40020.gz")
    chem=Counter(micro["response to chemoradiation"])
    assert chem=={"Complete Response":12,"Post-treatment Failure":7}, set(chem)
    meta=load_geo(p/"GSE210287.gz")
    tags={}
    for title,t,e in zip(meta["title"],meta["timepoint"],meta["response"],strict=True):
        a,b,code=fullmatch(r"(Pre|Post), (R|NR) \[(S\d+)\]",title).groups()
        assert (a,b)==(t,e) and code not in tags
        tags[code]=(t,e)
    with (p/"GSE210287.xlsx").open("rb") as fh:
        workbook=load_workbook(fh,read_only=True,data_only=True)
        sheet=workbook["CPM"]
        sheet.reset_dimensions()
        vals=sheet.values
        header=next(vals)
        assert header[0] in ("Gene", None, ""), header[0]
        out={}
        for row in vals:
            if row[0]=="SFXN3":
                assert not out
                out={search(r"\bS\d+\b",str(h)).group():float(x)
                     for h,x in zip(header[1:],row[1:],strict=True) if h is not None}
        workbook.close()
    assert set(out)==set(tags)
    byphase={t:[(e,out[c]) for c,(phase,e) in tags.items() if phase==t] for t in ("Pre","Post")}
    all_rows=byphase["Pre"]+byphase["Post"]
    published_counts={"NR":100,"R":233}
    all_rna_counts=Counter(e for e,x in all_rows)
    all_geo_inclusion={"R":chem["Complete Response"]+all_rna_counts["R"],
                       "NR":chem["Post-treatment Failure"]+all_rna_counts["NR"]}
    baseline_geo_inclusion={"R":chem["Complete Response"]+sum(e=="R" for e,x in byphase["Pre"]),
                            "NR":chem["Post-treatment Failure"]+sum(e=="NR" for e,x in byphase["Pre"])}
    return {
        "source_sha256":{f:h for f,(u,h) in ASSETS.items()},
        "An_publication_Fig_2C":{"reported_counts":published_counts,"reported_P":.008},
        "GSE40020":chem,
        "GSE210287_published_trial_N_enrolled":21,
        "GSE210287_assays":len(all_rows),
        "GSE210287_minimum_rows_beyond_one_per_enrolled_person_if_all_assays_used":max(0,len(all_rows)-21),
        "GSE210287_by_timepoint":{"all_assays_unpaired":effect(all_rows),**{t:effect(x) for t,x in byphase.items()}},
        "pooled_counts_scenarios_not_last_cohort_identification":{
            "all_GEO_assays":all_geo_inclusion,
            "TCGA_remainder_if_all_GEO_assays":{e:published_counts[e]-v for e,v in all_geo_inclusion.items()},
            "baseline_only_GSE210287":baseline_geo_inclusion,
            "TCGA_remainder_if_baseline_only_GSE210287":{e:published_counts[e]-v for e,v in baseline_geo_inclusion.items()},
        },
    }

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--source-dir",type=Path)
    a=p.parse_args()
    with TemporaryDirectory() as tmp:
        print(json.dumps(audit(a.source_dir or Path(tmp),not a.source_dir),indent=2,sort_keys=True))

if __name__=="__main__": main()
