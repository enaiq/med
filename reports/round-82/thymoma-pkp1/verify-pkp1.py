#!/usr/bin/env python3
from argparse import ArgumentParser
from collections import Counter
import csv
from hashlib import sha256
from io import BytesIO
from itertools import combinations
import json
from math import comb
from pathlib import Path
import re
from statistics import mean, median
from urllib.request import urlopen
import xml.etree.ElementTree as ET
from zipfile import ZipFile

from openpyxl import load_workbook

C="3fff1112a4a599dbb072d396d939132ddbebb57a"
GIT=f"https://raw.githubusercontent.com/we8879/Thymoma-Multi-Omics-Biomarker-Discovery/{C}"
PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC13701948.1"
GEO="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
SOURCES={
    "PKP.xml":PMC+"/PMC13701948.1.xml",
    "PKP-supp.zip":PMC+"/biomedicines-14-02151-s001.zip",
    "GSE79978.txt":GEO+"?acc=GSE79978&form=text&view=full&targ=all",
    "GSE177522.txt":GEO+"?acc=GSE177522&form=text&view=full&targ=all",
    "GSE158997-brief.txt":GEO+"?acc=GSE158997&form=text&view=brief&targ=all",
    "GSE177522-runs.csv":"https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRP323826",
    **{"public/"+s:GIT+"/"+s for s in [
        "README.md","R/05_ML_Algorithm_Wrappers.R","R/06_Machine_Learning_Analysis.R",
        "data/Training_class.txt","data/Testing_class.txt","data/TCGA_expression.csv",
        "data/GSE79978counts.csv","data/GSE177522counts.csv","results/AUC_mat.xlsx"]},
}
GENES={"IRF6","TRIP6","PKP1","CDH1","PBX1","KRT1"}
BARCODE=re.compile(r"TCGA[.-]([A-Z0-9]{2})[.-]([A-Z0-9]{4})[.-](\d{2})", re.I)

def source_files(a):
    p={k:a.inputs/k for k in SOURCES}
    for k,path in p.items():
        if not path.exists():
            if a.offline: raise FileNotFoundError(path)
            path.parent.mkdir(parents=True,exist_ok=True)
            with urlopen(SOURCES[k],timeout=80) as fh: content=fh.read()
            assert content
            path.write_bytes(content)
    return p

def geo(f):
    out={}; row=None
    for l in f.read_text().splitlines():
        if l.startswith("^SAMPLE = "):
            row = out.setdefault(l.split(" = ",1)[1],{})
        if row is not None and l.startswith("!Sample_characteristics_ch1 = ") and ': ' in l:
            k,v=l.split(" = ",1)[1].split(": ",1); row[k]=v
        if row is not None and l.startswith("!Sample_relation = SRA: "):
            s=re.search(r"SRX\d+",l)
            if s: row["SRA_experiment"] = s[0]
    return out

def scores(f, labels):
    hits={}
    with f.open(newline="") as fh:
        it=csv.reader(fh); header=next(it)
        levels=[[i for i,k in enumerate(header) if labels.get(k)==v] for v in (0,1)]
        for r in it:
            if r[0] in GENES:
                assert r[0] not in hits
                hits[r[0]]=[[float(r[i]) for i in cols] for cols in levels]
    assert set(hits)==GENES
    return hits

def tab(x):
    w=load_workbook(x,read_only=True,data_only=True)
    try: return list(w.active.values)
    finally: w.close()

def model_table(rows):
    def numbers(row):
        try: return (float(row[1]),float(row[2]))
        except (ValueError, TypeError): return None
    return {r[0]:v for r in rows if (v:=numbers(r)) is not None}

def cmp(a,b): return 2*(a>b)+(a==b)
def tcga_auc(label_scores, score_ids, labels, training_directions, lit):
    h={}
    tissue={k:BARCODE.search(k).groups() for k in score_ids}
    sets={v:{tissue[k][:2] for k in score_ids if labels[k]==v} for v in (0,1)}
    id_by_group=[[k for k in score_ids if labels[k]==v] for v in (0,1)]
    idx=[i for i,k in enumerate(id_by_group[1]) if tissue[k][:2] not in sets[0]]
    for g,(control,tumor) in label_scores.items():
        d=training_directions[g]
        count=[sum(cmp(d*t,d*c) for t in tumor) for c in control]
        n=len(tumor); assert len(control)==2 and n==120
        av=sum(count)/(2*len(control)*n)
        assert abs(av-lit[g])<=0.00050001
        filtered=[sum(cmp(d*tumor[i],d*c) for i in idx) for c in control]
        mate=[next(tumor[i] for i,k in enumerate(id_by_group[1]) if tissue[k][:2]==tissue[ctrl][:2])
              for ctrl in id_by_group[0]]
        h[g]={"direction_positive_tumor":d,"fixed_direction_auc":av,
              "single_control_estimates_sorted":sorted(x/(2*n) for x in count),
              "auc_excluding_both_matched_primary_tumors":sum(filtered)/(4*len(idx)),
              "own_pair_tumor_wins":sum(d*m>d*c for m,c in zip(mate,control))}
    return {"samples_by_label_and_TCGA_sample_type":{f"{k}:{t}":n for (k,t),n in Counter((labels[x],tissue[x][2]) for x in score_ids).items()},
            "unique_case_prefixes":len(sets[0]|sets[1]),
            "control_prefixes_with_a_test_primary_tumor":len(sets[1]&sets[0]),
            "per_gene":h}

def main():
    pa=ArgumentParser()
    pa.add_argument("--inputs",type=Path,default=Path("_source_pkp1"))
    pa.add_argument("--offline",action="store_true")
    p=source_files(pa.parse_args())
    r=ET.parse(p["PKP.xml"])
    paras=[" ".join(" ".join(e.itertext()).split()) for e in r.iter("p")]
    assert any("model selection were performed exclusively within the training set" in e for e in paras)
    assert any("TCGA set was used for external model evaluation and model selection" in e for e in paras)
    assert any("independent external validation set (TCGA)" in e for e in paras)
    cap=[" ".join(" ".join(e.itertext()).split()) for e in r.iter("caption")]
    assert any("n = 4 thymoma vs. 4 adjacent normal" in e and "n = 15 thymoma vs. 11 adjacent normal" in e for e in cap)
    readme=p["public/README.md"].read_text()
    assert any("IHC validation" in e and "25 thymoma vs 8 adjacent normal" in e and "0.001" in e for e in readme.splitlines())
    rcode=p["public/R/06_Machine_Learning_Analysis.R"].read_text().splitlines()
    lm=lambda word:[i+1 for i,l in enumerate(rcode) if word in l]
    with ZipFile(p["PKP-supp.zip"]) as z:
        published=model_table(tab(BytesIO(z.read("Table S2.xlsx"))))
        rows3=tab(BytesIO(z.read("Table S3.xlsx")))
        rows5=tab(BytesIO(z.read("Table S5.xlsx")))
    repo=model_table(tab(p["public/results/AUC_mat.xlsx"]))
    assert repo==published and len(repo)==56
    win=max(published,key=lambda x:published[x][1]); best_train=max(v[0] for v in published.values())
    ihc=[float(x[6]) for x in rows5[2:] if isinstance(x[6],(float,int))]
    assert len(ihc)==8
    N=len(ihc)//2
    u2=lambda chosen:sum(cmp(ihc[i],ihc[j]) for i in chosen for j in range(2*N) if j not in chosen)
    observed=u2(range(N)); center=N*N
    exact=sum(abs(u2(i)-center)>=abs(observed-center) for i in combinations(range(2*N),N))/comb(2*N,N)
    assert observed==2*N*N
    tr=[l.split() for l in p["public/data/Training_class.txt"].read_text().splitlines()[1:] if l.strip()]
    train={k:int(y) for k,y,b in tr}
    raw={"GSE"+g:scores(p[f"public/data/GSE{g}counts.csv"],train) for g in ("79978","177522")}
    dirs={g:[(median(t)>median(c))-(median(t)<median(c)) for src in raw.values() for c,t in [src[g]]] for g in GENES}
    assert all(a==b and a!=0 for a,b in dirs.values())
    g799=geo(p["GSE79978.txt"]); g177=geo(p["GSE177522.txt"]); g158=geo(p["GSE158997-brief.txt"])
    with p["GSE177522-runs.csv"].open() as f:
        runs={o["Run"]:o["Experiment"] for o in csv.DictReader(f)}
    by_exp={n["SRA_experiment"]:n for n in g177.values() if "SRA_experiment" in n}
    cross=Counter()
    for k,y,b in tr:
        if k in g799: src,typ="GSE79978",g799[k]["who subtype"]
        elif k in runs: src,typ="GSE177522",by_exp[runs[k]]["tissue"]
        else: raise ValueError("unresolved training source")
        cross[(b,src,y,typ)]+=1
    ts={k:int(y) for l in p["public/data/Testing_class.txt"].read_text().splitlines()[1:] if l.strip() for k,y in [l.split()]}
    with p["public/data/TCGA_expression.csv"].open(newline="") as f:
        ids=[s for s in next(csv.reader(f)) if s in ts]
    assert len(ts)==len(ids)==122
    tc=tcga_auc(scores(p["public/data/TCGA_expression.csv"],ts),ids,ts,{g:x[0] for g,x in dirs.items()},
                {x[0]:x[2] for x in rows3 if x[1]=="TCGA"})
    out={"IHC":{"formal_text_stained_counts":[25,8],"repository_README_stated_p_upper":0.001,
                "Figure6C_and_tableS5_n":[N,N],"mean_positive_area_percent":[mean(ihc[:N]),mean(ihc[N:])],
                "U_tumor_dominance":observed/2,"two_sided_exact":exact,
                "if_four_matched_pairs_two_sided_exact_sign_test":2/(2**N),
                "prot_Fig6D_groups":[15,11]},
         "models":{"reported_candidate_count":len(repo),"repository_and_S2_every_cell_agree":True,
                   "winning_on_TCGA":win,"winner_resubstitution_and_TCGA":published[win],
                   "training_auc_above_winner":sum(v[0]>published[win][0] for v in published.values()),
                   "training_auc_perfect":sum(v[0]==best_train==1 for v in published.values()),
                   "rank_code_lines":lm("order(AUC_mat$TCGA"),"fixed_winner_code_lines":lm("best.model <-"),
                   "fold_init_line":lm("createFolds(y, k = 5"),"Train_data_use_lines":lm("Train_data["),
                   "source_code_train_data_top_level_assignment_lines":lm("Train_data <-"),
                   "preprocessing_control_lines":lm("preProcess(t(train_data)"),
                   "source_code_external_prediction_lines":lm("pred_prob <- CalPredictScore")},
         "training_labels":{"published_label_vs_official_source_and_disease":
                            {":".join(k):n for k,n in cross.items()},
                            "GSE158997_GEO_array_record_n":len(g158)},
         "test_TCGAs":tc,
         "source_integrity":{k:{"url":SOURCES[k],"bytes":path.stat().st_size,
                                "sha256":sha256(path.read_bytes()).hexdigest()} for k,path in p.items()}}
    print(json.dumps(out,sort_keys=True,indent=2,ensure_ascii=False))

if __name__=="__main__": main()
