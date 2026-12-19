#!/usr/bin/env python3
"""Rebuild E-MTAB-1980 baseline demographics and compare two published PDF tables."""
import argparse
import collections as co
import csv
from decimal import Decimal, ROUND_HALF_UP
from hashlib import sha256
import json
from pathlib import Path
import re
from shutil import copyfileobj
from subprocess import check_output, run
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen
from unicodedata import normalize
from openpyxl import load_workbook

SOURCE = {
    "dong.pdf": (
        "https://jzus.zju.edu.cn/opentxt.php?doi=10.1631%2Fjzus.B2400132",
        "86202817dfdc3a0774c5eac41af989acec3df18416f7e0d015ab341e3ea5f7bf"),
    "wang.pdf": (
        "https://public-pages-files-2025.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2022.1080403/pdf",
        "04bfd75d87bd85a7a15713540117e2f857994d21d08f3ae31dbfaa9a6421d5d1"),
    "sato-35.xlsx": (
        "https://static-content.springer.com/esm/art%3A10.1038%2Fng.2699/MediaObjects/41588_2013_BFng2699_MOESM35_ESM.xlsx",
        "95e2acd59821b08fab854e6f0d13f9f6f7b844b84b05cd31a8a465e391e677b5"),
    "sdrf-1980.tsv": (
        "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/980/E-MTAB-1980/Files/E-MTAB-1980.sdrf.txt",
        "204d06ca459b70c8a55f5e0cb3220b1967190eefe4a6ebe49df1fb9fe426e67a"),
    "cbio-patient.tsv": (
        "https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/ccrcc_utokyo_2013/data_clinical_patient.txt",
        "ec04f79f16f76f09d76d34db3dd663fc6ca1b411e6f9e1794e0fafc210726569"),
    "cbio-sample.tsv": (
        "https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/ccrcc_utokyo_2013/data_clinical_sample.txt",
        "7a29a4cc49bec684296fe0f50e7876d04de486e04935653c5f1dfe3e1ce96047"),
}
FIGURE_HASH = "f141fe967d391f45f851f19c74c75882c367b31a9e5b4f774463fdbf2710a4b6"

# Manual from original embedded Dong Fig 3p; 0, 2, 4, 6, 8, 10, 12 years.
PUBLISHED_HIGH = [51,40,27,18,11,6,3]
PUBLISHED_LOW  = [50,46,27,18,6,1,0]

def get_source(root, online):
    for name,(url,expected) in SOURCE.items():
        path=root/name
        if not path.exists():
            if not online: raise FileNotFoundError(path)
            with urlopen(Request(url,headers={"User-Agent":"Mozilla/5.0"}),timeout=90) as f,path.open("wb") as o:
                copyfileobj(f,o)
        assert sha256(path.read_bytes()).hexdigest()==expected, f"Changed source: {name}"

def percent(n,k):
    return str((Decimal(100)*Decimal(k)/Decimal(n)).quantize(Decimal(".1"),rounding=ROUND_HALF_UP))

def parse_tables(path, name):
    text=check_output(["pdftotext","-f","3","-l","3","-layout",str(path),"-"]).decode()
    source={1:[],2:[]}
    if name=="dong":
        table=0
        for line in text.splitlines():
            col=line[:69]
            if m:=re.match(r"Table ([12]) Baseline",col):
                table=int(m[1])
            elif table:
                source[table].append(col)
    else:
        active=[False,False]
        for line in text.splitlines():
            for i,col in enumerate((line[:70],line[73:]),1):
                if re.match(r"TABLE [12] Baseline",col):
                    assert int(col.split()[1])==i
                    active[i-1]=True
                elif active[i-1]:
                    source[i].append(col)
    out={}
    for i,lines in source.items():
        group=None
        rows={}
        for l in lines:
            if m:=re.fullmatch(r"(.{0,19})\s{2,}((?:<=|≤|>)65|Male|Female|G[1-4]|Unknown|Stage [IⅤIVⅠⅡⅢⅣ]+|T[1-4]|M[01]|N[01])\s+(\d+)\s+(\d+\.\d)\s*",l):
                g,cat,count,pc=m.groups()
                if g.strip():
                    group=g.strip().replace(" (years)","")
                assert group in {"Age","Gender","Grade","Stage","T-stage","M-stage","N-stage"}
                cat=cat.replace("<=","≤")
                cat=cat.translate(str.maketrans({"Ⅰ":"I","Ⅱ":"II","Ⅲ":"III","Ⅳ":"IV","Ⅴ":"V"}))
                key=group+" / "+cat
                assert key not in rows
                rows[key]=[int(count),pc]
        assert len(rows)==({1:24,2:17}[i]), (name,i,len(rows))
        out[i]=rows
    return out

def key(value):
    m=re.fullmatch(r"ccRCC[-_ ](\d+)",str(value),re.IGNORECASE)
    assert m, "Unexpected source key format"
    return int(m[1])

def load_sato(path):
    w=load_workbook(path,read_only=True,data_only=True)
    rows=iter(w.worksheets[0].values)
    next(rows)
    h=next(rows)
    assert h[:9]==("sample ID","Sex","Age","Stage at diagnosis","Fuhrman grade","sarcomatioid component",
                   "metastases during the observation period","outcome","observation period (month)")
    assert h[12]=="gene expression profile"
    ret={}
    for r in rows:
        if not isinstance(r[0],str) or not re.fullmatch(r"ccRCC-\d+",r[0]): continue
        k=key(r[0]); assert k not in ret
        m=re.fullmatch(r"p(T\d)[a-c]?(N\d)(M\d)",normalize("NFKC",r[3]))
        assert m, "Unexpected TNM format"
        ret[k]={"sex":{"M":"Male","F":"Female"}[r[1]],"age":r[2],
               "TNM":m.groups(),"grade":"G"+str(r[4]) if isinstance(r[4],int) else "Unknown",
               "outcome":r[7],"months":r[8],"cluster":r[12],"raw_tnm":normalize("NFKC",r[3])}
    w.close()
    assert len(ret)==240
    return ret

def sdrf(path):
    with path.open(newline="") as f:
        items=list(csv.DictReader(f,delimiter="\t"))
    mapped={}
    for row in items:
        person=key(row["Characteristics[individual]"])
        assert person not in mapped
        assert row["Characteristics[disease]"]=="clear cell renal cell carcinoma"
        assert int(re.fullmatch(r"ccRCC-(\d+)-tumor_expression.txt",row["Array Data File"])[1])==person
        mapped[person]=row["Characteristics[sex]"].capitalize()
    return mapped

def load_cbio(path):
    with path.open(newline="") as f:
        rows=list(csv.DictReader((l for l in f if not l.startswith("#")),delimiter="\t"))
    out={key(x["PATIENT_ID"]):x for x in rows}
    assert len(rows)==len(out)==106
    return out

def summary(items):
    rows=list(items)
    d={
        "Age":co.Counter((">65" if v["age"]>65 else "≤65") for v in rows),
        "Gender":co.Counter(v["sex"] for v in rows),
        "Grade":co.Counter(v["grade"] for v in rows),
        "T-stage":co.Counter(v["TNM"][0] for v in rows),
        "N-stage":co.Counter(v["TNM"][1] for v in rows),
        "M-stage":co.Counter(v["TNM"][2] for v in rows),
    }
    return {"N":len(rows),"groups":d,"outcomes":co.Counter(v["outcome"] for v in rows),
            "risk_at_0_2_to_12_years_using_12_months_per_year":
            [sum(v["months"]>=12*y for v in rows) for y in range(0,13,2)]}

def audit(p,temp):
    a=parse_tables(p/"dong.pdf","dong"); b=parse_tables(p/"wang.pdf","wang")
    equal={i:sum(a[i][k]==b[i].get(k) for k in a[i]) for i in a}
    assert equal=={1:24,2:17}
    repeated={}
    for i,table in a.items():
        sizes=co.Counter()
        for k,(n,f) in table.items(): sizes[k.split(" / ")[0]]+=n
        assert len(set(sizes.values()))==1
        repeated[i]={"rows":len(table),"exact_label_count_and_percentage_matches":equal[i],
                     "each_variable_group_denominator":dict(sizes),"both_tables":table}
    parents=load_sato(p/"sato-35.xlsx")
    deposited=sdrf(p/"sdrf-1980.tsv")
    patients=load_cbio(p/"cbio-patient.tsv"); c_samples=load_cbio(p/"cbio-sample.tsv")
    mult=set(parents); public=set(patients); expr=set(deposited)
    assert set(c_samples)==public and expr < public < mult
    assert expr=={k for k,v in parents.items() if v["cluster"] in {"ccA","ccB"}}
    assert public-expr=={k for k,v in c_samples.items() if v["GENE_EXPRESSION_CLUSTER"]=="NA"}
    assert all(deposited[k]==parents[k]["sex"]==patients[k]["SEX"] for k in expr)
    agree=co.Counter()
    for k in expr:
        g=parents[k]; pp=patients[k]; u=c_samples[k]
        agree["age"]+=g["age"]==float(pp["AGE"])
        agree["sex"]+=g["sex"]==pp["SEX"]
        agree["followup_months"]+=g["months"]==float(pp["FOLLOW_UP_TIME_MONTHS"])
        agree["vital_status"]+=(g["outcome"]=="dead")== (pp["VITAL_STATUS"]=="DECEASED")
        agree["full_TNM_string_after_NFKC"]+=g["raw_tnm"]==normalize("NFKC",u["STAGE_AT_DIAGNOSIS"])
        agree["original_expression_class"]+=g["cluster"]==u["GENE_EXPRESSION_CLUSTER"]
    parent=summary(parents.values())
    child=summary(parents[k] for k in expr)
    differences={}
    for k,(printed,pc) in a[2].items():
        variable,cat=k.split(" / ")
        counts=[]
        for known in (parent,child):
            n=known["groups"][variable].get(cat,0)
            counts.append([n,percent(known["N"],n)])
        differences[k]={"published_both":[printed,pc],"Sato_S1_all_clinical":counts[0],"EBI_matched_samples":counts[1]}
    assert sum(v["published_both"][0]==v["Sato_S1_all_clinical"][0] for v in differences.values())==15
    run(["pdfimages","-f","10","-l","10","-j",str(p/"dong.pdf"),str(temp/"dongfig")],check=True)
    assert sha256((temp/"dongfig-000.jpg").read_bytes()).hexdigest()==FIGURE_HASH
    figsum=[h+l for h,l in zip(PUBLISHED_HIGH,PUBLISHED_LOW,strict=True)]
    return {
        "sources_sha256":{**{f:digest for f,(u,digest) in SOURCE.items()},"Dong_embedded_Fig3_JPEG":FIGURE_HASH},
        "Dong2025_and_Wang2022_table_comparison": repeated,
        "clinical_ancestry":{
            "Nature_Sato_2013_supp_1_all":parent, "EMBL_EBI_E-MTAB-1980_matched_source":child,
            "cBioPortal_Tokyo_release_cases":len(public),
            "ArrayExpress_to_Sato_clinical_exact_study_key_count":len(expr & mult),
            "ArrayExpress_to_cBioPortal_exact_study_key_count":len(expr & public),
            "Sato_minus_ArrayExpress":len(mult-expr),
            "cBioPortal_minus_ArrayExpress":len(public-expr),
            "source_field_agreement_count_in_matched_101":agree,
        },
        "baseline_field_level_crosscheck":differences,
        "Dong_Fig3p_published_survival_rows":{
            "year":[0,2,4,6,8,10,12],"High":PUBLISHED_HIGH,"Low":PUBLISHED_LOW,"sum":figsum,
            "at_risk_sum_minus_public_months_reconstruction":[x-y for x,y in zip(figsum,child["risk_at_0_2_to_12_years_using_12_months_per_year"],strict=True)],
            "Fig3q_printed_timeROC_1_3_5year_AUC":[.811,.747,.735],
        },
    }

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir",type=Path,help="Use locally downloaded published evidence")
    args=p.parse_args()
    with TemporaryDirectory() as tmp:
        directory=args.source_dir or Path(tmp)
        get_source(directory,not args.source_dir)
        print(json.dumps(audit(directory,Path(tmp)),ensure_ascii=False,sort_keys=True,indent=2))

if __name__=="__main__":main()
