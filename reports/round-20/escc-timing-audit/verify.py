#!/usr/bin/env python3
"""Audit public CBM aggregate tables and the declared synthetic model example."""
import argparse
import calendar
import datetime as dt
from hashlib import sha256
from io import BytesIO
from itertools import combinations
import json
from pathlib import Path
import re
import subprocess
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np
from scipy.stats import false_discovery_control, rankdata

BASE="https://pmc-oa-opendata.s3.amazonaws.com/PMC13812754.1"
REV="19ec82233dd224561947ddb8b7d9a85eb92ffb2d"
SOURCES={
    "article.xml":(BASE+"/PMC13812754.1.xml","d5d64d5759d1b507d3a7c733dc47833810b2641aaa6a281d0e5671d940099dfe"),
    "supp.pdf":(BASE+"/cbm-23-11-1658-s001.pdf","aa9c01cfae288eb83c821d367be7fb887b51caabb8e2ab7380e11927cf7bd75f"),
    "escc.zip":("https://codeload.github.com/xiaofeng-bai/ESCC-Survival-Prediction-Tool/zip/"+REV,
                "3870b3be20a8089086ddf980677e2cee924278d6f9e3aea546dd57f3ea0b580f"),
}
TA=("Boruta-RSF","RSF","GBM","XGBoost","DT","CoxPH","Traditional-CoxPH")
SA=("Boruta-RSF","RSF","Traditional-CoxPH","DT","GBM","CoxPH","XGBoost")
COHORTS=("training","internal_test","external_validation")
MONTHS=(6,12,18)

def read(k,root):
    u,h=SOURCES[k]
    if root:
        raw=(root/k).read_bytes()
    else:
        with urlopen(Request(u,headers={"User-Agent":"research-reproducibility/1.0"}),timeout=75) as f:
            raw=f.read()
    if sha256(raw).hexdigest()!=h: raise ValueError(f"Unexpected source bytes: {k}")
    return raw

def pdf_pages(blob):
    txt=subprocess.run(["pdftotext","-layout","-","-"],input=blob,capture_output=True,check=True).stdout.decode()
    return txt.split("\f")

def table2(paper):
    tb=paper.find(".//table-wrap[@id='tb002']")
    vals=[]
    for row in tb.findall(".//tbody/tr"):
        nums=[]
        for cell in row.findall("td"):
            s=" ".join("".join(cell.itertext()).split())
            f=re.fullmatch(r"(0\.\d+) \((0\.\d+)–(0\.\d+)\)",s)
            if f: nums.append([float(j) for j in f.groups()])
        if nums: vals.append(nums)
    m=np.asarray(vals).reshape(3,4,7,3)
    return {c:{str(t):{n:m[i,j,k,:].tolist() for k,n in enumerate(TA)}
               for j,t in enumerate((*MONTHS,"cindex"))} for i,c in enumerate(COHORTS)}

def p_tables(pages, main):
    result={}
    for i,c in enumerate(COHORTS):
        page=pages[30+i]
        assert f"Table S{5+i}." in page
        block=[]
        for line in page.splitlines():
            vals=re.findall(r"(?<!\d)[+-]?(?:0\.\d+|1\.000)(?!\d)",line)
            if len(vals)==9: block.append(list(map(float,vals)))
        assert len(block)==21
        arr=np.asarray(block).reshape(21,3,3)
        pairs=list(combinations(SA,2))
        hor={}
        for j,t in enumerate(MONTHS):
            xs=arr[:,j,:]
            lo,hi=(false_discovery_control(np.clip(xs[:,1]+d,0,1),method="bh") for d in (-.0005,.0005))
            fit=(lo<=xs[:,2]+.0005+1e-12)&(hi>=xs[:,2]-.0005-1e-12)
            b=[]
            for k,(a,z) in enumerate(pairs):
                d,p,q=xs[k]
                ha=main[c][str(t)][a][0]
                za=main[c][str(t)][z][0]
                b.append({"reference":a,"comparator":z,"delta_printed":float(d),"raw_p":float(p),
                          "adj_p":float(q),"possible_in_21_bh_rounding_intervals":bool(fit[k]),
                          "auc_difference_from_table2":za-ha,
                          "agrees_auc_difference_at_three_value_rounding":bool(abs((za-ha)-d)<=.0015+1e-12)})
            v=main[c][str(t)]
            top=sorted(((n,r[0]) for n,r in v.items()),key=lambda x:-x[1])
            hor[str(t)]={"paper_main_table_rank":top,"pairs":b,
                        "boruta_vs_comparators_adj_p_lt_0p05":sum(r["adj_p"]<.05 for r in b if r["reference"]=="Boruta-RSF"),
                        "printed_p_bh_rounding_match_count":int(fit.sum())}
        result[c]=hor
    assert [list(x["boruta_vs_comparators_adj_p_lt_0p05"] for x in result[c].values()) for c in COHORTS]==[[6,6,5],[0,0,0],[6,0,0]]
    return result

def schedules(start,nmonths):
    total=12*start.year+(start.month-1)+nmonths
    y,m=divmod(total,12); m+=1
    target=dt.date(y,m,min(start.day,calendar.monthrange(y,m)[1]))
    return (target-start).days

def timing(pages,paper):
    article_text=" ".join("".join(paper.itertext()).split())
    assert "OS was defined as the time from the first treatment-to-death" in article_text
    assert "every 21 days, starting on day 1" in " ".join(pages[2].split())
    assert "planned number of immunotherapy cycles must be" in " ".join(pages[38].split())
    starts=[dt.date(2018,1,1)+dt.timedelta(days=d) for d in range((dt.date(2024,1,1)-dt.date(2018,1,1)).days)]
    windows={str(t):[min(map(lambda z:schedules(z,t),starts)),max(map(lambda z:schedules(z,t),starts))] for t in MONTHS}
    # Double-read from the printed Figure S12; no request to the live clinical tool.
    f=[
        ["A","immunotherapy_cycles",[3,8],[.9325,.6431,.4485],[.9533,.6610,.4654]],
        ["B","immunotherapy_cycles",[4,8],[.9748,.7997,.7019],[.9761,.7935,.6894]],
        ["C","primary_radiotherapy",["No","Yes"],[.8380,.5335,.3581],[.9413,.6461,.4567]],
        ["D","primary_radiotherapy",["No","Yes"],[.8767,.5605,.4270],[.9274,.5352,.3955]],
        ["F","chemotherapy_cycles",[4,8],[.9736,.8132,.7014],[.9764,.8029,.6858]],
    ]
    f=[{"panel":l,"varied_input":v,"levels":w,"left_os":a,"right_os":b,
       "points_right_minus_left":[round(100*(q-r),4) for r,q in zip(a,b)]} for l,v,w,a,b in f]
    day=21*(12-1)
    assert day>windows["6"][1]
    return {"explicit_horizons_days_range_for_2018_2023_calendar_starts":windows,
            "q21_first_administration_is_day_0":True,
            "twelfth_administration_day_at_q21":day,
            "days_after_6mo_latest_calendar_boundary":day-windows["6"][1],
            "table_s13_allowed_io_cycles":[1,24],
            "s12_examples_transcribed":[dict(x,same_immunotherapy_cycles_both_arms=12) if x["panel"]=="F" else x for x in f]}

def auc(y,s):
    p=int(y.sum()); n=len(y)-p
    return float((rankdata(s)[y].sum()-p*(p+1)/2)/(p*n))

def null_examples():
    rng=np.random.default_rng(260419)
    N=200000
    # Units days. The same T is the counterfactual survival under each of the fixed plans.
    event=rng.exponential(19*30.4375/np.log(2),N)
    plan=rng.choice([4,8,12,24],N)
    independent_stop=rng.exponential(14*30.4375/np.log(2),N)
    unrestricted=np.minimum(24,1+np.floor(event/21)).astype(int)
    capped=np.minimum(plan,1+np.floor(event/21)).astype(int)
    layered=np.minimum(plan,1+np.floor(np.minimum(event,independent_stop)/21)).astype(int)
    a=[]
    for t in MONTHS:
        is_case=event<=t*30.4375
        a.append({"months":t,"death_fraction":float(is_case.mean()),
            "null_random_baseline_plan_auc":auc(is_case,-plan),
            "universal_cap_24_outcome_truncated_auc":auc(is_case,-unrestricted),
            "varying_plan_outcome_truncated_auc":auc(is_case,-capped),
            "varying_plan_and_independent_stop_outcome_truncated_auc":auc(is_case,-layered)})
    return {"seed":260419,"n":N,"design":"synthetic null; same individual death time under every regimen, no censoring up to 18 months",
            "rows":a}

def code(b):
    with ZipFile(BytesIO(b)) as z: files={k.split("/",1)[1]:z.read(k) for k in z.namelist() if not k.endswith("/")}
    raw=files["01_data_preprocessing.R"].decode().splitlines()
    for i,s in [(11,"raw_data <- read.csv"),(19,"rfstime"),(21,"as.factor"),(29,"missForest(raw_data,"),
                (44,"initial_split(complete_data"),(46,"training(split_obj)"),(47,"testing(split_obj)")]:
        assert s in raw[i-1]
    assert "randomly generated values" in files["README.txt"].decode()
    return {"rev":REV,"source_member_hashes":{n:sha256(files[n]).hexdigest() for n in
             ("01_data_preprocessing.R","04_model_evaluation.R","functions.R","README.txt","Example_Data.csv")},
             "row_fields_rfstime_status":"in full raw_data at split-preceding imputation",
             "imputation_lines":[14,19,20,21,27,29,30],"split_lines":[35,43,44,46,47]}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path)
    args=p.parse_args()
    b={k:read(k,args.source_dir) for k in SOURCES}
    w=ET.fromstring(b["article.xml"])
    pages=pdf_pages(b["supp.pdf"])
    t=table2(w)
    rr=p_tables(pages,t)
    assert sum(y["printed_p_bh_rounding_match_count"] for z in rr.values() for y in z.values())==189
    result={"inputs":{k:{"url":u,"sha256":h} for k,(u,h) in SOURCES.items()},
            "timing":timing(pages,w),"training_null_simulation":null_examples(),"public_imputation_code":code(b["escc.zip"]),
            "table2":t,"s5_7_paired_model_comparisons":rr,
            "s12_preprocessing_support": {"n_full":220,"n_complete_case":197,"n_shared_if_nested":197},
            "s9_reported_boruta_slope_cis_above_1": {
                "training_6_12_18":[True,True,True],"internal_6_12_18":[False,True,True],
                "external_6_12_18":[True,True,True]}}
    print(json.dumps(result,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False))
if __name__=="__main__": main()
