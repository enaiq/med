#!/usr/bin/env python3
"""Recompute the published-table and frozen public code audit. Outputs aggregates only."""
import argparse
import ast
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from hashlib import sha256
from io import BytesIO
from itertools import combinations, product
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np
import openpyxl
import pandas as pd
from sklearn.model_selection import train_test_split
from sklearn.metrics import r2_score

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12996886.1"
REPO = "https://codeload.github.com/ZhaoXM-Lab/BrainAgepredict/zip"
EARLY = "922c8591709ff9658cdff294f51eb2e8110b10af"
LATE = "0373e4cf2d7200a246087ba56c04b1ed8b4ff3f8"
SOURCES = {
    "article.xml": (f"{BASE}/PMC12996886.1.xml", "c7688a852d0f00c46320a4970c4c68f7311bcf23000d1d2f1b1d7170bb70d7e2"),
    "supp.zip": (f"{BASE}/qzaf064_supplementary_data.zip", "7b7c77b802ada713e51114df1cf6ff2188c5cd35a8941826d10f837a878dfcd9"),
    "oasis.xlsx": ("https://sites.wustl.edu/oasisbrains/files/2024/04/oasis_cross-sectional-5708aa0a98d82080.xlsx",
                   "e603a8fd45e10acd83371291784bcc2d7d4f183e58fc5fae724b3f62753c54d9"),
    "brain-pub.zip": (f"{REPO}/{EARLY}", "81e4833b1c9669b06fdd37394baab64edeaa9dd5727d9b4d85661e4d301fffdb"),
    "brain.zip": (f"{REPO}/{LATE}", "c1e3f76e0896369f17b7a8d930c3d494e36bf5698d093d81efb1fa898ad60030"),
}


def source(k, root):
    url, digest = SOURCES[k]
    if root:
        b = (root/k).read_bytes()
    else:
        with urlopen(Request(url, headers={"User-Agent": "research-reproducibility/1.0"}), timeout=95) as f:
            b = f.read()
    actual = sha256(b).hexdigest()
    if actual != digest:
        raise ValueError(f"{k}: expected {digest}, received {actual}")
    return b


def zip_files(b):
    """One stable root directory in a codeload archive."""
    with ZipFile(BytesIO(b)) as z:
        return {name.split("/", 1)[1]: z.read(name) for name in z.namelist() if not name.endswith("/")}


def workbook(raw):
    return openpyxl.load_workbook(BytesIO(raw), read_only=True, data_only=True).active


def rounding(x, default=None):
    value = Decimal(str(x))
    half = Decimal(5).scaleb(value.as_tuple().exponent - 1) if default is None else Decimal(default)
    return value, half


def mean_sd(s):
    m, sd = re.fullmatch(r"([0-9.]+) \(([0-9.]+)\)", s).groups()
    return (m, sd)


def cohort_audit(s1):
    rows = list(workbook(s1).values)[2:8]
    n = np.array([r[1] for r in rows[:5]], dtype=int)
    m, sd = map(np.array, zip(*[tuple(map(float, mean_sd(r[3]))) for r in rows[:5]]))
    delta = np.array([float(rounding(mean_sd(r[3])[0])[1]) for r in rows[:5]])
    M = float(np.average(m, weights=n))
    B = np.dot(n, (m-M)**2)
    W = np.dot(n-1, sd**2)
    B_lower = sum(n[i]*n[j]*max(0, abs(m[i]-m[j])-delta[i]-delta[j])**2
                  for i,j in combinations(range(len(n)),2)) / n.sum()
    parts_sex = np.array([list(map(int, r[6].replace(",","").split("/"))) for r in rows[:5]])
    total = rows[-1]
    assert int(n.sum()) == total[1] == 2011
    return {
        "table_rows_group_means_and_sds": [[r[0].strip(),r[1],*mean_sd(r[3]),r[5],r[6]] for r in rows[:5]],
        "reported_total": [total[1],*mean_sd(total[3]),total[5],total[6]],
        "computed_weighted_age_mean": M,
        "computed_weighted_age_possible_rounding_interval": [float(M-np.average(delta,weights=n)), float(M+np.average(delta,weights=n))],
        "computed_overall_sd_if_input_sds_are_sample": float(np.sqrt((B+W)/(n.sum()-1))),
        "computed_overall_sd_if_input_sds_are_population": float(np.sqrt((B+np.dot(n,sd**2))/n.sum())),
        "population_sd_lower_bound_from_between_groups_only_allowing_printed_rounding": float(np.sqrt(B_lower/n.sum())),
        "counts_by_sex_over_site_rows": parts_sex.sum(axis=0).tolist(),
        "rows_without_two_reported_sex_counts": (n-parts_sex.sum(axis=1)).tolist(),
    }


def oasis_audit(b):
    rows = list(workbook(b).values)
    header = list(rows[0])
    cols = [header.index(k) for k in ["ID","M/F","Age","CDR"]]
    first, all_visits = [], []
    for row in rows[1:]:
        sid, sex, age, cdr = (row[i] for i in cols)
        if not sid:
            continue
        key = re.fullmatch(r"(OAS1_\d+)_MR(\d+)", sid)
        assert key, "Unexpected OASIS identifier shape"
        all_visits.append((key.group(1), sex, age, cdr))
        if key.group(2) == "1":
            first.append(all_visits[-1])
    assert len({r[0] for r in first}) == len(first)
    assert {r[0] for r in all_visits} == {r[0] for r in first}

    def summarise(seq):
        aa = np.array([r[2] for r in seq])
        cd = Counter("blank" if r[3] is None else str(r[3]) for r in seq)
        return {"records": len(seq), "distinct_subject_ids": len({r[0] for r in seq}),
                "gender_counts": dict(sorted(Counter(r[1] for r in seq).items())),
                "age_range": [int(aa.min()),int(aa.max())], "age_mean": float(aa.mean()),
                "age_sd_population": float(aa.std()), "age_sd_sample": float(aa.std(ddof=1)),
                "cdr_counts": dict(sorted(cd.items())),
                "cdr_positive": sum(r[3] is not None and r[3]>0 for r in seq)}

    summaries = {
        "all_worksheet_visits": summarise(all_visits),
        "first_MR1_per_unique_person": summarise(first),
        "MR1_CDR_zero_or_blank": summarise([r for r in first if r[3] in (0,None)]),
        "MR1_age_at_most_94": summarise([r for r in first if r[2]<=94]),
        "MR1_CDR_positive": summarise([r for r in first if r[3] is not None and r[3]>0]),
    }
    full=summaries["first_MR1_per_unique_person"]
    assert (full["records"],full["gender_counts"],round(full["age_mean"],2),round(full["age_sd_population"],2))         == (416,{"F":256,"M":160},52.70,25.05)
    return summaries


def r2_ceiling(paper, s2):
    table = paper.find(".//table-wrap[@id='qzaf064-T1']")
    a = [[ "".join(c.itertext()).strip() for c in tr.findall("td")] for tr in table.findall(".//tbody/tr")]
    assert len(a)==11, f"Expected 11 main rows, got {len(a)}"
    b = [r[:4] for r in list(workbook(s2).values)[2:5]]
    def check(row):
        method,mae,r2,r,*_=row
        r2d,h=rounding(r2, default="0.005")
        rd,g=rounding(r, default="0.005")
        hi=(abs(rd)+g)**2
        lo=r2d-h
        gap=lo-hi
        return {"model":method,"reported_mae":float(mae),"reported_r2":float(r2d),"reported_pcc":float(rd),
                "r2_printed_floor":float(lo),"max_pcc_squared_after_rounding":float(hi),
                "incompatible_single_vector":bool(gap>0),
                "min_sd_of_per_fold_pearson_if_both_were_same_weight_cv_means":float(gap.sqrt()) if gap>0 else 0.0}
    allr = {"table_1":[check(row) for row in a], "table_S2":[check(row) for row in b]}
    assert sum(row["incompatible_single_vector"] for row in allr["table_1"])==2
    assert sum(row["incompatible_single_vector"] for row in allr["table_S2"])==2
    # Construct feasible shared predictions giving two displayed main/control values:
    y=np.array([-1,-1,1,1.]); z=np.array([-1,1,-1,1.]); r=.91; R=.82
    x=r*(r*y+np.sqrt(1-r*r)*z)+np.sqrt(r*r-R)
    allr["same_vector_feasible_control"]={"pcc":float(np.corrcoef(y,x)[0,1]),"r2":float(r2_score(y,x))}
    # Swapping distinct vectors is positive for our detector without violating the mathematical identity:
    other_r=.94; other_R=.88
    other_x=other_r*(other_r*y+np.sqrt(1-other_r*other_r)*z)+np.sqrt(other_r*other_r-other_R)
    allr["mismatched_vector_positive_control"]={"pcc_from_first":float(np.corrcoef(y,x)[0,1]),
        "r2_from_second":float(r2_score(y,other_x)),"pcc_from_second":float(np.corrcoef(y,other_x)[0,1])}
    return allr


def fig_s4(fig, paper):
    # Manually transcribed from the official raster legend, top to bottom; Fig S4.pdf page 1.
    a = np.array([0.75,0.82,0.84,0.73,0.80])
    texts=[" ".join("".join(p.itertext()).split()) for p in paper.findall(".//body//p")]
    assert any("0.79 ± 0.28, 5-fold cross-validation" in t for t in texts)
    # An SD is the length of a linear projection; the maximum over the independent rounding box occurs at a vertex.
    values=np.array(list(product(*[(x-0.005,x+0.005) for x in a])))
    return {"figure_s4_pdf_sha256":sha256(fig).hexdigest(),"fold_aucs_printed":a.tolist(),
            "mean_roc_legend":[0.79,0.04],"text_accuracy":[0.79,0.28],"text_n_folds":5,
            "mean_of_displayed_folds":float(a.mean()),"sd_ddof0":float(a.std()),"sd_ddof1":float(a.std(ddof=1)),
            "max_ddof0_sd_considering_all_32_rounding_vertices":float(values.std(axis=1).max()),
            "max_ddof1_sd_considering_all_32_rounding_vertices":float(values.std(axis=1,ddof=1).max())}


def ast_function(src, name, global_values):
    target=next(node for node in ast.parse(src).body if isinstance(node,ast.FunctionDef) and node.name==name)
    exec(compile(ast.Module(body=[target],type_ignores=[]),"<frozen public source>","exec"), global_values)
    return global_values[name], [target.lineno,target.end_lineno]


def public_code(early, late, cohort_rows):
    same = sorted(f for f in early if f in late and early[f]==late[f])
    changed = sorted(f for f in set(early)|set(late) if early.get(f)!=late.get(f))
    assert changed==["SACN/data/example.csv"] and len(early)==len(late)+1
    files={k:early["SACN/"+k].decode() for k in ["main.py","train_c.py","fune_tune.py","disorder_clssification.py","utiles.py"]}
    main=files["main.py"]
    splitter, loc=ast_function(main,"split_dataset",{"np":np,"pd":pd,"train_test_split":train_test_split})
    outer=next(n for n in ast.walk(ast.parse(main)) if isinstance(n,ast.Assign)
               and any(isinstance(t, ast.Tuple) and [x.id for x in t.elts]==["test_d","test_e"] for t in n.targets))
    split2=compile(ast.Module(body=[outer],type_ignores=[]),"<frozen public source>","exec")
    example=pd.read_csv(BytesIO(early["SACN/data/example.csv"]))
    n=np.array([int(row[1]) for row in cohort_rows])
    synthetic=pd.DataFrame({"Scanner":np.repeat(np.arange(5),n), "Loc":np.arange(n.sum())})
    def audit_split(frame):
        train,pre=splitter(frame)
        ns={"test_set":pre,"train_test_split":train_test_split}
        exec(split2,ns)
        frames=[train,ns["test_d"],ns["test_e"]]
        identifiers=[set(f["Loc"]) for f in frames]
        clean_train,clean_pre=train.iloc[1:],pre.iloc[1:] # remove the two public source prepends, preserve actual splitter outputs
        tail={"test_set":clean_pre, "train_test_split":train_test_split}
        exec(split2,tail)
        cleaned=[set(f["Loc"]) for f in [clean_train,tail["test_d"],tail["test_e"]]]
        return {"input":len(frame),"input_unique_loc":frame["Loc"].nunique(),"sizes_train_val_test":[len(f) for f in frames],
                "union_of_unique_loc":len(set.union(*identifiers)),
                "overlap_train_val_test_pairwise": [len(identifiers[i]&identifiers[j]) for i,j in combinations(range(3),2)],
                "overlap_id_is_exactly_first_input": set.union(*(identifiers[i]&identifiers[j] for i,j in combinations(range(3),2)))=={frame.iloc[0]["Loc"]},
                "two_prepend_removal_control_overlaps":[len(cleaned[i]&cleaned[j]) for i,j in combinations(range(3),2)]}
    fixed=next((n.value for v in ast.walk(ast.parse(main)) if isinstance(v,ast.Call)
                and isinstance(v.func,ast.Name) and v.func.id=="main" for n in v.keywords
                if n.arg=="DOMAIN_L"),None)
    assert isinstance(fixed,ast.Constant) and fixed.value==1
    loss,loci=ast_function(files["train_c.py"],"calculate_loss",{})
    # Leaf code only: use deterministic scalar stubs instead of MRI/networks to show direct weighting.
    def delta(mode, proportion, varied):
        def call(g, site):
            return loss(mode,"SACN",1.,2.,0.,0.,0.,1.,lambda x,c:g,lambda x,c:site,lambda v,y:v,proportion)
        return (call(5,3) if varied=="gender" else call(2,7))-call(2,3)
    cases={}
    for mode in ["base","Gender_AD","Domain_AD","SACN"]:
        cases[mode]={"default_changed_gender_loss_by_3":delta(mode,1,"gender"),
                     "default_changed_site_loss_by_4":delta(mode,1,"site"),
                     "positive_control_weight_one_half_changed_gender_loss_by_3":delta(mode,.5,"gender")}
    assert cases["SACN"]=={"default_changed_gender_loss_by_3":0.0,"default_changed_site_loss_by_4":4.0,
                          "positive_control_weight_one_half_changed_gender_loss_by_3":1.5}
    source=files["train_c.py"]
    fault=next(n for n in ast.walk(ast.parse(source)) if isinstance(n,ast.AugAssign)
               and ast.unparse(n.value)=="np.mean(mae_data, mae_data_re[0])")
    synthetic_ns={"np":np,"MAE":0,"mae_data":np.array([2.5]),"mae_data_re":np.array([3.5])}
    try:
        exec(compile(ast.Module(body=[fault],type_ignores=[]),"<frozen public source>","exec"),synthetic_ns)
    except TypeError:
        axis_typeerror=True
    else:
        axis_typeerror=False
    assert axis_typeerror
    ul=files["fune_tune.py"]
    uf=next(n for n in ast.walk(ast.parse(ul)) if isinstance(n,ast.FunctionDef) and n.name=="prepare_data")
    sub=uf.body[:4] # only the loaded frame and three slice assignments
    cls=type("Input",(),{"train_dir":"synthetic-only"})
    this=cls()
    ca=compile(ast.Module(body=sub,type_ignores=[]),"<frozen public source>","exec")
    exec(ca,{"self":this,"pd":type("Pandas",(),{"read_csv":lambda *_:pd.DataFrame({"example":np.arange(3000)})})})
    d=files["disorder_clssification.py"]
    assert "GridSearchCV(model, param_grid, n_jobs=8, verbose=1)" in d
    assert "grid_search.fit(self.x, self.y)" in d and "StratifiedKFold(n_splits=self.fold)" in d
    assert "SVM_model(train_x,train_y,10)" in d
    return {"archives_common_files_byte_equal_count":len(same),"changed_files":changed,
            "hashed_source_modules":{k:sha256(early["SACN/"+k]).hexdigest() for k in files},
            "split_function_lines":loc,"outer_split_line":outer.lineno,
            "published_59_row_example_split":audit_split(example),
            "synthetic_split_using_the_five_published_group_sizes":audit_split(synthetic),
            "ukb_3000_row_slice_synthetic": [len(this.train_data),len(this.val_data),len(this.test_data)],
            "ukb_paper_split_3000": [2100,300,600],"ukb_public_cli_epochs":150,"ukb_paper_epochs":100,
            "ukb_validation_scanner_read_from_test_data_line": 52,
            "public_cli_gender_replay":cases,"loss_function_lines":loci,
            "test_mae_numpy_axis_typeerror_on_synthetic_finite_float":axis_typeerror,"test_mae_axis_line":fault.lineno,
            "public_ad_roc_script": {"hyperparameter_search_fit_all_rows_lines": [20,25],
                "evaluative_fold_loop_lines": [33,42], "entrypoint_requested_folds":10}}


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path,help="optional directory containing the five exact public inputs; default downloads")
    args=p.parse_args()
    with ThreadPoolExecutor(max_workers=4) as ex:
        b=dict(zip(SOURCES,ex.map(lambda k:source(k,args.source_dir),SOURCES)))
    paper=ET.fromstring(b["article.xml"])
    with ZipFile(BytesIO(b["supp.zip"])) as z:
        s1,s2,fig=map(z.read,["Table S1.xlsx","Table S2.xlsx","Figure S4.pdf"])
    cohorts=cohort_audit(s1)
    results={
        "source_archives":{k:{"url":u,"sha256":h} for k,(u,h) in SOURCES.items()},
        "source_members_sha256":{k:sha256(content).hexdigest() for k,content in [("Table S1.xlsx",s1),("Table S2.xlsx",s2),("Figure S4.pdf",fig)]},
        "S1":cohorts, "oasis":oasis_audit(b["oasis.xlsx"]),
        "test_table_metrics":r2_ceiling(paper,s2), "s4":fig_s4(fig,paper),
        "public_code":public_code(zip_files(b["brain-pub.zip"]),zip_files(b["brain.zip"]),cohorts["table_rows_group_means_and_sds"]),
    }
    print(json.dumps(results,indent=2,ensure_ascii=False,sort_keys=True,allow_nan=False))


if __name__=="__main__":
    main()
