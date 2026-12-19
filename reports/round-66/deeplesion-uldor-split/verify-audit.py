#!/usr/bin/env python3
"""Reproduce public DeepLesion audit. Never emit individual record keys or images."""
import argparse
import collections
import csv
import hashlib
import itertools
import json
import os
import pickletools
import re
import shutil
import subprocess
import urllib.request
import zipfile
from pathlib import Path

SOURCES = {
    "DL_info-official.csv": (
        "https://nihcc.app.box.com/index.php?rm=box_download_shared_file"
        "&shared_name=pealvgmu6kw3you44a8bc1blrluzf0hv&file_id=f_305569842654"),
    "cmsj.pdf": "https://www.cs.jhu.edu/~lelu/publication/External_and_Internal_Validation_DeepLesion.pdf",
    "cjig.pdf": (
        "https://www.cjig.cn/rc-pub/front/front-article/download/55707943/lowqualitypdf/"
        "%E6%B7%B1%E5%BA%A6%E5%AD%A6%E4%B9%A0%E5%A4%9A%E9%83%A8%E4%BD%8D%E7%97%85%E7%81%B6"
        "%E6%A3%80%E6%B5%8B%E4%B8%8E%E5%88%86%E5%89%B2.pdf"),
    "3dce-original.pdf": "https://arxiv.org/pdf/1806.09648v2",
    "auto.pdf": "https://arxiv.org/pdf/1806.09507v1",
    "mulan.pdf": "https://arxiv.org/pdf/1908.04373v1",
    "manual-1k.pkl": (
        "https://raw.githubusercontent.com/viggin/DeepLesion_manual_test_set/"
        "5ada113ae40301b31dba3e40aee6b408679f6836/DeepLesion_manual_1K_test_release.pkl"),
    "enriched.zip": (
        "https://raw.githubusercontent.com/ComputationalImageAnalysisLab/DeepLesionData/"
        "1de93981a739b7824a512ef9b864e1c89f1c37a2/DeepLesionDataFromMSKCC.zip"),
}
C = collections.Counter
NAMES = {1:"train", 2:"validation", 3:"test"}

def h(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def get(uri,p):
    req = urllib.request.Request(uri,headers={"User-Agent":"Mozilla/5.0 public research integrity audit"})
    tmp = p.with_name(p.name+".part")
    try:
        with urllib.request.urlopen(req,timeout=120) as r, tmp.open("wb") as out:
            shutil.copyfileobj(r,out)
        tmp.replace(p)
    finally:
        tmp.unlink(missing_ok=True)

def key(t):
    s = re.fullmatch(r"(\d+)_(\d+)_(\d+)[_/](\d+)\.png", t)
    if s is None:
        raise ValueError("unexpected de-identified archive key format")
    return tuple(map(int,s.groups()))

def roll(a, unit):
    out=C()
    for k,n in a.items():
        out[k[:unit]] += n
    return out

def counts(row_count):
    return {"patients":len(roll(row_count,1)),
            "studies":len(roll(row_count,2)),
            "series":len(roll(row_count,3)),
            "slices":len(row_count),
            "lesions":sum(row_count.values())}

def ref_audit(d):
    official={z:C() for z in NAMES}
    clean={z:C() for z in NAMES}
    noisy={z:C() for z in NAMES}
    folds={}
    with (d/"DL_info-official.csv").open(encoding="utf-8-sig",newline="") as f:
        for r in csv.DictReader(f):
            k=key(r["File_name"])
            assert k == tuple(int(r[u]) for u in (
                "Patient_index","Study_index","Series_ID","Key_slice_index"))
            z=int(r["Train_Val_Test"])
            official[z][k] += 1
            if int(r["Possibly_noisy"]):
                noisy[z][k] += 1
            else:
                clean[z][k] += 1
            assert folds.setdefault(k[0],z) == z
    assert len(folds)==4427 and min(folds)==1 and max(folds)==4459
    total=sum(official.values(),C())
    assert counts(total)=={"patients":4427,"studies":10594,"series":14601,
                          "slices":32120,"lesions":32735}
    o={"full":{NAMES[z]:counts(official[z]) for z in NAMES},
        "clean_of_flagged":{NAMES[z]:counts(clean[z]) for z in NAMES},
        "removed_annotation_rows_by_fold":{NAMES[z]:sum(noisy[z].values()) for z in NAMES},
        "archive_full":counts(total),
        "archive_numeric_patient_identifier_maximum":max(folds),
        "missing_indices_in_inclusive_index_range":max(folds)-min(folds)+1-len(folds)}
    assert o["full"]["test"]["slices"]==4831 and o["clean_of_flagged"]["test"]["slices"]==4817
    assert o["full"]["test"]["lesions"]==4927 and o["clean_of_flagged"]["test"]["lesions"]==4912

    # Inspect pickle opcodes: no pickle deserialization or execution.
    source_intervals=collections.defaultdict(list)
    for op,arg,_ in pickletools.genops((d/"manual-1k.pkl").read_bytes()):
        if not isinstance(arg,str):
            continue
        if arg in {"test","val"}:
            phase=arg
        elif (m:=re.fullmatch(r"(\d+)_(\d+)_(\d+)_(\d+)-(\d+)",arg)):
            source_intervals[phase].append(tuple(map(int,m.groups())))
    man={}
    manual_p={z:{k[0] for k in v} for z,v in source_intervals.items()}
    assert len(manual_p["val"] & manual_p["test"]) == 0
    os3=set(roll(official[3],3))
    assert len(source_intervals["val"])==200 and len(source_intervals["test"])==800
    for z,v in source_intervals.items():
        passing=sum(folds.get(k[0])==3 and k[:3] in os3 for k in v)
        assert passing==len(v)
        intervals={(x[:3],i) for x in v for i in range(x[3],x[4]+1)}
        man[z]={"subvolumes":len(v),"different_patients":len(manual_p[z]),
                "subvolumes_joined_to_official_test_patient_and_series":passing,
                "inclusive_slice_occurrences":sum(x[4]-x[3]+1 for x in v),
                "unique_series_slice_keys_in_ranges":len(intervals)}

    union={}
    union_s={}
    union_fold={}
    utotal=C()
    with zipfile.ZipFile(d/"enriched.zip") as zf:
        for z,name in {1:"train",2:"val",3:"test"}.items():
            f="DeepLesionDataFromMSKCC/Union0614_"+name+".json"
            with zf.open(f) as stream:
                dataset=json.load(stream)
            source={x["id"]:key(x["file_name"]) for x in dataset["images"]}
            assert len(source)==len(dataset["images"])==len(set(source.values()))
            s=set(source.values())
            assert all(folds.get(k[0])==z for k in s) and set(official[z])<=s
            assert set(roll(official[z],3))=={k[:3] for k in s}
            m=C(source[x["image_id"]] for x in dataset["annotations"])
            assert s==set(m) and len({x["id"] for x in dataset["annotations"]})==len(dataset["annotations"])
            union[NAMES[z]]={**counts(m),"matched_original_key_slices":len(set(official[z])&s),
                            "reference_key_slices_with_fewer_boxes":sum(m[k]<n for k,n in official[z].items()),
                            "noise_flag_count":sum(x["noisy"] for x in dataset["annotations"])}
            union_s[z]=s
            union_fold[z]=set(roll(m,1))
            utotal+=m
    assert sum(utotal.values())==54510 and set(total)<=set(utotal)
    assert sum(v>utotal[k] for k,v in total.items())==9
    assert not any(union_fold[i]&union_fold[j] for i,j in itertools.combinations(NAMES,2))

    thresholds={}
    for unit,label in [(1,"patient"),(2,"patient_study"),(3,"patient_study_series")]:
        a=roll(total,unit)
        b=roll(utotal,unit)
        E={k for k in a if a[k]>30}
        I={k for k in E if b[k]>a[k]}
        U={k for k in b if b[k]>30 and b[k]>a[k]}
        thresholds[label]={"original_gt30_keys":len(E),
              "original_gt30_maximum_boxes_in_a_key":max(a.values()),
              "original_gt30_keys_enlarged_in_union":len(I),
              "original_gt30_keys_box_increase":sum(b[k]-a[k] for k in I),
              "union_gt30_keys_enlarged_over_original":len(U),
              "union_gt30_patients_with_enlarged_keys":len({k[0] for k in U})}
    assert thresholds["patient"]["original_gt30_keys"]==163
    assert thresholds["patient"]["original_gt30_keys_enlarged_in_union"]==132
    assert thresholds["patient"]["original_gt30_keys_box_increase"]==1606
    assert thresholds["patient_study"]["original_gt30_maximum_boxes_in_a_key"]==28
    return {"original_DL":o,"UnionDL":union,"UnionDL_total":counts(utotal),
            "UnionDL_patient_fold_crossings":0,"manual_1k":man,
            "manual_1k_cross_internal_patient_overlap":0,
            "DL_Union_patient_and_series_threshold_tests":thresholds}

def pg(p,lo=None,hi=None):
    opt=[] if lo is None else ["-f",str(lo),"-l",str(hi or lo)]
    return subprocess.check_output(["pdftotext","-layout",*opt,str(p),"-"],text=True)

def ocr(p,page):
    # Render in memory; no medical records or image output from this function.
    png=subprocess.check_output(["pdftoppm","-png","-r","160","-f",str(page),
                                  "-l",str(page),"-singlefile",str(p)])
    return subprocess.check_output(["tesseract","stdin","stdout","-l","eng"],
                                  input=png,stderr=subprocess.DEVNULL,
                                  env={**os.environ,"OMP_THREAD_LIMIT":"1"},timeout=40).decode()

def short(s):
    return " ".join(s.split()).lower()

def article_audit(d):
    p=ocr(d/"cmsj.pdf",3)
    context=short(p)
    # The 216/36/187 evidence is verified in the scanned Methods page.
    for pattern in [
        r"consists of 216 low-?\s*dose helical ct scans",
        r"chosen 36 separate scans to fine[- ]tune the model",
        r"187 low-?\s*dose helical ct scans from nlst formed the final test",
        r"selected 188 consecutive plain chest",
        r"164 plain chest and upper abdomen ct scans from ufh",
    ]:
        assert re.search(pattern, context),pattern
    q=short(ocr(d/"cmsj.pdf",4))
    for token in ("197","143","97","171","227","158","329"):
        assert re.search(r"\b"+token+r"\b",q),token
    pool,fit,test=216,36,187
    lo=max(0,fit+test-pool)
    hi=min(fit,test)
    assert lo==7
    a={"NLST_pool_scans_stated":pool,"NLST_separate_scans_stated_for_model_fine_tuning":fit,
      "NLST_final_test_scans_stated":test,
      "same_pool_unique_scan_intersection_range":[lo,hi],
      "same_pool_max_test_scans_disjoint_from_tune":pool-fit,
      "same_pool_test_overlap_fraction_bound":[lo/test,hi/test],
      "minimum_combined_pool_for_disjoint_counts":test+fit,
      "NLST_extra_pool_required_if_disjoint_and_no_other_exclusions":lo,
      "UFH_outer_pool":188,"UFH_final_test":164,
      "external_TP_FP_FN":[197,143,97],
      "external_PPV_and_sensitivity":[197/(197+143),197/(197+97)],
      "internal_TP_FP_FN":[171,56,158],
      "internal_PPV_and_sensitivity":[171/(171+56),171/(171+158)]}
    cj=pg(d/"cjig.pdf",8,11)
    assert re.search(r"4\s*427\s*名患者.{0,60}?10\s*594\s*个病\s*例.{0,60}?32\s*120\s*个病变标注",short(cj))
    assert "3DCE" in cj
    v=pg(d/"3dce-original.pdf")
    assert re.search(r"4,912 lesions from 4,817 images",v)
    assert re.search(r"3DCE, 27 slices\s+62\.48\s+73\.37\s+80\.70\s+85\.65",v)
    assert re.search(r"3DCE[^0-9]+(?:Yan[^)]+\))?\s+62\.\s*48\s+73\.\s*37\s+80\.\s*7\s+85\.\s*65",cj)
    u=pg(d/"mulan.pdf")
    assert all(x in u for x in ("1.7088", "84.24", "1.4260", "1.9687", "86.12", "GT bounding-boxes"))
    at=pg(d/"auto.pdf")
    assert "4, 459 patients" in at and "500 images are randomly selected from 200 patients as a test set" in short(at)
    return {"CMSJ_ULDor":a,"CJIG_reference_audit":{
              "stated_NIH_scan_studies_described_as_cases":10594,
              "stated_NIH_unique_slices_described_as_lesion_annotations":32120,
              "NIH_source_lesion_rows":32735,"rows_difference":32735-32120,
              "3DCE_CJIG_and_2018_post_release_table_sensitivities":[62.48,73.37,80.70,85.65],
              "MULAN_no_score_refinement_table1_original":[84.24,1.4260,1.9687],
              "Auto_RECIST_1_71_trace_to_MULAN_secondary_table_value_mm":1.7088,
              "Auto_RECIST_own_stated_test_images":500,"Auto_RECIST_own_stated_test_patients":200,
              "Auto_RECIST_own_unit":"original image pixels",
              "Auto_RECIST_original_stated_patient_count":4459}}

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--input-dir",type=Path,default=Path("input"))
    parser.add_argument("--fetch",action="store_true")
    a=parser.parse_args()
    d=a.input_dir
    if a.fetch:
        d.mkdir(parents=True,exist_ok=True)
        for name,uri in SOURCES.items():
            if not (d/name).exists():
                get(uri,d/name)
    result={**article_audit(d),**ref_audit(d),"input_urls":SOURCES,
            "input_SHA256":{name:h(d/name) for name in SOURCES}}
    print(json.dumps(result,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
