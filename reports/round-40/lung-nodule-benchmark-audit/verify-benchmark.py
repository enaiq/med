#!/usr/bin/env python3
"""Audit public LUNA16 / LIDC-IDRI annotations and scan/participant folds.

Only aggregate results are emitted. No images are required.
"""
import argparse
import collections as C
import concurrent.futures as F
import csv
import hashlib
import json
import math
import re
import shutil
import urllib.request
import xml.etree.ElementTree as E
import zipfile
from pathlib import Path, PurePosixPath

import xlrd

LUNA_PIN = "fb396557c4e23feaf9c432cea7fc8426214648fb"
LIDC_PIN = "6ddf7cab582ee2f9da278f996f3bc9c1940f57b2"
HF = "https://huggingface.co"
LUNA = f"{HF}/datasets/MedOtter/LUNA16/resolve/{LUNA_PIN}"
LIDC = f"{HF}/datasets/MedOtter/LIDC-IDRI/resolve/{LIDC_PIN}"
TCIA = "https://www.cancerimagingarchive.net/wp-content/uploads"
URL = {
    "lidc-series.json": "https://services.cancerimagingarchive.net/nbia-api/services/v1/getSeries?Collection=LIDC-IDRI&Modality=CT&format=json",
    "lidc-xml.zip": f"{TCIA}/LIDC-XML-only.zip",
    "tcia-diag.xls": f"{TCIA}/tcia-diagnosis-data-2012-04-20.xls",
    "luna-cand.csv": f"{LUNA}/candidates.csv",
    "luna-cand2.csv": f"{LUNA}/candidates_V2.csv",
    "luna-annot.csv": f"{LUNA}/annotations.csv",
    "medotter-scans.csv": f"{LIDC}/scans.csv",
    **{f"subset{k}.json":f"{HF}/api/datasets/MedOtter/LUNA16/tree/{LUNA_PIN}/subset{k}?limit=250" for k in range(10)},
}
# Challenge Zenodo metadata MD5 records version provenance only, not patient identity.
MD5 = {"luna-cand.csv":"2493fb3a766f71a7e1c6591d45191215",
       "luna-cand2.csv":"eaef417c9e202327405f838f0e8bf7ac",
       "luna-annot.csv":"f4404df491aee6445a4485061bfdffdd"}
def digest(path,name):
    with path.open("rb") as f:return hashlib.file_digest(f,name).hexdigest()
def download(folder,item):
    name,url=item
    f=folder/name
    if f.exists():return
    temp=folder/(name+".part")
    req=urllib.request.Request(url,headers={"User-Agent":"Mozilla/5.0"})
    with urllib.request.urlopen(req,timeout=150) as r,temp.open("wb") as out:shutil.copyfileobj(r,out)
    temp.replace(f)
def records(path):
    with path.open(newline="",encoding="utf-8-sig") as f: return list(csv.DictReader(f))
def xml_match(path):
    vals=C.defaultdict(set)
    per_file=0
    with zipfile.ZipFile(path) as z:
        for n in z.namelist():
            q=PurePosixPath(n)
            if q.suffix.lower()!=".xml" or q.name.startswith(".") or "__MACOSX" in q.parts: continue
            root=E.fromstring(z.read(n))
            series={e.text for e in root.iter() if e.tag.split("}")[-1] =="SeriesInstanceUid"}
            if not series:continue
            assert len(series)==1
            rr=[e.text for e in root.iter() if e.tag.split("}")[-1]=="malignancy"]
            vals[next(iter(series))].add(len(rr))
            per_file+=1
    return vals,per_file
def cnt_set(by_uid,tcia):
    return {"series":len(by_uid),"patients":len({tcia[k]["PatientID"] for k in by_uid}),"rows":sum(by_uid.values())}
def candidates(path):
    out={"0":C.Counter(),"1":C.Counter()}
    pos=C.defaultdict(list)
    with path.open(newline="",encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            t=r["class"].strip(); u=r["seriesuid"].strip()
            out[t][u]+=1
            if t=="1":pos[u].append(tuple(float(r[k]) for k in ("coordX","coordY","coordZ")))
    return out,pos
def fold_map(folder):
    all_u={}
    for k in range(10):
        raw=json.loads((folder/f"subset{k}.json").read_bytes())
        rows={PurePosixPath(r["path"]).stem for r in raw if r["path"].endswith(".mhd")}
        binary={PurePosixPath(r["path"]).stem for r in raw if r["path"].endswith(".raw")}
        assert rows==binary and len(rows)==(89 if k<8 else 88)
        for u in rows:
            assert u not in all_u
            all_u[u]=k
    return all_u
def stats(folder):
    src={n:{"url":u,"bytes":(folder/n).stat().st_size,"sha256":digest(folder/n,"sha256")} for n,u in URL.items()}
    for n,h in MD5.items():
        assert digest(folder/n,"md5")==h,(n,"version check")
        src[n]["pinned_unzipped_mirror_md5" if n=="luna-cand2.csv" else "published_Zenodo_md5_verified"]=h
    raw=json.loads((folder/"lidc-series.json").read_bytes())
    tcia={r["SeriesInstanceUID"]:r for r in raw}
    assert len(raw)==len(tcia)==1018
    donor=lambda s:tcia[s]["PatientID"]
    folders=fold_map(folder)
    assert len(folders)==888 and folders.keys()<=tcia.keys()
    m={r["series_uid"]:r for r in records(folder/"medotter-scans.csv")}
    assert m.keys()==tcia.keys() and all(r["patient_id"]==donor(s) for s,r in m.items())
    assert {s:int(r["luna16_subset"][-1]) for s,r in m.items() if r["luna16_subset"]}==folders

    groups=C.defaultdict(list);parent=C.defaultdict(list)
    for s in tcia:
        parent[donor(s)].append(s)
        if s in folders:groups[donor(s)].append(s)
    repeated=[p for p,ss in groups.items() if len(ss)>1]
    cross=[p for p in repeated if len({folders[s] for s in groups[p]})>1]
    assert len(groups)==887 and len(repeated)==len(cross)==1 and len(parent)==1010
    assert sum(len(x)>1 for x in parent.values())==8
    ann=records(folder/"luna-annot.csv")
    a=C.Counter(x["seriesuid"] for x in ann)
    regions=C.defaultdict(list)
    for r in ann:
        regions[r["seriesuid"]].append((tuple(float(r[k]) for k in ("coordX","coordY","coordZ")),float(r["diameter_mm"])))
    assert len(ann)==1186 and a.keys()<=folders.keys()
    wb=xlrd.open_workbook(str(folder/"tcia-diag.xls")).sheet_by_index(0)
    assert "0=Unknown" in wb.cell_value(0,1) and "2 = biopsy" in wb.cell_value(0,2)
    assert "4 = progression or response" in wb.cell_value(0,5)
    clinical={v[0].strip():v for v in (wb.row_values(i) for i in range(1,wb.nrows)) if re.fullmatch("LIDC-IDRI-\\d+",str(v[0]).strip())}
    assert len(clinical)==157 and clinical.keys()<=parent.keys()
    # Generously credit every challenge candidate in a patient with any method 2/3 malignant diagnosis at either worksheet level.
    # This is an upper bound on publicly linkable histology, not a nodule-level outcome adjudication.
    def any_diagnosis(p,codes,methods):
        row=clinical.get(p)
        return bool(row and any(row[i] in codes and row[i+1] in methods for i in (1,4,6,8,10,12)))
    fn_stats={}
    cand_out={}
    for label,n in [("v1","luna-cand.csv"),("v2","luna-cand2.csv")]:
        ct,pos=candidates(folder/n); cand_out[label]=ct
        assert ct["0"].keys()|ct["1"].keys()==folders.keys()
        stat={}
        for k in ("0","1"):
            cc=ct[k]
            stat[k]={"all":cnt_set(cc,tcia),"any_public_diagnosis_sheet_record":cnt_set({s:v for s,v in cc.items() if donor(s) in clinical},tcia),
                     "broad_public_histologic_malignancy_donor_upper":cnt_set({s:v for s,v in cc.items() if any_diagnosis(donor(s),(2,3),(2,3))},tcia),
                     "broad_public_histologic_benign_donor_upper":cnt_set({s:v for s,v in cc.items() if any_diagnosis(donor(s),(1,),(2,3))},tcia)}
        seen=set()
        for u,points in pos.items():
            for p in points:
                seen.update((u,j) for j,(c,d) in enumerate(regions[u]) if math.dist(p,c)<d/2)
        stat["distinct_challenge_reference_nodules_reached_by_positives_at_half_diameter"]=len(seen)
        stat["published_BMC_250_positive_sample_minimum_without_public_histologic_malignancy_donor_candidate_match"]=max(0,250-stat["1"]["broad_public_histologic_malignancy_donor_upper"]["rows"])
        fn_stats[label]=stat
    repeat_rows=[]
    tested=set()
    for p in cross:
        for s in groups[p]:
            k=folders[s]; tested.add(s)
            repeat_rows.append({"test_fold":k,"other_scan_source_fold":next(folders[t] for t in groups[p] if t!=s),
                                "scan_slices_TCiA":tcia[s]["ImageCount"],"reference_nodules":a[s],
                                "v1_candidates":{"0":cand_out["v1"]["0"][s],"1":cand_out["v1"]["1"][s]},
                                "v2_candidates":{"0":cand_out["v2"]["0"][s],"1":cand_out["v2"]["1"][s]},
                                "held_out_fold_reference_nodules":sum(a[t] for t,f in folders.items() if f==k),
                                "held_out_fold_scans":sum(f==k for f in folders.values())})
        assert len({tcia[s]["StudyInstanceUID"] for s in groups[p]})==2
    pair_nodules=sum(a[s] for s in tested)
    xml,xml_files=xml_match(folder/"lidc-xml.zip")
    assert xml.keys()==tcia.keys()
    ftab={}
    for k in range(10):
        ss={s for s,f in folders.items() if f==k}
        ct=cand_out["v2"]
        ftab[str(k)]={"scans":len(ss),"public_reference_lesions":sum(a[s] for s in ss),
                      "v2_positive_candidates":sum(ct["1"][s] for s in ss),"v2_negative_candidates":sum(ct["0"][s] for s in ss)}
    return {"sources":src,"lidc":{"CT_scans":len(tcia),"CT_patients":len(parent),"public_diagnosis_sheet_patients":len(clinical),"multiple_timepoint_patients":sum(len(ss)>1 for ss in parent.values()),"XML_records_with_CT_UID":xml_files,"unique_CT_UIDs_from_XML":len(xml),
                                  "LUNA_CT_source_series_with_at_least_one_XML_malignancy_rating":sum(any(xml[s]) for s in folders)},
            "luna":{"folds":ftab,"CT_scans":len(folders),"unique_patients":len(groups),"all_UIDs_exact_TCIA_match":len(folders),
                    "multiple_timepoint_patient_count":len(repeated),"patients_across_folds":len(cross),"cross_scan_pair":sorted(repeat_rows,key=lambda t:t["test_fold"]),
                    "reference_nodules":len(ann),"scans_with_reference_nodules":len(a),
                    "leave_out_both_duplicate_source_scans":{"CT_scans":len(folders)-len(tested),"reference_nodules":len(ann)-pair_nodules,
                        "maximum_abs_change_at_fixed_threshold_sensitivity":pair_nodules/len(ann)}},
            "candidate_label_audit":fn_stats}
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--source-dir",required=True,type=Path)
    ap.add_argument("--fetch-missing",action="store_true")
    a=ap.parse_args()
    if a.fetch_missing:
        a.source_dir.mkdir(parents=True,exist_ok=True)
        with F.ThreadPoolExecutor(max_workers=5) as pool:list(pool.map(lambda it:download(a.source_dir,it),URL.items()))
    print(json.dumps(stats(a.source_dir),ensure_ascii=False,indent=2,sort_keys=True))
if __name__=="__main__":main()
