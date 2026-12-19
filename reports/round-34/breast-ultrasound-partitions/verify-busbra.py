#!/usr/bin/env python3
"""BUS-BRA archive lineage and official-case data partition audit."""
import argparse,csv,hashlib,io,json,math,re,zipfile
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path,PurePosixPath
from urllib.request import Request,urlopen

BASE="https://zenodo.org/records/"
SOURCES={
 "current":BASE+"8231412/files/BUSBRA.zip?download=1",
 "previous":BASE+"7730709/files/BUSBRA.zip",
}
MD5={"current":"1f8b2be6476d58fc97bfb5e5a1ea9bab", "previous":"94395b21049c12fd8973554ac93f1977"}
def get(item,local):
    if local:
        return Path(local, item+".zip").read_bytes()
    req=Request(SOURCES[item],headers={"User-Agent":"curl/8.14.0","Accept":"*/*"})
    with urlopen(req,timeout=90) as f:
        return f.read()
def load_zip(b,k):
    assert hashlib.md5(b).hexdigest()==MD5[k], (k,"does not match official record")
    return zipfile.ZipFile(io.BytesIO(b)), {"url":SOURCES[k],"bytes":len(b),"md5_publisher":MD5[k],"sha256":hashlib.sha256(b).hexdigest()}
def csv_get(z,fn):
    path=next(s for s in z.namelist() if PurePosixPath(s).name==fn)
    raw=z.read(path)
    r=list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
    return r,{"inner_path":path,"rows":len(r),"bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest()}
def rows_info(rows):
    ids={r["ID"]:r for r in rows}
    assert len(ids)==len(rows)
    by_case=defaultdict(list)
    for i,r in ids.items(): by_case[r["Case"]].append(r)
    labels=Counter("mixed" if len({r["Pathology"] for r in l})>1 else l[0]["Pathology"] for l in by_case.values())
    return ids,by_case,{"n_unique_image_ids":len(ids),"n_case":len(by_case),
        "images_by_case_multiplicity":dict(Counter(str(len(l)) for l in by_case.values())),
        "image_pathology":dict(Counter(r["Pathology"] for r in rows)),"case_pathology":dict(labels),
        "image_id_prefix_matches_case_as_integer":sum(("bus_"+r['Case'].zfill(4))==r['ID'].split('-')[0] for r in rows),
        "unique_image_id_prefix":len({r["ID"].split('-')[0] for r in rows})}
def cases_from_ids(ids,src):
    return {src[i]["Case"] for i in ids}
def summarize_fold(rows,src,fold):
    k=str(fold)
    test={r["ID"] for r in rows if r["kFold"]==k}
    rest={r["ID"] for r in rows}-test
    vcode="valid_"+k
    code_role={q:{r["ID"] for r in rows if r[vcode]==q} for q in ("0","1")}
    test_markers=Counter(r[vcode] for r in rows if r["ID"] in test)
    buckets={q:{r["ID"] for r in rows if r["ID"] in rest and r[vcode]==q} for q in sorted({r[vcode] for r in rows})}
    buckets={q:v for q,v in buckets.items() if v}
    joined={"test":test,**buckets}
    cj={k:cases_from_ids(v,src) for k,v in joined.items()}
    rcases=cases_from_ids(rest,src)
    return {"fold":fold,"status_buckets_not_in_test":
            {q:{"images":len(v),"cases":len(cj[q]),"pathology":dict(Counter(src[i]["Pathology"] for i in v))} for q,v in buckets.items()},
            "test":{"images":len(test),"cases":len(cj["test"]),"pathology":dict(Counter(src[i]["Pathology"] for i in test))},
            "actual_MATLAB_filter_without_manually_excluding_test":{"test_marker_values":dict(test_markers),
                  "test_image_ids_also_selected_by_train_eq_1":len(test&code_role["1"]),
                  "test_image_ids_also_selected_by_validation_eq_0":len(test&code_role["0"])},
            "validation_images_by_code0_whose_case_also_in_code1":sum(src[q]["Case"] in cj.get("1",set()) for q in joined.get("0",set())),
            "patient_overlaps":{a+"__"+b:len(cj[a]&cj[b]) for j,a in enumerate(joined) for b in tuple(joined)[j+1:]},
            "n_test_cases_in_union_of_remaining_rows":len(cj["test"]&cases_from_ids(rest,src)),
            "n_test_images_with_case_in_remaining_rows":sum(src[i]["Case"] in rcases for i in test)}
def file_map(z,group):
    return {PurePosixPath(n).name:hashlib.sha256(z.read(n)).hexdigest() for n in z.namelist() if "/"+group+"/" in n and n.lower().endswith(".png")}
def no_alloc(n,skip,m):
    if n-skip<m:return 0
    return math.prod((n-skip-i)/(n-i) for i in range(m))
def expected(g,totals,fractions):
    exp=0.;exp_img=0.;n_test=0;more=0.
    for label,n in totals.items():
        tr=round(n*fractions[0]); va=round(n*fractions[1]); te=n-tr-va
        n_test+=te
        for size in g[label]:
            exp+=1-no_alloc(n,tr,size)-no_alloc(n,te,size)+no_alloc(n,tr+te,size)
            more+=1-(no_alloc(n,n-tr,size)+no_alloc(n,n-va,size)+no_alloc(n,n-te,size) if va else
                      no_alloc(n,n-tr,size)+no_alloc(n,n-te,size))
            exp_img+=size*te/n*(1-no_alloc(n-1,tr,size-1))
    return {"expected_patients_in_both_train_and_test":exp,"expected_patients_in_two_or_more_partitions":more,
            "expected_test_images_with_same_case_in_training":exp_img,
            "expected_share_of_test_images_with_same_case_in_training":exp_img/n_test,"test_image_count":n_test}
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",help="use current.zip and previous.zip obtained from the exact URLs")
    arg=p.parse_args()
    with ThreadPoolExecutor(max_workers=2) as p:
        r=dict(zip(SOURCES,p.map(lambda k:get(k,arg.source_dir),SOURCES)))
    z,s=load_zip(r["current"],"current"); o,so=load_zip(r["previous"],"previous")
    cur,cfile=csv_get(z,"bus_data.csv"); prev,pfile=csv_get(o,"bus_data.csv")
    ids,by_case,nums=rows_info(cur); oi,ob,nums_old=rows_info(prev)
    shared=ids.keys()&oi.keys()
    methods={}
    for i in (5,10):
        rows,inner=csv_get(z,f"{i}-fold-cv.csv")
        assert set(ids)=={r["ID"] for r in rows}
        assert all(ids[r["ID"]]["Pathology"]==r["Pathology"] for r in rows)
        by_role=[summarize_fold(rows,ids,j) for j in range(1,i+1)]
        methods[str(i)]={"inner_file":inner,"fold_metrics":by_role,
             "row_order_same_as_bus_data":all(r["ID"]==o["ID"] for r,o in zip(rows,cur)),
             "outer_assignment_matches_older_KP_rows":sum(r["kFold"]==oi[r["ID"]]["K"+str(i)+"P"] for r in rows)}
    prev_fold={}
    for key in ("HOB","K5B","K10B","HOP","K5P","K10P"):
        x=defaultdict(set)
        for i,r in oi.items(): x[r[key]].add(i)
        pset={k:cases_from_ids(v,oi) for k,v in x.items()}
        ctr=Counter(c for q in pset.values() for c in q)
        prev_fold[key]={"unique_reported_categories":sorted(x),"counts_by_category":{j:len(w) for j,w in x.items()},
                        "cases_in_more_than_one_category":sum(i>1 for i in ctr.values())}
    variants={}
    for k in ("Images","Masks"):
        a,b=file_map(z,k),file_map(o,k)
        variants[k]={"files_current":len(a),"files_previous":len(b),"common_names":len(a.keys()&b.keys()),
                     "common_names_equal_bytes":sum(a[i]==b[i] for i in a.keys()&b.keys()),
                     "exact_content_digest_intersection":len(set(a.values())&set(b.values())),
                     "current_internal_duplicate_groups_excess_entries":len(a)-len(set(a.values()))}
    gids=defaultdict(list)
    for l in by_case.values():
        assert len({x["Pathology"] for x in l})==1
        gids[l[0]["Pathology"]].append(len(l))
    info={"exact_current_archive":s,"exact_previous_archive":so,
          "bus_data_current_csv":cfile,"bus_data_previous_csv":pfile,
          "current_row_units":nums,"previous_row_units":nums_old,
          "same_image_id_between_releases":len(shared),
          "shared_ids_changed_by_common_metadata_field":{k:sum(ids[i][k]!=oi[i][k] for i in shared) for k in ids[cur[0]["ID"]]},
          "same_named_images_and_masks":variants,"official_current_folds":methods,"previous_partition_columns":prev_fold,
          "conditional_random_image_stratified_baselines":{"70_10_20":expected(gids,nums["image_pathology"],(.70,.10)),
                  "85_15_train_validation_treated_as_train_test":expected(gids,nums["image_pathology"],(.85,0.0))}}
    print(json.dumps(info,sort_keys=True,indent=2,ensure_ascii=False))
if __name__=="__main__": main()
