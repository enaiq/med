#!/usr/bin/env python3
"""Audit Wuhan BUSI-WHU release. Download official publication workbook and author
dataset manifests; compute only aggregate counts, never output individual keys."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
import json,re,zipfile
from pathlib import PurePosixPath
from urllib.request import Request,urlopen
import openpyxl

WB="https://raw.githubusercontent.com/huangjin520/EMGANet/main/Dataset/BUSI_WHU/BUSI-WHU_information.xlsx"
HF="https://huggingface.co/api/datasets/huangjin520/busi-whu-seg"
MROOT="https://data.mendeley.com/public-files/datasets/k6cpmwybk3/files/"
ARCH=MROOT+"5aa18322-e19e-4779-8392-e621ec660f79/file_downloaded"
INFO=MROOT+"6f13c484-94e1-4378-bc73-293a68671948/file_downloaded"
KAG="https://www.kaggle.com/api/v1/datasets/download/orvile/busi-whu-breast-cancer-ultrasound-image-dataset"
SHAFI="https://www.kaggle.com/api/v1/datasets/download/shafi09/busi-whu"
SPLITS=("train","validation","test")
FIELDS=("images","masks")
def get(u):
    with urlopen(Request(u,headers={"User-Agent":"Mozilla/5.0","Accept":"*/*"}),timeout=30) as f:
        return f.read()
def norm(x):
    q=PurePosixPath(str(x).replace("\\","/")).stem.lower().strip()
    return re.sub(r"_mask$","",q)
def digest(b,u):
    return {"url":u,"byte_length":len(b),"sha256":sha256(b).hexdigest()}

def zip_indexes(raw):
    with zipfile.ZipFile(BytesIO(raw)) as z:
        raw_ix={norm(n):sha256(z.read(n)).hexdigest() for n in z.namelist()
                if n.lower().endswith(".bmp") and "/img/" in n.lower() and "_anno" not in n.lower()}
        if not raw_ix:
            raw_ix={norm(n):sha256(z.read(n)).hexdigest() for n in z.namelist()
                if n.lower().endswith(".bmp") and "_anno" not in n.lower() and "/gt/" not in n.lower()}
        return raw_ix

def separate_table(w):
    w=openpyxl.load_workbook(BytesIO(w),read_only=True,data_only=True)
    rows=w.worksheets[0].values
    h=next(rows)
    return h,list(rows)

def make_db(content):
    header,rows=separate_table(content)
    normalized=[str(t).lower().strip() for t in header]
    case_j=normalized.index("patient_index"); image_j=normalized.index("img_names")
    pathology_j=next(n for n,t in enumerate(header) if isinstance(t,str) and "Benign(0)" in t)
    db={}
    for row in rows:
        if not row[image_j]:
            continue
        key=norm(row[image_j])
        assert key not in db, "repeated workbook image basename"
        db[key]=(row[case_j],int(row[pathology_j]))
    return db

def scope(assign,db):
    seen=defaultdict(set)
    grouped=defaultdict(Counter)
    for s,m in assign.items():
        for orig in m:
            if orig in db:
                seen[db[orig][0]].add(s)
                grouped[s][db[orig][0]]+=1
    pairs={}
    for i,x in enumerate(SPLITS):
        for y in SPLITS[i+1:]:
            gg=grouped[x].keys()&grouped[y].keys()
            pairs[x+"__"+y]={"case_count":len(gg),"images_in_"+x:sum(grouped[x][g] for g in gg),
                             "images_in_"+y:sum(grouped[y][g] for g in gg)}
    return {"matched_names_by_split":{s:sum(v.values()) for s,v in grouped.items()},
            "physical_patient_counts_by_split":{s:len(v) for s,v in grouped.items()},
            "pairwise_case_scope":pairs,"cases_in_three":sum(len(z)==3 for z in seen.values()),
            "test_total_images_after_excluding_all_dev_patients":sum(n for g,n in grouped["test"].items() if seen[g]=={"test"}),
            "test_images_remain_pathology":dict(Counter(str(db[k][1]) for k in assign["test"] if k in db and seen[db[k][0]]=={"test"})),
            "test_patients_exclusive_to_evaluation":sum(z=={"test"} for z in seen.values())}

def main():
    root=HF+"/revision/main"
    rev=json.loads(get(root))["sha"]
    urls={"workbook":WB, "version3_official_archive":ARCH, "version3_official_workbook":INFO, "orvile_reorganized":KAG, **{split+"/"+f:HF+"/tree/"+rev+"/"+split+"/"+f+"?recursive=false&expand=false"
                           for split in SPLITS for f in FIELDS}}
    with ThreadPoolExecutor(max_workers=len(urls)) as pool:
        raw=dict(zip(urls,pool.map(get,urls.values())))
    db=make_db(raw["workbook"])
    orig=make_db(raw["version3_official_workbook"])
    assert sha256(raw["version3_official_archive"]).hexdigest()=="5d10c0bb931666e9cff48db9161febc0ec0c74e4b611c2edcbb9726f6d9d74cc"
    assert sha256(raw["version3_official_workbook"]).hexdigest()=="14f6bb5332036218e4c59d119d12ea67281b0a4d1373668d35530763f9121d44"
    originals=zip_indexes(raw["version3_official_archive"])
    oi=defaultdict(set)
    for k,d in originals.items():
        oi[d].add(k)
    kaz=zipfile.ZipFile(BytesIO(raw["orvile_reorganized"]))
    ks={"train":set(),"validation":set(),"test":set()}
    ksame=0
    kp=Counter()
    for name in kaz.namelist():
        ps=PurePosixPath(name).parts
        if "gt" in ps or not name.lower().endswith(".bmp"):
            continue
        k=norm(name)
        sa={"train":"train","val":"validation","validation":"validation","valid":"validation","test":"test"}[ps[0]]
        ks[sa].add(k)
        kp[sa]+=1
        if originals.get(k)==sha256(kaz.read(name)).hexdigest():
            ksame+=1
    released={s:{f:{norm(q["path"]):q["lfs"]["oid"] if "lfs" in q else q["oid"]
                   for q in json.loads(raw[s+"/"+f]) if q["type"]=="file"} for f in FIELDS} for s in SPLITS}
    by_digest={s:{next(iter(oi[v])) for v in released[s]["images"].values() if len(oi[v])==1} for s in SPLITS}
    agreement=Counter()
    for s in SPLITS:
        for f,d in released[s]["images"].items():
            if len(oi[d])==1:
                oid=next(iter(oi[d]))
                if oid in orig:
                    agreement[f.split("_")[0]+"_v3_"+str(orig[oid][1])]+=1
    source_case=defaultdict(list)
    for g,y in db.values():
        source_case[g].append(y)
    roles={}
    for s in SPLITS:
        iq,mq=set(released[s]["images"]),set(released[s]["masks"])
        roles[s]={"images":len(iq),"masks":len(mq),"image_mask_pairs_by_normalized_name":len(iq&mq),
                  "literal_renamed_image_names_in_original_workbook":len(iq&orig.keys()),
                  "folder_label_counts":dict(Counter(i.split("_",1)[0] for i in iq))}
    checksum_controls={}
    for i,s in enumerate(SPLITS):
        for t in SPLITS[i+1:]:
            checksum_controls[s+"__"+t]={
                "identical_image_sha256":len(set(released[s]["images"].values())&set(released[t]["images"].values())),
                "identical_mask_sha256":len(set(released[s]["masks"].values())&set(released[t]["masks"].values()))}
    out={"version3_patient_xlsx":{"n_images":len(orig),"n_patients":len({g for g,y in orig.values()}),
                    "labels_by_image":dict(Counter(str(y) for g,y in orig.values())),
                    "same_image_names_as_author_repository":len(db.keys()&orig.keys()),
                    "changes_in_0_1_label_for_common_name":sum(orig[k][1]!=db[k][1] for k in db.keys()&orig.keys()),
                    "changes_in_case_id_for_common_name":sum(orig[k][0]!=db[k][0] for k in db.keys()&orig.keys())},
         "version3_original_image_archive":{"images":len(originals),"workbook_file_name_overlap":len(originals.keys()&orig.keys()),
                    "distinct_image_blobs":len(oi)},
         "author_hf_exact_digest_bridge":{"unique_images_matched_by_split":{s:len(v) for s,v in by_digest.items()},
                    "label_cross_tab_for_matching_files":dict(agreement),"patient_scope":scope(by_digest,orig)},
         "orvile_reorganized":{"raw_file_count_by_split":dict(kp),"exact_byte_matches_by_name_with_v3":ksame,
                    "patient_scope":scope(ks,orig)},
         "sources":{k:digest(raw[k],u) for k,u in urls.items()},
         "release_commit":rev,
         "emganet_git_workbook":{"images":len(db),"patients":len(source_case),"class_by_image":dict(Counter(str(y) for _,y in db.values())),
                                "class_by_patient":dict(Counter("mixed" if len(set(v))>1 else str(v[0]) for v in source_case.values())),
                                "images_per_patient":dict(Counter(len(v) for v in source_case.values()))},
         "hf_release_unit_counts":roles,"hf_byte_repeat_positive_control":checksum_controls}
    print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))
if __name__=="__main__": main()
