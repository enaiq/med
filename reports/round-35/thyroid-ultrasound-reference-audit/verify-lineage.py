#!/usr/bin/env python3
"""Public thyroid ultrasound archive lineage; prints aggregate counts only."""
import argparse,csv,hashlib,io,json,math,re,zipfile
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path,PurePosixPath
from urllib.request import Request,urlopen
from xml.etree import ElementTree as ET
import numpy as np
from PIL import Image
U={
 "competition_team_demo":"https://drive.usercontent.google.com/download?id=1wwlsEhwfSyvQsJBRjeDLhUjqZh8eaH2R&export=download&confirm=t",
 "trfe_bundle":"https://drive.usercontent.google.com/download?id=1reHyY5eTZ5uePXMVMzFOq5j3eFOSp50F&export=download&confirm=t",
 "kaggle_processed":"https://www.kaggle.com/api/v1/datasets/download/eiraoi/thyroidultrasound",
 "kaggle_cimalab_style_raw":"https://www.kaggle.com/api/v1/datasets/download/dasmehdixtr/ddti-thyroid-ultrasound-images",
}
def get(item,folder):
    if folder:return Path(folder,item+".zip").read_bytes()
    req=Request(U[item],headers={"User-Agent":"Mozilla/5.0","Accept":"*/*"})
    with urlopen(req,timeout=75) as f:return f.read()
def sig(v):return {"bytes":len(v),"sha256":hashlib.sha256(v).hexdigest()}
def zfile(b):return zipfile.ZipFile(io.BytesIO(b))
def zip_group(z,prefix):
    return {PurePosixPath(n).name.lower():n for n in z.namelist() if n.startswith(prefix) and
            n.lower().endswith((".png",".bmp",".jpg",".jpeg",".tif"))}
def zhash(z,h):return {name:sig(z.read(path))["sha256"] for name,path in h.items()}
def occ(z, h):
    out=[]; n_empty=0; shapes=Counter()
    for p in h.values():
        im=np.array(Image.open(io.BytesIO(z.read(p))).convert("L"))
        v=(im>0) if im.max()<=1 else (im>127)
        n_empty+=int(not np.any(v));out.append(float(np.mean(v)));shapes[str(im.shape)]+=1
    return {"n_masks":len(out),"n_empty":n_empty,"n_shapes":len(shapes),
            "foreground_fraction_q05_q25_q50_q75_q95":[float(x) for x in np.quantile(out,[.05,.25,.50,.75,.95])]}
def descendants_nearest_original(z,src_z,raw_names):
    # Compare decoded grayscale before any rescaling, allowing literal panel halves only.
    # This is a lower-bound match and makes no assumption about renumbered filename strings.
    image_code=defaultdict(set)
    def key(p):
        return str((p.height,p.width))+":"+hashlib.sha256(p.tobytes()).hexdigest()
    for n in raw_names:
        with Image.open(io.BytesIO(src_z.read(n))) as p0:
            p=p0.convert("L"); case=PurePosixPath(n).stem.split("_")[0]
            image_code[key(p)].add(case)
            for c in (p.crop((0,0,p.width//2,p.height)),p.crop((p.width//2,0,p.width,p.height))):
                image_code[key(c)].add(case)
    by_case=Counter(); linked={}; amb=0
    ancestry=zip_group(z,"1_or_data/image/")
    for name,n in ancestry.items():
        with Image.open(io.BytesIO(z.read(n))) as p:
            keys=image_code.get(key(p.convert("L")),set())
        if len(keys)==1:
            k=next(iter(keys)); by_case[k]+=1; linked[name]=k
        elif keys:
            amb+=1
    rows=637; train=509; test=64
    def seed_summary(train_rows,test_rows):
        tr={linked[x] for x in train_rows if x in linked}; te=Counter(linked[x] for x in test_rows if x in linked)
        return {"confirmed_test_rows_in_training_case_prefix":sum(te[x] for x in tr),
                "confirmed_case_prefixes_shared_between_train_and_test":len(tr & set(te)),
                "test_rows_with_unambiguous_source_prefix":sum(te.values())}
    def makeseed(keys,s):
        if s=="single_MT19937_three_slices":
            q=np.random.RandomState(42).permutation(rows); ti,vi=q[:train],q[-test:]
        elif s=="two_sklearn_style_split_reseed_42":
            q=np.random.RandomState(42).permutation(rows); a=q[:128]
            ti=q[128:]; vi=a[np.random.RandomState(42).permutation(128)[:test]]
        else:
            q=np.random.default_rng(42).permutation(rows); ti,vi=q[:train],q[-test:]
        return seed_summary([keys[i] for i in ti],[keys[i] for i in vi])
    # Fixed analyst scenario, not inferred author split code.
    orderings={"lexical":sorted(ancestry),"natural":sorted(ancestry,key=lambda v:[int(t) if t.isdigit() else t for t in re.split(r"(\d+)",v)])}
    assert len(ancestry)==rows
    cases={o:{s:makeseed(k,s) for s in ("single_MT19937_three_slices","two_sklearn_style_split_reseed_42",
                                             "single_PCG64_three_slices")} for o,k in orderings.items()}
    ex=sum(g*test/rows*(1-math.comb(rows-1-train,g-1)/math.comb(rows-1,g-1)) for g in by_case.values())
    return {"unscaled_full_or_half_panel_unique_confirmed_rows":len(linked),
            "distinct_case_prefixes_where_confirmed":len(by_case),"case_multiplicity_histogram":dict(Counter(by_case.values())),
            "ambiguous_panel_matches":amb,"random_image_level_8_1_1_illustrative_splits":{
            "train_validation_test_rows":[train,rows-train-test,test],
            "expected_confirmed_test_rows_with_train_sibling_uniform_image_partition":ex,
            "scenarios":cases}}
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--source-dir",help="offline folder with four ZIPs named by the keys printed under sources")
    arg=ap.parse_args()
    with ThreadPoolExecutor(max_workers=4) as e:
        raw=dict(zip(U,e.map(lambda k: get(k,arg.source_dir),U)))
    zz={k:zfile(a) for k,a in raw.items()}
    demo=zz["competition_team_demo"]; trfe=zz["trfe_bundle"];mir=zz["kaggle_processed"];source=zz["kaggle_cimalab_style_raw"]
    nested=trfe.read("Thyroid Dataset/DDTI dataset/DDTI.zip")
    inputs=["1_or_data/image/","1_or_data/mask/","2_preprocessed_data/stage1/p_image/",
            "2_preprocessed_data/stage1/p_mask/","2_preprocessed_data/stage2/p_image/","2_preprocessed_data/stage2/p_mask/"]
    zz1={x:zip_group(demo,x) for x in inputs}
    mirror={}
    for n,s in (("p_image/",inputs[2]),("p_mask/",inputs[3])):
        a,b=zhash(demo,zz1[s]),zhash(mir,zip_group(mir,n))
        match=set(a)&set(b)
        mirror[n]={"team_archive_stage1_names":len(a),"kaggle_names":len(b),"shared_file_names":len(match),
                   "matching_name_and_sha256":sum(a[x]==b[x] for x in match),
                   "shared_content_sha256_count":len(set(a.values())&set(b.values()))}
    tables={}
    for n in ("1_or_data/category.csv","2_preprocessed_data/train.csv"):
        buf=demo.read(n)
        rows=list(csv.DictReader(io.StringIO(buf.decode("utf-8-sig"))))
        tables[n]={"n":len(rows),"preserved_release_binary_demo_cate_counts":dict(Counter(r["CATE"] for r in rows)),
                   **sig(buf),"id_equals_image_keys":set(r["ID"].lower() for r in rows)==set(zz1[inputs[0]])}
    images_by_digest=defaultdict(list)
    for k,v in zhash(demo,zz1[inputs[2]]).items():images_by_digest[v].append(k)
    masks_by_row=zhash(demo,zz1[inputs[3]])
    dup_groups=[g for g in images_by_digest.values() if len(g)>1]
    paired=[]
    for g in dup_groups:
        for i,a in enumerate(g):
         for b in g[i+1:]:
            m,n=(np.asarray(Image.open(io.BytesIO(demo.read(zz1[inputs[3]][k]))).convert("L"))>0 for k in (a,b))
            paired.append({"same_mask_bytes":masks_by_row[a]==masks_by_row[b],
                           "shape":list(m.shape), "binary_mask_xor_pixels":int(np.count_nonzero(m^n)),
                           "binary_mask_foreground_pixels_sorted":sorted([int(m.sum()),int(n.sum())]),
                           "binary_mask_dice":float(2*np.count_nonzero(m&n)/(int(m.sum())+int(n.sum())))})
    duplicate_rows={"identical_image_byte_group_size_histogram":dict(Counter(len(g) for g in dup_groups)),
                    "duplicate_image_groups_containing_distinct_mask_bytes":sum(len({masks_by_row[k] for k in g})>1 for g in dup_groups),
                    "mask_pairwise_aggregate":sorted(paired,key=lambda x:x["binary_mask_xor_pixels"])}
    rr=list(csv.DictReader(io.StringIO(demo.read("1_or_data/category.csv").decode("utf-8-sig"))))
    ss=list(csv.DictReader(io.StringIO(demo.read("2_preprocessed_data/train.csv").decode("utf-8-sig"))))
    q={r["ID"]:r["CATE"] for r in rr}
    count_preserve=sum(q.get(r["ID"])==r["CATE"] for r in ss)
    xml_names=[n for n in source.namelist() if n.lower().endswith(".xml")]
    raw_names=[n for n in source.namelist() if n.lower().endswith((".jpg",".jpeg"))]
    c=Counter(PurePosixPath(n).stem.split("_")[0] for n in raw_names)
    summary={"n_raw_jpg":len(raw_names),"xml_records":len(xml_names),"jpg_distinct_case_prefixes":len(c),
             "jpg_count_by_case_histogram":dict(Counter(c.values())),
             "xml_label_availability":dict(Counter(str(bool((ET.fromstring(source.read(n)).findtext("tirads") or "").strip())) for n in xml_names))}
    gp="Thyroid Dataset/tg3k/";npf="Thyroid Dataset/tn3k/"
    bkeys={n:zip_group(trfe,n) for n in (gp+"thyroid-image/",gp+"thyroid-mask/",npf+"trainval-image/",
                                        npf+"test-image/",npf+"trainval-mask/",npf+"test-mask/")}
    bcount={n:len(v) for n,v in bkeys.items()}
    organs={"TG3K_gland":occ(trfe,bkeys[gp+"thyroid-mask/"]),
            "TN3K_trainval_nodule":occ(trfe,bkeys[npf+"trainval-mask/"]),
            "TN3K_test_nodule":occ(trfe,bkeys[npf+"test-mask/"]),
            "DDTI_demo_stage1_nodule":occ(demo,zz1[inputs[3]])}
    exact_cross={"TG3K_and_TN3K_image_digest_intersection":{
        n:len(set(zhash(trfe,bkeys[gp+"thyroid-image/"]).values()) & set(zhash(trfe,bkeys[npf+n+"-image/"]).values()))
        for n in ["trainval","test"]}}
    warnings={n:sig(demo.read(n)) for n in ("1_or_data/readme.txt","2_preprocessed_data/readme.txt","readme.txt")}
    out={"sources":{n:{"url":U[n],**sig(v)} for n,v in raw.items()},
         "TRFE_nested_DDTI_exact_competition_team_demo":{"identical_archive_bytes":raw["competition_team_demo"]==nested,**sig(nested)},
         "bundle_source_rows":bcount,"foreground_area_controls":organs,"cross_atlas_image_checksum_controls":exact_cross,
         "competition_team_demo_archive":{"six_structure_file_counts":{x:len(y) for x,y in zz1.items()},
              "original_demo_readme_integrity":warnings,
              "demonstration_category_tables":tables,"decoded_stage_metadata_label_matches":count_preserve,
              "team_stage1_vs_eiraoi_version":mirror,"duplicate_stage1_payloads":duplicate_rows},
         "raw_ddti_reference_mirror":summary,
         "unscaled_image_content_match_control":descendants_nearest_original(demo,source,raw_names),
         "mixed_MS_AGUNet_article_numerical_source_reconciliation":{
             "combined_count_from_primary_archives":bcount[gp+"thyroid-image/"]+len(zz1[inputs[0]]),
             "paper_training_test_counts":[2955,1267],"minimum_TG3K_rows_in_1267_holdout_if_no_resampling":1267-len(zz1[inputs[0]]),
             "annotation_source_shares":{"TG3K_gland_fraction":bcount[gp+"thyroid-image/"]/(bcount[gp+"thyroid-image/"]+len(zz1[inputs[0]]))}}}
    print(json.dumps(out,indent=2,sort_keys=True))
if __name__=="__main__": main()
