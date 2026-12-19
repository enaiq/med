#!/usr/bin/env python3
"""Reproduce the published Kaggle file populations and byte-exact original → train transform."""
import argparse, collections as C, concurrent.futures as F, hashlib, io, json, re, shutil, urllib.request, zipfile
from pathlib import Path,PurePosixPath
from typing import NamedTuple
import numpy as np
import cv2
from PIL import Image,JpegImagePlugin

URL={
 "uran-alt.zip":"https://api.kaggle.com/v1/datasets/download/uraninjo/augmented-alzheimer-mri-dataset",
 "uran2-alt.zip":"https://api.kaggle.com/v1/datasets/download/uraninjo/augmented-alzheimer-mri-dataset-v2",
}
LABELS=("MildDemented","ModerateDemented","NonDemented","VeryMildDemented")
EXPECTED=dict(zip(LABELS,[896,64,3200,2240]))
AUG=dict(zip(LABELS,[8960,6464,9600,8960]))
def digest(x):return hashlib.sha256(x).digest()
class File(NamedTuple):
    member:str
    sha:bytes
    jpg_shape:tuple
    jpg_mode:str
def fill(z,version):
    out={}
    for n in z.namelist():
        p=PurePosixPath(n)
        if p.suffix.lower() not in (".jpg",".jpeg",".png"):continue
        assert p.parent.name in LABELS,n
        role=("original" if p.parts[0]=="OriginalDataset" else "aug") if version==1 else ("original" if p.parts[1]=="val" else "aug")
        assert p.parts[0] in ("OriginalDataset","AugmentedAlzheimerDataset") if version==1 else (p.parts[0]=="data" and p.parts[1] in ("train","val"))
        b=z.read(n)
        im=Image.open(io.BytesIO(b))
        k=(role,p.parent.name,p.name)
        assert k not in out
        out[k]=File(n,digest(b),im.size,im.mode)
    return out
def fetch(d,n,u):
    dst=d/n
    if dst.exists():return
    with urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"Mozilla/5.0"}),timeout=180) as r,dst.open("wb") as f:
        shutil.copyfileobj(r,f)
def sha_path(p):
    with p.open("rb") as f:hex=hashlib.file_digest(f,"sha256").hexdigest()
    return {"bytes":p.stat().st_size,"sha256":hex,"url":URL[p.name]}
def counts(k):
    return dict(C.Counter(l for r,l,n in k))
def lookup_bytes(z,f):return z.read(f.member)
def clipped_image(a):
    return cv2.resize(a,(200,190),interpolation=cv2.INTER_LINEAR)[5:185,10:190]
def jpg(a,tables,sampling):
    w=io.BytesIO()
    Image.fromarray(a).convert("RGB").save(w,format="jpeg",qtables=tables,subsampling=sampling)
    return w.getvalue()
def score(folder):
    cv2.setNumThreads(1)
    with zipfile.ZipFile(folder/"uran-alt.zip") as za,zipfile.ZipFile(folder/"uran2-alt.zip") as zb:
        a,b=fill(za,1),fill(zb,2)
        assert a.keys()==b.keys() and len(a)==40384
        equal=sum(a[k][1:]==b[k][1:] for k in a)
        assert equal==len(a)
        orig={k:v for k,v in a.items() if k[0]=="original"}
        aug={k:v for k,v in a.items() if k[0]=="aug"}
        assert counts(orig)==EXPECTED and counts(aug)==AUG
        blackboxes={k:v for k,v in aug.items() if v.jpg_shape==(180,180)}
        assert counts(blackboxes)==EXPECTED
        qtables,sampling=None,None
        by_sha={}
        wrong_colors=0
        for k,v in blackboxes.items():
            buf=lookup_bytes(za,v)
            im=Image.open(io.BytesIO(buf))
            assert im.mode=="RGB"
            if qtables is None:qtables=im.quantization;sampling=JpegImagePlugin.get_sampling(im)
            assert im.quantization==qtables and JpegImagePlugin.get_sampling(im)==sampling
            assert v.sha not in by_sha
            by_sha[v.sha]=k
            x=np.asarray(im)
            wrong_colors+=int(not np.all(x[:,:,0]==x[:,:,1]) or not np.all(x[:,:,0]==x[:,:,2]))
        assert sampling==2
        assert {v.sha for v in orig.values()}.isdisjoint(v.sha for v in aug.values())
        pairs={}
        control=C.Counter()
        def transform(it):
            k,v=it
            assert v.jpg_shape==(176,208) and v.jpg_mode=="L"
            x=np.asarray(Image.open(io.BytesIO(lookup_bytes(za,v))).convert("L"))
            res=cv2.resize(x,(200,190),interpolation=cv2.INTER_LINEAR)
            a0=clipped_image(x)
            a1=res[5:185,11:191]  # sole difference: center window shifted right by one pixel
            h0=digest(jpg(a0,qtables,sampling))
            h1=digest(jpg(a1,qtables,sampling))
            return k,h0,h1
        with F.ThreadPoolExecutor(max_workers=4) as pool:
            for orig_k,h0,h1 in pool.map(transform,orig.items()):
                if h0 in by_sha:pairs[orig_k]=by_sha[h0]
                control["one_pixel_offset_same_label_byte_exact"]+=h1 in by_sha and orig_k[1]==by_sha[h1][1]
        assert len(pairs)==len(set(pairs.values()))==6400
        assert all(o[1]==tr[1] for o,tr in pairs.items())
    seq=sorted(aug) # one directory level of categories; sorted classes and sorted file names as in ImageFolder.
    base,extra=divmod(len(seq),5)
    start=0; folds=[]; index={}
    for n in range(5):
        end=start+base+int(n<extra)
        subset=seq[start:end]
        index.update({k:n+1 for k in subset})
        folds.append({"fold":n+1,"images":len(subset),"classes":counts(subset),
                      "reconstructible_original_crops":len(set(pairs.values())&set(subset))})
        start=end
    assert start==len(aug)
    g=C.defaultdict(list)
    for k,v in aug.items():g[v.sha].append(k)
    overlap=[x for x in g.values() if len({index[k] for k in x})>1]
    for f in folds:
        i=f["fold"]
        f["exact_duplicate_val_rows_with_twin_in_other_fold"]=sum(index[k]==i for x in overlap for k in x)
        f["corresponding_other_fold_rows_exposed_if_used_as_training"]=sum(index[k]!=i for x in overlap if any(index[k]==i for k in x) for k in x)
    dup=[q for q in g.values() if len(q)>1]
    dims={}
    for y,k in (("original",orig),("augmented",aug)):
        dims[y]={l:{f"{w}x{h}-{m}":nn for (w,h,m),nn in C.Counter((*v.jpg_shape,v.jpg_mode) for (r,q,nn),v in k.items() if q==l).items()} for l in LABELS}
    prefix=C.defaultdict(set)
    for k in orig:prefix[k[2].split("_")[0]].add(k[1])
    cross_prefix=[v for v in prefix.values() if len(v)>1]
    return {"archives":{n:sha_path(folder/n) for n in URL},
            "versions":{"paired_members":len(a),"byte_equal_members":equal,"published_folder_roles_v1":["OriginalDataset","AugmentedAlzheimerDataset"],"published_folder_roles_v2":["data/val","data/train"]},
            "dimensions_class_count":dims,
            "direct_overlap_of_unaltered_JPEG_digests":0,
            "original_to_training_exact_JPEG":{"linear_resize_xy":[200,190],"center_crop_xyxy":[10,5,190,185],"subsampling_id":sampling,
                       "shared_resized_crop_encodings":len(pairs),"unique_target_JPEGs":len(set(pairs.values())),"source_rows":len(orig),
                       "per_label_pairs":counts(pairs),"non_gray_in_180x180_controls":wrong_colors,"output_JPEG_quantization_tables":qtables,
                       "negative_control":dict(control)},
            "shuffled_false_kfold_5_on_augmented_ImageFolder":folds,
            "augmented_byte_duplicate_groups":len(dup),"augmented_rows_in_byte_duplicate_groups":sum(map(len,dup)),
            "augmented_byte_duplicate_groups_across_folds":len(overlap),
            "augmented_rows_in_byte_duplicate_groups_across_folds":sum(map(len,overlap)),
            "original_filename_prefix_multiclass_collision_input_proxy":{"prefix_count":len(prefix),"cross_class_prefix_keys":len(cross_prefix),
                "rows_with_multiclass_prefix_key":sum(len(v) for v in cross_prefix),
                "native_PNG_inputs_matching_CVTC_train_filter":sum(k[2].endswith(".png") for k in a)}}
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--source-dir",required=True,type=Path);p.add_argument("--fetch-missing",action="store_true")
    a=p.parse_args()
    if a.fetch_missing:
        a.source_dir.mkdir(exist_ok=True,parents=True)
        for n,u in URL.items():fetch(a.source_dir,n,u)
    print(json.dumps(score(a.source_dir),indent=2,sort_keys=True))
