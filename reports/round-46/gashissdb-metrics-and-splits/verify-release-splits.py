#!/usr/bin/env python3
"""Read the publication-linked Git tree and the MATLAB Live Script text as data."""
import argparse, collections, hashlib, json, re, zipfile
from pathlib import Path
p=argparse.ArgumentParser()
p.add_argument("tree_json")
p.add_argument("fitting_mlx")
p.add_argument("test_mlx")
a=p.parse_args()
tree=json.loads(Path(a.tree_json).read_text())
groups=collections.Counter()
groupsha=collections.Counter()
for e in tree["tree"]:
    m=re.fullmatch(r"Dataset/GasHisSDB/(\d+)/(Normal|Abnormal)/\2-\d+\.png",e["path"])
    if m:
        groups[(m[1],m[2])]+=1
        groupsha[e["sha"]]+=1
def inspect(p,mode):
    with zipfile.ZipFile(p) as z:
        s=z.read("matlab/document.xml").decode()
    t="\n".join(re.findall(r"<!\[CDATA\[(.*?)\]\]>",s,re.DOTALL))
    kept="\n".join(l for l in t.splitlines() if not l.lstrip().startswith("%"))
    return {
       "sha256_mlx":hashlib.sha256(Path(p).read_bytes()).hexdigest(),
       "source_dir_kind": "bundled Dataset root" if "imageDatastore('Dataset'" in kept else
                          "local folder named 80" if re.search(r"imageDatastore\('[^']*[\\/]80'",kept) else "other",
       "folder_name_used_as_class_label": "'LabelSource','foldernames'" in kept,
       "literal_split_each_label_80_20":"splitEachLabel(imds,0.8,0.2)" in kept,
       "test_datastore_labels_assigned": "YTest = imdsTest.Labels" in kept,
       "active_fit_from_training_labels":bool(re.search(r"(TreeBagger|fitcsvm|fitcknn)\([^;]*YTrain\)",kept)),
       "active_test_evaluation_from_test_datastore": "predict(" in kept and "confusionmat(YTest" in kept,
       "role":mode,
    }
print(json.dumps({
 "commit":tree["sha"],"tree_complete":not tree["truncated"],
 "public_images_by_size_and_label":{"/".join(k):v for k,v in groups.items()},
 "public_images_total":sum(groups.values()),
 "encoded_duplicate_blob_groups_in_public_tree":sum(n>1 for n in groupsha.values()),
 "fitting":inspect(a.fitting_mlx,"Riadattamento.mlx"),
 "test":inspect(a.test_mlx,"Combination.mlx"),
},indent=2,sort_keys=True))
