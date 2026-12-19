#!/usr/bin/env python3
"""Patient-safe reconstruction of published history; no image, mask, or checkpoint download."""
import argparse
import ast
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from fractions import Fraction as F
import hashlib
from io import StringIO
import json
from math import comb
from pathlib import Path
import re
from urllib.request import Request, urlopen

HIST='8e6caea17ef1824211fcec033bf17b0a951eb55f'
NOW='8d9ad6b8c1471fabda4242f0ef79c9263dc7496e'
DKFZ='dfa82e1d889d95d90f484abd30793895a53c7f15'
raw='https://raw.githubusercontent.com/JinPLu/H2ASeg/'
urls={
    'h2old-train.py':raw+HIST+'/train.py',
    'h2tree-utils_data.py':raw+NOW+'/utils/data.py',
    'hfdktf':'https://huggingface.co/api/models/MIC-DKFZ/nnUNet_hecktor2022/revision/'+DKFZ,
    'tcmeta':'https://wiki.cancerimagingarchive.net/download/attachments/93258287/Clinical%20Metadata%20FDG%20PET_CT%20Lesions.csv?api=v2',
}
p=argparse.ArgumentParser()
p.add_argument('--cache',type=Path)
args=p.parse_args()
def fetch(kv):
    k, url = kv
    if args.cache is not None and (args.cache/k).exists():
        return k, (args.cache/k).read_bytes()
    req=Request(url,headers={'User-Agent':'Academic-public-reproducibility/1'})
    return k,urlopen(req,timeout=40).read()
with ThreadPoolExecutor(4) as pool:
    files=dict(pool.map(fetch,urls.items()))
old=files['h2old-train.py'].decode()
new=files['h2tree-utils_data.py'].decode()
ast.parse(old)
ast.parse(new)
assert all(re.search(rf'\b{k}\s*=\s*sorted\(glob\(',old) for k in ['images_CT','images_PET','labels'])
assert 'train_images = images_PET[: int(split * length)]' in old
assert 'test_images = images_PET[int(split * length):int(split_1*length)]' in old
assert 'for img, ct, seg in zip(test_images, test_ct_images, test_labels)' in old
assert 'val_ds = monai.data.Dataset(data=val_files, transform=val_transforms)' in old
assert 'val_labels[val_labels!=0] = 1' in old
assert 'RandCropByPosNegLabeld' in old.split('val_transforms = Compose(')[1].split('length = ')[0]
assert 'label_key="seg"' in old.split('val_transforms = Compose(')[1].split('length = ')[0]
assert 'val_best.pth' in old and 'now_dice = mean_metric[3]' in old
assert 'Repeated group IDs require explicit manifest splits' in new
assert 'random.Random(seed).shuffle(ordered)' in new

# Use only public aggregate corpus semantics. Folder names are joined in memory.
j=json.loads(files['hfdktf'])
assert j['sha']==DKFZ
pat=r'.+/fold_(\d+)/validation/([A-Z]+-\d+)\.nii\.gz'
folds=defaultdict(set)
for x in j['siblings']:
    if m:=re.fullmatch(pat,x['rfilename']):
        folds[m[1]].add(m[2])
ids=sorted(set().union(*folds.values()))
center=lambda s:s.split('-',1)[0]
counts=lambda ss:dict(Counter(center(s) for s in ss))
official={'CHUM':56,'CHUP':72,'CHUS':72,'CHUV':53,'HGJ':55,'HMR':18,'MDA':198}
assert len(ids)==sum(len(s) for s in folds.values())==524
assert counts(ids)==official
cuts=[int(float(re.search(r'\b'+name+r'\s*=\s*(0\.\d+)',old).group(1))*len(ids))
      for name in ('split','split_1')]
a,b=cuts
roles={'train':counts(ids[:a]),'validation':counts(ids[a:b]),'hypothetical_test_tail':counts(ids[b:])}
assert roles['hypothetical_test_tail']=={'MDA':105}
assert roles['validation']=={'HMR':12,'MDA':93}

# Official public clinical CSV: read only the anonymous keys, diagnosis, modality.
rows=csv.DictReader(StringIO(files['tcmeta'].decode('utf-8-sig')))
studies={}; mods=defaultdict(set)
for r in rows:
    key=r['Study UID']; value=(r['Subject ID'],r['diagnosis'])
    assert key not in studies or studies[key]==value
    studies[key]=value
    mods[key].add(r['Modality'])
persons=defaultdict(list)
for sid,(person,dx) in studies.items(): persons[person].append(dx)
m_counts=Counter(map(len,persons.values()))
assert len(studies)==1014 and len(persons)==900
assert all(x=={'CT','PT','SEG'} for x in mods.values())
# Negative control: exactly what ungrouped fixed-size random sampling would mean.
N=len(studies)
tr,v,te=int(.6*N),int(.8*N)-int(.6*N),N-int(.8*N)
def both(m,n1,n2):
    return 1-F(comb(N-n1,m),comb(N,m))-F(comb(N-n2,m),comb(N,m))+F(comb(N-n1-n2,m),comb(N,m))
def cross(n1,n2):
    return sum(m_counts[m]*both(m,n1,n2) for m in m_counts)
res={
  'source_versions':{'H2ASeg_history':HIST,'H2ASeg_updated':NOW,'MIC-DKFZ':DKFZ},
  'source_sha256':{k:hashlib.sha256(v).hexdigest() for k,v in files.items() if not k.startswith('hfdktf')},
  'hecktor2022':{
      'paper_description_cases_centres':[524,9],
      'organizers_training_cases_centres':[524,7],
      'organizers_blind_test_cases_centres':[359,3],
      'organizers_distinct_union_centres':9,
      'MIC-DKFZ_validation_files_by_fold':{k:len(s) for k,s in folds.items()},
      'MIC-DKFZ_matched_organizer_counts':counts(ids),
      'history_sort_and_slice_recipe_roles':roles,
      'history_prefix_split_indices':cuts,
      'if_uniform_random_105_test_probability_all_MDA':float(F(comb(198,105),comb(524,105))),
      'historical_mask_guided_random_validation_crop':True,
      'historical_validation_selects_checkpoint':True,
      'hypothetical_tail_not_evaluated_by_historical_training_file':True,
      'new_version_has_explicit_group_guards':True},
  'TCIA_autoPET_public_metadata':{
      'patients':len(persons),'studies':len(studies),
      'study_diagnosis_counts':Counter(dx for _,dx in studies.values()),
      'exams_per_subject_histogram':m_counts,
      'patients_with_mixed_diagnosis_labels_across_exams':sum(len(set(v))>1 for v in persons.values()),
      'negative_control_if_ungrouped_study_60_20_20_sizes':[tr,v,te],
      'expected_subjects_shared_if_uniform_study_level_no_group_constraint':{
          'train_vs_validation':float(cross(tr,v)),
          'train_vs_test':float(cross(tr,te)),
          'validation_vs_test':float(cross(v,te))},
      'exam_level_uniform_control_not_paper_partition':True}
}
print(json.dumps(res,indent=2,sort_keys=True))
