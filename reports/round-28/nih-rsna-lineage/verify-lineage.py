#!/usr/bin/env python3
"""Trace NIH, RSNA and frozen EVA-X public data splits. Emit aggregate evidence only."""
import urllib.request,concurrent.futures,hashlib,json,gzip,re,zipfile,io,csv,ast
from pathlib import PurePosixPath
E='https://raw.githubusercontent.com/hustvl/EVA-X/eedd642c85339b25682ceb574b644cb9afe88e62/'
G='https://raw.githubusercontent.com/mlmed/torchxrayvision/7d4bc53f937ddf86c24b2251986cd1adafd6ccab/'
K='https://www.kaggle.com/api/v1/datasets/download/nih-chest-xrays/data/'
B='https://nihcc.app.box.com/v/ChestXray-NIHCC'
S='https://s3.amazonaws.com/east1.public.rsna.org/AI/2018/'
U={
'map':S+'pneumonia-challenge-dataset-mappings_2018.json',
'meta':G+'torchxrayvision/data/Data_Entry_2017_v2020.csv.gz',
'k_meta':K+'Data_Entry_2017.csv',
'k_train':K+'train_val_list.txt','k_test':K+'test_list.txt',
'e_train':E+'classification/datasets/data_splits/cxr14/train_official.txt',
'e_val':E+'classification/datasets/data_splits/cxr14/val_official.txt',
'e_test':E+'classification/datasets/data_splits/cxr14/test_official.txt',
'e_rsna_test':E+'segmentation/data_splits/rsna/test.txt',
'e_rsna_train':E+'segmentation/data_splits/rsna/train.txt',
't_labels':G+'torchxrayvision/data/kaggle_stage_2_train_labels.csv.zip',
'bbox':G+'torchxrayvision/data/BBox_List_2017.csv.gz',
'rsna_config':E+'segmentation/config/__base__/datasets/rsna.py',
'rsna_schedule':E+'segmentation/config/__base__/schedules/schedule_10ep_adamw.py',
'rsna_model':E+'segmentation/config/eva_x/upernet_eva_x_small_rsna_10ep.py',
'rsna_prepare':E+'segmentation/data_splits/rsna/prepare_rsna.py'
}
def get(kv):
 k,u=kv
 try:
  r=urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'})
  with urllib.request.urlopen(r,timeout=26) as x:b=x.read()
  d=b
  if zipfile.is_zipfile(io.BytesIO(b)):
   z=zipfile.ZipFile(io.BytesIO(b));names=[n for n in z.namelist() if n.endswith(('.csv','.txt'))]
   if len(names)==1:d=z.read(names[0])
  elif b[:2]==b'\x1f\x8b':d=gzip.decompress(b)
  return k,d
 except Exception as e:
  raise RuntimeError(f'Unable to fetch {k}: {u}') from e
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as pool: Z=dict(pool.map(get,U.items()))

from collections import Counter,defaultdict
assert all(Z[k] for k in ('map','meta','k_meta','k_train','k_test','e_train','e_val','e_test','e_rsna_train','e_rsna_test','t_labels'))
def textcsv(b):
 return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def uid(b):
 return {u.decode().lower() for u in re.findall(rb'(?i)\b[\da-f]{8}-[\da-f]{4}-[\da-f]{4}-[\da-f]{4}-[\da-f]{12}\b',b)}
def stem(a):
 return PurePosixPath(a).stem
def srcsplit(b):
 return {x.decode().removesuffix('.png') for x in re.findall(rb'\b\d{8}_\d{3}(?:\.png)?\b',b)}
N={key:srcsplit(Z[key]) for key in ('k_train','k_test','e_train','e_val','e_test')}
D={k:{stem(r['Image Index']):r for r in textcsv(Z[k])} for k in ('meta','k_meta')}
def pt(i):
 return i.split('_')[0]
main=D['meta']; old=D['k_meta']
assert len(main)==len(old)==112120 and set(main)==set(old)
assert all(int(pt(i))==int(row['Patient ID']) for i,row in main.items())
assert all(int(pt(i))==int(row['Patient ID']) for i,row in old.items())
def pos(d):
 return {i:set(r['Finding Labels'].split('|'))-{'No Finding'} for i,r in d.items()}
m=pos(main);om=pos(old)
R=json.loads(Z['map'])
M={stem(x['subset_img_id']).lower():stem(x['img_id']) for x in R}
assert len(M)==30000 and len(set(M.values()))==30000 and set(M.values())<=set(main)
B_labels=defaultdict(set)
for r in textcsv(Z['t_labels']):
 B_labels[r['patientId'].lower()].add(int(r['Target']))
assert all(len(arr)==1 for arr in B_labels.values())
BL={u:next(iter(a)) for u,a in B_labels.items()}
assert len(BL)==26684 and set(BL)<=set(M) and sum(BL.values())==6012
et=uid(Z['e_rsna_test']); er=uid(Z['e_rsna_train'])
assert not et&er and et|er=={u for u,v in BL.items() if v==1}
RSNA={'mapping_all':set(M),'stage2_training':set(BL),'eva_rsna_train':er,'eva_rsna_test':et}
def cros(a,b):
 p=set(map(pt,a));q=set(map(pt,b));g=set(a)&set(b);h=p&q
 return {'images_a':len(a),'images_b':len(b),'patients_a':len(p),'patients_b':len(q),
         'same_images':len(g),'shared_patients':len(h),'images_a_from_shared_patients':sum(pt(i) in h for i in a),'images_b_from_shared_patients':sum(pt(i) in h for i in b)}
def source(k):return {M[u] for u in k if u in M}
def rates(k):
 u=k&set(BL)&set(M)
 labs=Counter((int('Pneumonia' in m[M[i]]),BL[i]) for i in u)
 return {'known_stage2_labels':len(u),'pneumonia_no-opacity':labs[1,0],'pneumonia_opacity':labs[1,1],
         'no_pneumonia_opacity':labs[0,1],'no_pneumonia_no-opacity':labs[0,0]}
def cros_compare(k,s):
 A=source(k); B=N[s]
 d=cros(A,B)
 ss={pt(i) for i in B}
 d.update({'known_rsna_positives':sum(BL.get(u,0) for u in k),
           'known_rsna_positives_with_exact_images_in_b':sum(BL.get(u,0) for u in k if M.get(u) in B),
           'known_rsna_positives_with_patients_in_b':sum(BL.get(u,0) for u in k if u in M and pt(M[u]) in ss),
           'known_rsna_negatives':sum(u in BL and BL[u]==0 for u in k)})
 return d
seg_train_patients={pt(i) for i in source(er)}
isolated_test={i for i in source(et) if pt(i) not in seg_train_patients}
findings_by_image_subset={}
for key,xx in {'same_segmentation_patient':source(et)-isolated_test,'heldout_segmentation_patient':isolated_test,'heldout_segmentation_patient_and_outside_eva_nih_train':isolated_test-N['e_train'],'heldout_segmentation_patient_and_outside_nih_train_val':isolated_test-N['k_train']}.items():
 findings_by_image_subset[key]={'images':len(xx),'patients':len({pt(i) for i in xx}),'nih_pneumonia':sum('Pneumonia' in m[i] for i in xx)}
rsna_cfg_tree=ast.parse(Z['rsna_config'].decode())
data=next(n.value for n in rsna_cfg_tree.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='data' for t in n.targets))
datasets={kw.arg:kw.value for kw in data.keywords}
for k in ('val','test'):
 paths={kw.arg:kw.value.value for kw in datasets[k].keywords if isinstance(kw.value,ast.Constant)}
 assert paths['img_dir']=='images/test' and paths['ann_dir']=='masks/test'
assert re.search(rb'evaluation\s*=\s*dict\(by_epoch=True, interval=2',Z['rsna_schedule'])
MIN=[('k_train','k_test'),('e_train','e_val'),('e_train','e_test'),('e_val','e_test')]
for k in ('e_train','e_val'):
 MIN+=[(k,'k_train')]
MIN+=[('e_test','k_test')]
O={'data_bytes_and_decoded_sha256':{a:{'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()} for a,b in Z.items() if b},
   'nih':{'names_match_patient_id':True,'partitions':{k:{'images':len(v),'patients':len({pt(x) for x in v})} for k,v in N.items()},
          'pairs':{a+':'+b:cros(N[a],N[b]) for a,b in MIN},'train_val_eva_union_eq_nih_official':N['e_train']|N['e_val']==N['k_train'],
          'patients_all':len({pt(i) for i in main}),
          'label_metadata_pairs':{'old_with_finding':sum(bool(x) for x in om.values()),'v2020_with_finding':sum(bool(x) for x in m.values()),
                                 'label_set_diff_image_n':sum(om[i]!=m[i] for i in main)},
          'v2020_selected_source_label_counts':{key:Counter(y for i in v for y in m[i] if y in ('Pneumonia','Mass','Nodule','Pneumothorax')) for key,v in N.items()}},
   'rsna':{'code':{'validation_and_test_image_dir':'images/test','validation_and_test_annotation_dir':'masks/test','configured_evaluation_every_epochs':2},
           'eva_segmentation_test_sensitivity':findings_by_image_subset,
           'eva_public_segmentation_partition_equals_competition_stage2_positive_training_set':True,
           'mapping_images_and_nih_patients': [len(M),len({pt(x) for x in M.values()})],
           'sources':{a:{'rows_unique':len(k),'missing_from_mapping':len(set(k)-set(M)),'label_counts':rates(k),
                  'nih_partitions':{s:cros_compare(k,s) for s in N}} for a,k in RSNA.items()},
           'eva_rsna_internal':cros(source(er),source(et)),
           'eva_rsna_against_competition_training':{'train':len(er&set(BL)),'test':len(et&set(BL))},
           'eva_rsna_test_unexposed_if_exclude_eva_nih_train_only':len(source(et)-N['e_train']),
           'max_eva_NIH_train_images_if_all_eva_RSNA_test_excluded':len(N['e_train']-source(et)),
           'max_nih_train_plus_eva_val_images_if_all_eva_rsna_test_excluded':len(N['k_train']-source(et))}}
print(json.dumps(O,sort_keys=True,indent=2),flush=True)

