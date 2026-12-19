#!/usr/bin/env python3
"""Reconstruct authored RSNA last-row-mask and detection splitting at aggregate level."""
import csv, concurrent.futures, hashlib, io, json, statistics, urllib.request, zipfile
from collections import Counter, defaultdict
import numpy as np

BASE='https://raw.githubusercontent.com/hustvl/EVA-X/eedd642c85339b25682ceb574b644cb9afe88e62/segmentation/data_splits/rsna/'
SOURCE={
 'prepare':BASE+'prepare_rsna.py','train':BASE+'train.txt','test':BASE+'test.txt',
 'mgca':'https://raw.githubusercontent.com/HKU-MedAI/MGCA/3a2b4f25d47efc62e7d01d9204632a23d453afae/mgca/preprocess/rsna.py',
 'label_zip':'https://raw.githubusercontent.com/mlmed/torchxrayvision/7d4bc53f937ddf86c24b2251986cd1adafd6ccab/torchxrayvision/data/kaggle_stage_2_train_labels.csv.zip'}
def fetch(item):
 k,u=item
 with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=25) as r:
  return k,r.read()
with concurrent.futures.ThreadPoolExecutor() as ex:
 raw=dict(ex.map(fetch,SOURCE.items()))
with zipfile.ZipFile(io.BytesIO(raw['label_zip'])) as z:
 raw['label_csv']=z.read(next(x for x in z.namelist() if x.endswith('.csv')))
rows=list(csv.DictReader(io.StringIO(raw['label_csv'].decode('utf-8-sig'))))
groups=defaultdict(list)
for r in rows:
 key=r['patientId']
 target=int(r['Target'])
 if target:
  x,y,w,h=[int(float(r[k])) for k in ('x','y','width','height')]
  # OpenCV rectangle endpoints are inclusive. Represent half-open rectangles and clip to 1024px.
  groups[key].append((max(0,x),max(0,y),min(1024,x+w+1),min(1024,y+h+1)))
 else:
  groups.setdefault(key,[])
assert all(x1<x2 and y1<y2 for bs in groups.values() for x1,y1,x2,y2 in bs)
assert b'patient_info[patient_id] =' in raw['prepare'] and b'cv2.rectangle(mask' in raw['prepare']
def union(A):
 if not A:return 0
 xs=sorted({z for x1,y1,x2,y2 in A for z in (x1,x2)})
 ys=sorted({z for x1,y1,x2,y2 in A for z in (y1,y2)})
 return sum((b-a)*(d-c) for a,b in zip(xs,xs[1:]) for c,d in zip(ys,ys[1:])
            if any(x1<=a<b<=x2 and y1<=c<d<=y2 for x1,y1,x2,y2 in A))
split={k:set(raw[k].decode().split()) for k in ('train','test')}
assert split['train']|split['test']=={x for x,bs in groups.items() if bs}
def counts(keys):
 q=[groups[x] for x in sorted(keys)]
 p=[b for b in q if len(b)>1]
 us=[union(b) for b in q]
 last=[union(b[-1:]) for b in q]
 m=[a/b for a,b in zip(last,us) if a<b]
 return {'images':len(q),'annotation_rows_for_positive_images':sum(map(len,q)),
         'source_box_rows_histogram':dict(Counter(map(len,q))),
         'multiple_source_rows':len(p),
         'last_rectangle_differs_from_all_row_union':len(m),
         'any_single_source_rectangle_differs_from_all_row_union':sum(max(union([box]) for box in b)<u for b,u in zip(q,us)),
         'all_source_rectangles_union_pixels':sum(us),
         'last_rectangle_pixels':sum(last),
         'union_pixels_removed_fraction':round(1-sum(last)/sum(us),9),
         'last_only_vs_all_union_micro_IoU':round(sum(last)/sum(us),9),
         'last_only_vs_all_union_micro_Dice':round(2*sum(last)/(sum(last)+sum(us)),9),
         'omission_affected_median_last_over_union':round(statistics.median(m),9) if m else None}
# scikit-learn ShuffleSplit uses RandomState(seed).permutation and an integer or ceiling test size.
def permute(a,n):
 order=np.random.RandomState(0).permutation(len(a))
 return [a[i] for i in order[n:]],[a[i] for i in order[:n]]
all_ids=sorted(groups)
mg_tr,mg_rest=permute(all_ids,8006)
mg_test,mg_val=permute(mg_rest,4003)
def metrics(keys):
 g={x for x in keys if groups[x]}
 return {'all':len(keys),'positive':len(g),'eva_train_exact_image_intersection':len(g & split['train']),
         'eva_test_exact_image_intersection':len(g & split['test'])}
print(json.dumps({'SHA256':{k:hashlib.sha256(d).hexdigest() for k,d in raw.items()},
  'eva_last_box_counts':{k:counts(keys) for k,keys in {**split,'combined':split['train']|split['test']}.items()},
  'mgca_70_15_15_implementation':{k:metrics(a) for k,a in {'train':mg_tr,'test':mg_test,'val':mg_val}.items()}},indent=2,sort_keys=True))
