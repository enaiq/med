#!/usr/bin/env python3
"""Public PraNet original registries, same-frame evidence, and fixed prediction aggregation."""
import argparse,collections,concurrent.futures,csv,hashlib,io,itertools,json,shutil,tempfile,zipfile
from pathlib import Path,PurePosixPath
from urllib.request import Request,urlopen
from PIL import Image
import numpy as np
U='https://drive.usercontent.google.com/download?id='
S='&export=download&confirm=t'
SOURCES={
 'pranet-official-train.zip':U+'1YiGHLw4iTvKdvbT6MgwO9zcCv8zJ_Bnb'+S,
 'pranet-test.zip':U+'1Y2z7FD5p5y31vkZwQQomXFRB0HutHyao'+S,
 'pranet-polyp-pred.zip':U+'1CJ6CTUdenumgiKXieuKXFohefRJwyFPY'+S,
 'cvc-original.zip':'https://www.kaggle.com/api/v1/datasets/download/balraj98/cvcclinicdb',
}
SETS=('CVC-ClinicDB','CVC-ColonDB','CVC-300','ETIS-LaribPolypDB','Kvasir')
def fetch(k,loc):
 f=Path(loc)/k
 req=Request(SOURCES[k],headers={"User-Agent":"Mozilla/5.0"})
 with urlopen(req,timeout=55) as r,f.open('wb') as w:shutil.copyfileobj(r,w)
def sig(f):
 with f.open('rb') as b: h=hashlib.file_digest(b,'sha256').hexdigest()
 return {"sha256":h,"bytes":f.stat().st_size}
def listed(z,d):
 p={PurePosixPath(x).stem:x for x in z.namelist() if x.startswith(d) and
              x.lower().endswith(('.png','.tif','.tiff','.jpeg','.jpg')) and not PurePosixPath(x).name.startswith('.')}
 return p
def img(z,n):return Image.open(io.BytesIO(z.read(n)))
def asarray(z,n,c):return np.asarray(img(z,n).convert(c))
def field(z,d,c='RGB'):
 out={}
 for k,n in d.items():
  a=asarray(z,n,c)
  out[k]=hashlib.sha256(str(a.shape).encode()+b':'+a.tobytes()).hexdigest()
 return out
def dice(a,b):
 p=np.count_nonzero(a);q=np.count_nonzero(b);c=np.count_nonzero(a&b)
 return float(2*c/(p+q)) if p+q else 1.
def mask(z,n):
 m=asarray(z,n,'L')
 return m if m.dtype==bool else m>128
def score(z,gn,pred,pn):
 g=mask(z,gn)
 pa=img(pred,pn)
 if pa.size!=g.shape[::-1]:pa=pa.resize(g.shape[::-1],Image.Resampling.BICUBIC)
 a=np.asarray(pa.convert('L'))
 counts=np.bincount(a.ravel(),minlength=256); fg=np.bincount(a[g],minlength=256)
 lo=int(a.min());hi=int(a.max())
 # MATLAB mapminmax and 256 thresholds; include exact equality and an empty sentinel.
 axis=(np.arange(256,dtype=float)-lo)/max(1,hi-lo)
 x=np.minimum(np.searchsorted(axis,np.linspace(0.,1.,256)-1e-14,side='left'),256)
 allpred=np.r_[counts[::-1].cumsum()[::-1],0][x]
 tp=np.r_[fg[::-1].cumsum()[::-1],0][x]
 n=int(g.sum())
 d=np.divide(2*tp,n+allpred,out=np.zeros(256),where=n+allpred!=0)
 j=np.divide(tp,n+allpred-tp,out=np.zeros(256),where=n+allpred-tp!=0)
 return np.array([d.mean(),j.mean()])
def vol_scores(p,u,dd,mm,tr,tm,rawmap):
 a=dd['CVC-ClinicDB'];bt={int(k) for k in a};bb={int(k) for k in tr}
 f2s={int(d['frame_id']):int(d['sequence_id']) for d in csv.DictReader(io.StringIO(rawmap))}
 gt=mm['CVC-ClinicDB']
 bbs={f2s[k] for k in bb};bts={f2s[k] for k in bt}
 within=[];outside=[];steps=[]
 rng=np.random.default_rng(42)
 for test in sorted(bt):
  k=str(test); tg=mask(p,gt[k])
  elig=[i for i in bb if f2s[i]==f2s[test]]
  if elig:
   c=min(elig,key=lambda j:(abs(j-test),j));steps.append(abs(c-test))
   within.append(dice(tg,mask(u,tm[str(c)])))
  other=[i for i in sorted(bb) if f2s[i]!=f2s[test]]
  outside.extend(dice(tg,mask(u,tm[str(i)])) for i in rng.choice(other,10,replace=False))
 return {'train_unique_official_source_sequences':len(bbs),
         'test_unique_official_source_sequences':len(bts),
         'their_source_sequences_in_common':len(bbs&bts),
         'test_frames_with_at_least_one_train_frame_from_same_source_sequence':len(within),
         'absolute_release_frame_number_distance_to_nearest_train_sibling_histogram':dict(collections.Counter(steps)),
         'copy_nearest_same_sequence_training_GT_dice':{'n':len(within),'mean':float(np.mean(within)),
                                         'median':float(np.median(within)),'q1_q3':np.quantile(within,[.25,.75]).tolist()},
         'copy_10_seeded_different_sequence_training_GT_dice_control':{'n':len(outside),'mean':float(np.mean(outside)),
                                         'median':float(np.median(outside))}}
def audit(loc):
 p=zipfile.ZipFile(Path(loc)/'pranet-test.zip')
 trainer=zipfile.ZipFile(Path(loc)/'pranet-official-train.zip')
 r=zipfile.ZipFile(Path(loc)/'cvc-original.zip')
 pred=zipfile.ZipFile(Path(loc)/'pranet-polyp-pred.zip')
 app={'sources':{k:{'url':u,**sig(Path(loc)/k)} for k,u in SOURCES.items()}}
 dd={k:listed(p,f'TestDataset/{k}/images/') for k in SETS}
 mm={k:listed(p,f'TestDataset/{k}/masks/') for k in SETS}
 pred_data={k:listed(pred,f'PraNet/{k}/') for k in SETS}
 dh={k:field(p,x) for k,x in dd.items()}
 app['test_subset_frame_counts']={k:len(d) for k,d in dd.items()}
 app['distinct_rgb_payloads_by_subset']={k:len(set(v.values())) for k,v in dh.items()}
 app['between_test_subsets_distinct_RGB_payload_intersections']={
      a+'__'+b:len(set(dh[a].values())&set(dh[b].values())) for a,b in itertools.combinations(SETS,2)}
 a,b='CVC-ColonDB','CVC-300';hit=collections.defaultdict(list)
 for k,q in dh[a].items():hit[q].append(k)
 matches=[];changes=[];matches_same_name=0
 for n,h in sorted(dh[b].items()):
  c=hit[h]; assert c
  old=(n if n in c else sorted(c)[0]); matches.append((old,n))
  matches_same_name+=int(n in c)
  a0,b0=mask(p,mm[a][old]),mask(p,mm[b][n]);d=int(np.count_nonzero(a0^b0))
  if d:changes.append({'different_binary_mask_pixels':d,'mask_dice':dice(a0,b0),
           'sorted_foreground_pixel_counts':sorted((int(a0.sum()),int(b0.sum())))})
 app['CVC300_rows_with_full_RGB_match_in_CVC_COLONDB']={
  'matched_rows':len(matches),'match_same_numeric_stem_when_available':matches_same_name,
  'matched_original_encoded_image_bytes':sum(p.read(dd[a][j])==p.read(dd[b][n]) for j,n in matches),
  'matched_original_encoded_mask_bytes':sum(p.read(mm[a][j])==p.read(mm[b][n]) for j,n in matches),
  'matched_released_prediction_bytes':sum(pred.read(pred_data[a][j])==pred.read(pred_data[b][n]) for j,n in matches),
  'binary_mask_change_rows_sorted':sorted(changes,key=lambda x:x['different_binary_mask_pixels'])}
 tc=listed(trainer,'TrainDataset/image/');trc={k:n for k,n in tc.items() if k.isdigit()};tm=listed(trainer,'TrainDataset/masks/')
 rori=listed(r,'PNG/Original/');oc=field(r,rori)
 tc_hash=field(trainer,tc);tc_rgb={k:tc_hash[k] for k in trc}
 app['CVC_612_training_test_identity_reconstruction']={
   'official_release_train_total':len(tc),'clinic_train_numeric_filename_count':len(trc),
   'clinic_test_numeric_filename_count':len(dd['CVC-ClinicDB']),
   'canonical_clinic_train_name_and_decoded_RGB_match':sum(oc.get(k)==v for k,v in tc_rgb.items()),
   'canonical_clinic_test_name_and_decoded_RGB_match':sum(oc.get(k)==v for k,v in dh['CVC-ClinicDB'].items()),
   'clinic_filename_union_size':len(set(trc)|set(dd['CVC-ClinicDB'])),
   'clinic_filename_intersection':len(set(trc)&set(dd['CVC-ClinicDB'])),
   'all_training_ID_independent_test_distinct_RGB_overlap_five_files':{
          k:len(set(tc_hash.values())&set(dh[k].values())) for k in SETS},
   **vol_scores(p,trainer,dd,mm,trc,tm,r.read('metadata.csv').decode('utf-8-sig'))}
 app['archive_source_metadata']={'CVC_mirror_inside_ZIP_metadata':dict(bytes=len(r.read('metadata.csv')),
                                            sha256=hashlib.sha256(r.read('metadata.csv')).hexdigest())}
 table={}
 for ds in SETS:
  assert set(dd[ds])==set(mm[ds])==set(pred_data[ds])
  vs={k:score(p,v,pred,pred_data[ds][k]) for k,v in mm[ds].items()}
  table[ds]=vs
 panel=[a,b,'ETIS-LaribPolypDB']
 def pool(dsets):
  x=[y for k in dsets for y in table[k].values()]
  return {'n_rows':len(x),'mean_threshold_and_image_Dice_IoU':np.mean(x,axis=0).tolist()}
 app['released_PraNet_prediction_threshold_sweep']={'per_fold':{k:pool((k,)) for k in SETS},
            'pooled_extras_CVC_ColonDB_CVC300_ETIS':pool(panel),
            'pooled_extras_remove_CVC300_only':pool((a,'ETIS-LaribPolypDB'))}
 return app
def main():
 p=argparse.ArgumentParser();p.add_argument('--source-dir',type=Path);a=p.parse_args()
 if a.source_dir: z=audit(a.source_dir)
 else:
  with tempfile.TemporaryDirectory(prefix='audit-cvc-') as d:
   with concurrent.futures.ThreadPoolExecutor(max_workers=4) as e:list(e.map(lambda k:fetch(k,d),SOURCES))
   z=audit(d)
 print(json.dumps(z,indent=2,sort_keys=True))
if __name__=='__main__':main()
