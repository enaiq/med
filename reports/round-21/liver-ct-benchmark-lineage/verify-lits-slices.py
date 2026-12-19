#!/usr/bin/env python3
"""Count LiTS/MSD liver slices and same-examination adjacency under slice-level random splitting."""
import csv,gzip,io,json,math,re,struct
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from urllib.request import Request,urlopen
import numpy as np
from scipy import ndimage
BASE='https://huggingface.co/datasets/MedOtter/msd-liver/resolve/main/labelsTr/'
def source(i):
 url=BASE+f'liver_{i}.nii.gz'
 for _ in range(3):
  try:
   with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0 replication'}),timeout=17) as q:b=q.read()
   Z=gzip.GzipFile(fileobj=io.BytesIO(b)); head=Z.read(352)
   d=struct.unpack_from('<8h',head,40);typ=struct.unpack_from('<h',head,70)[0]
   pos=int(struct.unpack_from('<f',head,108)[0]);assert d[0]==3 and d[1:3]==(512,512) and typ==2 and pos>=352
   if pos>352:Z.read(pos-352)
   g=[];n1=0;nt=0;sm_area=0;sm_box=0;prev=None;lcnt=0;psum=0.;tcnt=0;tsum=0.
   def div(a,b):return float(2*np.count_nonzero(a&b)/(int(a.sum())+int(b.sum()))) if a.any() or b.any() else 1.
   for z in range(d[3]):
    A=np.frombuffer(Z.read(d[1]*d[2]),dtype='u1').reshape((d[2],d[1]))
    assert A.max()<=2
    M=A>0;T=A==2
    if M.any():g.append(z)
    n1+=int(np.any(A==1))
    if T.any():
     nt+=1
     yy=np.where(T.any(1))[0];xx=np.where(T.any(0))[0];roi=T[yy[0]:yy[-1]+1,xx[0]:xx[-1]+1]
     C,n=ndimage.label(roi,structure=np.ones((3,3),dtype=int)); counts=np.bincount(C.ravel())[1:]
     boxes=ndimage.find_objects(C)
     sm_area+=int(np.any(counts<1024))
     sm_box+=int(any((r[0].stop-r[0].start)*(r[1].stop-r[1].start)<1024 for r in boxes))
    if prev is not None:
     L0,T0=prev
     if L0.any() and M.any():
      psum+=2*div(L0,M);lcnt+=2
      for v in (T0,T):
       if v.any():tsum+=div(T0,T);tcnt+=1
    prev=(M,T)
   idx=set(g)
   return {'volume':i,'slices':int(d[3]),'positive_any':len(g),
           'positive_liver_only_label_present':n1,'positive_tumor':nt,
           'slices_with_at_least_one_tumor_component_area_below_1024':sm_area,
           'slices_with_at_least_one_tumor_bbox_area_below_1024':sm_box,
           'geometry_neighbors_1':dict(Counter(sum((a+d) in idx for d in (-1,1)) for a in g)),
           'geometry_neighbors_5':dict(Counter(sum((a+d) in idx for d in list(range(-5,0))+list(range(1,6))) for a in g)),
           'adjacent_liver_Dice_count_sum':[lcnt,psum],'adjacent_tumor_Dice_count_sum':[tcnt,tsum],
           'source_sha256':sha256(b).hexdigest()}
  except (OSError,AssertionError) as e:last=e
 raise RuntimeError(i) from last

def aggregate(rows):
 n=sum(r['positive_any'] for r in rows); t=round(.8*n)
 def p(m):return 1-math.prod((n-1-t-x)/(n-1-x) for x in range(m))
 S_1=Counter();S_5=Counter()
 for m in rows:S_1.update(m['geometry_neighbors_1']);S_5.update(m['geometry_neighbors_5'])
 cnt=lambda k:sum(x[k][0] for x in rows)
 mean=lambda k:sum(x[k][1] for x in rows)/cnt(k) if cnt(k) else None
 equal_article_lits_volume_positive_counts=n in (18399,1666)
 return {'n_volumes':len(rows),'n_all_axial_slices':sum(r['slices'] for r in rows),'n_liver_foreground_slices':n,
    'n_any_label_1_slices':sum(r['positive_liver_only_label_present'] for r in rows),
    'n_tumor_foreground_slices':sum(r['positive_tumor'] for r in rows),
    'n_cases_at_least_100_total_axial_slices':sum(r['slices']>=100 for r in rows),
    'n_cases_at_least_100_tumor_positive_slices':sum(r['positive_tumor']>=100 for r in rows),
    'n_cases_at_least_100_slices_small_tumor_by_component_area':sum(r['slices_with_at_least_one_tumor_component_area_below_1024']>=100 for r in rows),
    'n_cases_at_least_100_slices_small_tumor_by_bbox_area':sum(r['slices_with_at_least_one_tumor_bbox_area_below_1024']>=100 for r in rows),
    'volume_sums_equal_either_article_18399_or_1666_counts':equal_article_lits_volume_positive_counts,
    'adjacent_liver_Dice_mean':mean('adjacent_liver_Dice_count_sum'),'adjacent_liver_Dice_directed_pairs':cnt('adjacent_liver_Dice_count_sum'),
    'adjacent_tumor_Dice_mean_current_slice_positive':mean('adjacent_tumor_Dice_count_sum'),
    'adjacent_tumor_Dice_positive_directed_pairs':cnt('adjacent_tumor_Dice_count_sum'),
    'uniform_slice_split_n_fit_round_at_80pct':t,
    'conditional_test_exposure_same_patient_any_training_slice':sum(r['positive_any']*p(r['positive_any']-1) for r in rows if r['positive_any'])/n,
    'conditional_test_exposure_immediate_axial_neighbor_in_training':sum(q*p(k) for k,q in S_1.items())/n,
    'conditional_test_exposure_max_5_slices_radius_training':sum(q*p(k) for k,q in S_5.items())/n}

if __name__=='__main__':
 with ThreadPoolExecutor(7) as ex:rows=list(ex.map(source,range(131)))
 print(json.dumps({'source_mirror':BASE,'full_labeled_archive':aggregate(rows),'liTS_volume_28_through_47':aggregate(rows[28:48]),
                   'reported_lits_slices':18399,'reported_ircad_slices':1666,'reported_sampling_design_bounds':{'LiTS':{'n_reported_selected_slices':18399,'n_volumes_upper':131,'conditional_lower_bound_on_test_slices_with_training_case':1-131/18399},'3D-IRCADb':{'n_reported_selected_slices':1666,'n_volumes_upper':20,'conditional_lower_bound_on_test_slices_with_training_case':1-20/1666}},'public_ircad_counterpart_case_rows':rows[28:48]},ensure_ascii=False))
