#!/usr/bin/env python3
#!/usr/bin/env python3
"""Trace JSRT labels and miniJSRT official splits via SCR published JPG; output only aggregates."""
import concurrent.futures,hashlib,io,json,re,urllib.request,zipfile
from collections import Counter
from pathlib import PurePosixPath
from PIL import Image,ImageOps
import numpy as np
base='https://imgcom.jsrt.or.jp/imgcom/wp-content/uploads/'
U={
'en':base+'2015/03/CLNDAT_EN.txt',
'jp':base+'2015/03/CLNDAT_JN.txt',
'mini':base+'2019/07/segmentation02.zip',
'scr_masks':'https://zenodo.org/records/7056076/files/masks.zip?download=1',
'scr_jpg':'https://zenodo.org/records/7056076/files/jpg.zip?download=1'}
def get(u):
 q=urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0 (X11; Linux x86_64) Chrome/131.0 Safari/537.36'})
 with urllib.request.urlopen(q,timeout=30) as r:return r.read()
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as p: data=dict(zip(U,p.map(get,U.values())))
def tab(b):
 d={}
 for line in b.splitlines():
  f=line.split(b'\t')
  if not re.fullmatch(rb'JPCLN\d{3}\.IMG',f[0]):continue
  assert f[0] not in d and len(f)>=8
  d[f[0]]=(int(f[1]),int(f[2]),f[3],f[4],int(f[5]),int(f[6]),f[7])
 return d

D={k:tab(data[k]) for k in ('en','jp')}
E=D['en']; J=D['jp']
assert set(E)==set(J) and len(E)==154
# Chu et al., Information and Control 49(6):728–734, official Tables 1 and 3.
# Order by increasing source visibility (1 -> 5); columns n, benign, malignant, detected.
chu={1:(19,11,8,15),2:(23,7,16,20),3:(48,21,27,47),4:(38,12,26,37),5:(12,6,6,12)}
grade=[]
for i,(n,b,m,t) in chu.items():
 original=Counter(v[6].decode() for v in E.values() if v[0]==i)
 grade.append({'grade':i,'jsrt_benign':original['benign'],'jsrt_malignant':original['malignant'],
    'chu_n':n,'chu_benign':b,'chu_malignant':m,'chu_detected':t,'chu_sensitivity':t/n,
    'excess_cells_from_fixed_grade_unique_source_subset':max(0,b-original['benign'])+max(0,m-original['malignant'])})
b0=sum(v[6]==b'benign' for v in E.values())
bs=sum(x[1] for x in chu.values())
nt=sum(x[0] for x in chu.values()); tp=sum(x[3] for x in chu.values()); no=len(E)-nt
sizes=[x[1] for x in E.values()]
chiu={'n':154,'paper_counts':[2,29,88,31,4],'paper_age_median':60.0,'printed_male':68,
      'official_age_median':float(np.median([int(v[2]) for v in E.values() if v[2].isdigit()])),
      'official_age_n':sum(x[2].isdigit() for x in E.values()),
      'official_male':sum(v[3]==b'male' for v in E.values()),
      'official_sizes_lt6':sum(v<6 for v in sizes),'official_sizes_eq6':sum(v==6 for v in sizes),
      'official_sizes_bins_le6_10_20_30':np.histogram(sizes,bins=[0,6.5,10.5,20.5,30.5,100])[0].tolist()}
Z={k:zipfile.ZipFile(io.BytesIO(data[k])) for k in ('mini','scr_masks','scr_jpg')}
def idx(z,condition):
 return {PurePosixPath(n).stem.removesuffix('_label'):n for n in z.namelist() if condition(n)}
def img(z,n):
 with Image.open(io.BytesIO(z.read(n))) as x:return x.copy()
sm=idx(Z['scr_masks'],lambda n:n.endswith('.tif'))
sj=idx(Z['scr_jpg'],lambda n:n.endswith('.jpg'))
mo=idx(Z['mini'],lambda n:'/org/' in n and n.endswith('.bmp'))
ml=idx(Z['mini'],lambda n:'/label/' in n and n.endswith('.png'))
assert set(sj)==set(sm) and set(mo)==set(ml)
def vect(i):
 a=np.asarray(ImageOps.equalize(i.convert('L')).resize((45,45),Image.Resampling.BILINEAR),dtype=float).ravel()
 a-=a.mean()
 return a/np.linalg.norm(a)
A=np.stack([vect(img(Z['mini'],n)) for n in mo.values()])
B=np.stack([vect(img(Z['scr_jpg'],n)) for n in sj.values()])
corr=-A@B.T
top=corr.argmax(axis=1); oth=corr.argmax(axis=0)
a_names=list(mo);b_names=list(sj)
m={a_names[ix]:b_names[j] for ix,j in enumerate(top)}
best=np.max(corr,axis=1); margin=best-np.partition(corr,-2,axis=1)[:,-2]
split={}
for f in ('org_train','org_test','org_train_s','label_train','label_test','label_train_s'):
 names=idx(Z['mini'],lambda n:('/'+f+'/') in n and n.casefold().endswith(('.bmp','.png')))
 base_set=mo if f.startswith('org') else ml
 z=Z['mini']
 split[f]={'n':len(names),'with_nodule':sum(m[k].startswith('JPCLN') for k in names),
           'without_nodule':sum(m[k].startswith('JPCNN') for k in names),
           'byte_identical_to_corresponding_full_folder':sum(z.read(n)==z.read(base_set[k]) for k,n in names.items())}
L={
 'inputs':{k:{'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()} for k,b in data.items()},
 'corrected_english_n':len(E),'corrected_japanese_n':len(J),
 'coordinate_pairs_differ_across_corrected_languages':sum(E[k][4:6]!=J[k][4:6] for k in E),
 'chu':{'official_benign':b0,'official_malignant':len(E)-b0,'table_benign':bs,'table_malignant':nt-bs,
        'minimum_records_total_without_fixed_grade':max(0,bs-b0),
        'minimum_records_fixed_grade':sum(g['excess_cells_from_fixed_grade_unique_source_subset'] for g in grade),
        'grade':grade,'all_table_sensitivity':tp/nt,'n_in_table':nt,'hits_in_table':tp,'subset_excluded':no,
        'all_nodules_bounds_if_excluded_outcomes_unknown':[tp/len(E),(tp+no)/len(E)],
        'if_same_operating_point_add_reported_outside_hits':(tp+10)/len(E)},
 'chiu_control':chiu,
 'scr_and_mini':{
  'scr_jpg_n':len(sj),'scr_masks_n':len(sm),'same_filename_stems_scr_within_release':len(set(sj)&set(sm)),
  'mini_n':len(m),'mutual_nearest_matches':sum(oth[j]==ix for ix,j in enumerate(top)).item(),
  'best_corr_min':float(min(best)),'best_corr_median':float(np.median(best)),
  'best_corr_max':float(max(best)),'minimum_margin_to_next_image':float(min(margin)),
  'matches_same_numeric_order_in_joined_source_groups':sum(int(a[4:])==(int(b[5:])+(154 if b.startswith('JPCNN') else 0)) for a,b in m.items()),
  'subsets':split}
}
print(json.dumps(L,indent=2,sort_keys=True))
