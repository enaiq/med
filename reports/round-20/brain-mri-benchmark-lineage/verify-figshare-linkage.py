from urllib.request import Request,urlopen
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from collections import Counter,defaultdict
import io,zipfile,sys,re,json,ctypes as c,glob,math
import numpy as np
from PIL import Image
from scipy.io import loadmat
from contextlib import contextmanager

DENIZ='https://www.kaggle.com/api/v1/datasets/download/ashkhagan/figshare-brain-tumor-dataset'
def get(url):
 for k in range(2):
  try:
   with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0 data replication'}),timeout=34) as f:
    b=f.read()
   if not b.startswith(b'PK'):raise OSError('Source is not a zip archive')
   return b
  except OSError as e: err=e
 raise RuntimeError(url) from err

path=sorted(glob.glob('/usr/lib/x86_64-linux-gnu/libhdf5_serial_hl.so.*'))[0]
lib=c.CDLL(path)
hid=c.c_longlong
def configure(name,out,*typ):
 f=getattr(lib,name);f.argtypes=typ;f.restype=out;return f
open_img=configure('H5LTopen_file_image',hid,c.c_void_p,c.c_size_t,c.c_uint)
close_h=configure('H5Fclose',c.c_int,hid)
dims=configure('H5LTget_dataset_ndims',c.c_int,hid,c.c_char_p,c.POINTER(c.c_int))
info=configure('H5LTget_dataset_info',c.c_int,hid,c.c_char_p,c.POINTER(c.c_ulonglong),c.POINTER(c.c_int),c.POINTER(c.c_size_t))
read_double=configure('H5LTread_dataset_double',c.c_int,hid,c.c_char_p,c.POINTER(c.c_double))

def field(h,name):
 align=c.c_int()
 if dims(h,name,c.byref(align))<0:raise KeyError(name)
 shape=(c.c_ulonglong*align.value)(); kind=c.c_int();size=c.c_size_t()
 if info(h,name,shape,c.byref(kind),c.byref(size))<0:raise OSError(name)
 a=np.empty(tuple(shape),dtype=np.float64)
 if read_double(h,name,a.ctypes.data_as(c.POINTER(c.c_double)))<0:raise OSError(name)
 return a
@contextmanager
def hdf(b):
 s=c.create_string_buffer(b);h=open_img(s,len(b),0)
 if h<0: raise OSError('Failed to load HDF5 MAT file')
 try:
  yield h
 finally:
  close_h(h)
def cvind(b):
 try:return loadmat(io.BytesIO(b))['cvind'].ravel()
 except NotImplementedError:
  with hdf(b) as h:return field(h,b'/cvind').ravel()
def rescale(im,size):
 a=np.asarray(im.resize((size,size),Image.Resampling.BOX),np.float32).ravel()
 a-=a.mean();a/=max(1e-9,np.linalg.norm(a))
 return a
def fingerprint(im):
 return sha256(str(im.size).encode()+im.tobytes()).hexdigest()
def mat(b):
 with hdf(b) as h:
  pid=''.join(chr(int(x)) for x in field(h,b'/cjdata/PID').ravel()).strip('\x00 ')
  y=int(field(h,b'/cjdata/label').ravel()[0])
  x=field(h,b'/cjdata/image').T
  x=np.rint((x-x.min())/(x.max()-x.min())*255.).astype(np.uint8)
 im=Image.fromarray(x);g=rescale(im,32)
 pix=[]
 # Test bit-exact normalized rasters and the two default grayscale JPEG qualities.
 for trans in (None,Image.Transpose.TRANSPOSE):
  canonical=im if trans is None else im.transpose(trans)
  pix.append(fingerprint(canonical))
  for qual in (75,95):
   sink=io.BytesIO();canonical.save(sink,format='JPEG',quality=qual);sink.seek(0)
   with Image.open(sink) as d:pix.append(fingerprint(d.convert('L')))
 return pid,y,g,tuple(x.shape),rescale(im,96),pix
def orig():
 b=get(DENIZ);h={'url':DENIZ,'bytes':len(b),'sha256':sha256(b).hexdigest(),'nested_zip_objects':[]};result={};fid=None
 def scan(z):
  nonlocal fid
  for p in z.namelist():
   q=p.rsplit('/',1)[-1].lower()
   if q.endswith('.zip'):
    d=z.read(p)
    h['nested_zip_objects'].append({'name':q,'bytes':len(d),'sha256':sha256(d).hexdigest(),'md5':__import__('hashlib').md5(d).hexdigest()})
    with zipfile.ZipFile(io.BytesIO(d)) as inner:scan(inner)
   elif q=='cvind.mat':
    d=z.read(p);fid=cvind(d);h['cvind_sha256']=sha256(d).hexdigest()
   elif 'readme' in q and q.endswith(('.txt','.md')):
    d=z.read(p);h['README_sha256']=sha256(d).hexdigest();h['README_rows']=len(d.decode('utf8',errors='replace').splitlines())
   elif re.fullmatch(r'\d+\.mat',q):
    key=int(q[:-4]);assert key not in result
    result[key]=mat(z.read(p))
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  h['listed_outer_members_types']=dict(Counter(p.rsplit('.',1)[-1].lower() for p in z.namelist() if not p.endswith('/')))
  scan(z)
 if not (set(result)==set(range(1,3065)) and fid is not None and len(fid)==3064):
  raise ValueError(json.dumps({'n_mat':len(result),'min':min(result,default=None),'max':max(result,default=None),'missing_examples':sorted(set(range(1,3065))-result.keys())[:12],
                    'cvind_n':len(fid) if fid is not None else None,'cvind_hist':dict(Counter(int(a) for a in fid)) if fid is not None else None,'archive':h}))

 return [result[u] for u in sorted(result)],fid,h

def test_eval(S,y,pid,train,test):
 predict_idx=train[S[np.ix_(test,train)].argmax(1)]
 return {'accuracy':float((y[predict_idx]==y[test]).mean()),
         'balanced_accuracy':float(np.mean([(y[predict_idx[y[test]==c]]==c).mean() for c in sorted(set(y[test]))])),
         'nearest_training_image_same_patient':float((pid[predict_idx]==pid[test]).mean()),
         'test_images_with_any_same_patient_in_fit':float(np.isin(pid[test],pid[train]).mean()),
         'test_images':len(test),'test_donors':len(set(pid[test])),'test_patients_also_in_fit':len(set(pid[test])&set(pid[train]))}
def analyze(r,fold,h):
 y=np.asarray([x[1] for x in r]);p=np.asarray([x[0] for x in r]);X=np.asarray([x[2] for x in r]); S=X@X.T
 C=Counter((a,int(b)) for a,b in zip(p,y));labels={1:'meningioma',2:'glioma',3:'pituitary'}; original=[]
 for f in sorted(set(fold)):
  tr,te=np.flatnonzero(fold!=f),np.flatnonzero(fold==f)
  original.append({'fold':int(f),**test_eval(S,y,p,tr,te)})
 # Match article class-specific train/test slice sizes as a sensitivity design, not its unreported list.
 rsizes={1:(567,70),2:(1141,142),3:(745,92)};random=[]
 for seed in range(20):
  rng=np.random.default_rng(seed)
  tr=[];te=[]
  for k,(f,t) in rsizes.items():
   q=rng.permutation(np.flatnonzero(y==k));tr.extend(q[:f]);te.extend(q[f:f+t])
  random.append(test_eval(S,y,p,np.asarray(tr),np.asarray(te)))
 E={}
 for k,(f,t) in rsizes.items():
  nk=sum(y==k)
  def prob_no_fit(m):
   # Conditional on one patient slice being in test, choose f training slices from N-1.
   return math.prod((nk-1-f-i)/(nk-1-i) for i in range(m-1)) if m<=nk-f else 0.
  expected=sum(m*t/nk*(1-prob_no_fit(m)) for (_,v),m in C.items() if v==k)
  E[labels[k]]={'n_source_slices':int(nk),'n_test':t,'n_training':f,'expected_test_slices_with_patient_also_in_fit':float(expected)}
 summary=lambda r:{k:{'mean':float(np.mean([x[k] for x in r])),'min':float(min(x[k] for x in r)),'max':float(max(x[k] for x in r))}
                    for k in ('accuracy','balanced_accuracy','nearest_training_image_same_patient','test_images_with_any_same_patient_in_fit',
                              'test_images','test_donors','test_patients_also_in_fit')}
 people_stratified=[]
 for seed in range(20):
  rng=np.random.default_rng(seed)
  tr=[];te=[]
  for k in rsizes:
   pp=rng.permutation(sorted(set(p[y==k])))
   n=len(pp);ntest=max(1,round(n/10));nfit=round(n*0.8)
   tr.extend(np.flatnonzero(np.isin(p,pp[:nfit])))
   te.extend(np.flatnonzero(np.isin(p,pp[nfit:nfit+ntest])))
  people_stratified.append(test_eval(S,y,p,np.asarray(tr),np.asarray(te)))
 return {'archive':h,'n_slices':len(y),'n_patient_tokens':len(set(p)),
         'slice_sizes':[[list(k),v] for k,v in Counter(x[3] for x in r).most_common(8)],
         'distinct_label_patient_pairs':len(C),'label_class':{labels[k]:{'slices':int(sum(y==k)),'people':len(set(p[y==k]))}
                                                              for k in sorted(set(y))},
         'n_people_with_slices_assigned_to_multiple_original_folds':sum(len(set(fold[p==a]))>1 for a in set(p)),
         'test_slices_linked_to_fit_under_uniform_80_10_10_declared_counts':E,
         'official_cvind_patient_fold_results':original,'official_cvind_patient_fold_summary':summary(original),
         'slicewise_split_seeds_0_19_summary':summary(random), 'patientwise_split_seeds_0_19_summary':summary(people_stratified)}

EXTERNAL='https://www.kaggle.com/api/v1/datasets/download/masoudnickparvar/brain-tumor-mri-dataset?datasetVersionNumber='
CLASSES={'notumor':0,'meningioma':1,'glioma':2,'pituitary':3}
def load_jpeg_pool(ver):
 url=EXTERNAL+str(ver); b=get(url);meta={'url':url,'bytes':len(b),'sha256':sha256(b).hexdigest()}
 out=[]
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  for p in z.namelist():
   if not re.search(r'\.(jpg|jpeg|png)$',p,re.I):continue
   units=p.lower().split('/')
   klass=CLASSES.get(units[-2])
   if klass is None:continue
   with Image.open(io.BytesIO(z.read(p))) as mm:
    im=mm.convert('L')
    out.append((units[-3],klass,rescale(im,32),rescale(im,96),fingerprint(im)))
 return ver, out, meta
def transform(a,rot,flip):
 return (np.rot90(a,k=rot,axes=(-2,-1))[...,::-1] if flip else np.rot90(a,k=rot,axes=(-2,-1)))
def cross_atlas(r, version, external, external_meta):
 RF=np.asarray([x[2] for x in r]).reshape((-1,32,32)); RH=np.asarray([x[4] for x in r]).reshape((-1,96,96))
 rr=[(f,i) for i,x in enumerate(r) for f in x[5]]
 P=defaultdict(set)
 for f,i in rr:P[f].add(i)
 Q=np.asarray([x[2] for x in external]);HH=np.asarray([x[3] for x in external])
 choices=[(i,j) for i in range(4) for j in range(2)]
 Z=np.zeros((len(Q),len(RF)),dtype=np.float32)-2
 ori=np.zeros_like(Z,dtype=np.int8)
 for k,(rot,flip) in enumerate(choices):
  ss=Q@np.ascontiguousarray(transform(RF,rot,flip).reshape((-1,1024))).T
  hit=ss>Z;Z[hit]=ss[hit];ori[hit]=k
 it=Z.argmax(1);lo=Z[np.arange(len(Q)),it];wh=ori[np.arange(len(Q)),it]
 Z[np.arange(len(Q)),it]=-2
 gap=lo-Z.max(1)
 top=[]
 for i,j in enumerate(it):
  rot,flip=choices[wh[i]]
  hi=float(np.dot(HH[i],transform(RH[j],rot,flip).ravel()))
  exact=P[external[i][-1]]
  j=int(j);t=external[i][1]
  top.append((external[i][0],t,j,float(lo[i]),hi,float(gap[i]),len(exact)==1,r[j][1]==t,any(r[k][1]==t for k in exact)))
 b={}
 for name, l,h,g in [('conservative',.999,.998,.002),('strict',.9997,.999,.003),('very_strict',.9999,.9995,.003)]:
  control=[x for x in top if x[1]==0 and x[3]>=l and x[4]>=h and x[5]>=g]
  matched=[x for x in top if x[1]!=0 and x[3]>=l and x[4]>=h and x[5]>=g]
  distinct={x[2] for x in matched}
  b[name]={'threshold_32':l,'threshold_96':h,'runner_up_32_min_gap':g,'matched_external':len(matched),
      'distinct_source_slices':len(distinct),'distinct_source_people':len({r[i][0] for i in distinct}),
      'matched_labels_consistent':sum(x[-2] for x in matched),'nominal_no_tumor_control_matching':len(control),
      'matching_class_split_rows':dict(Counter(f'{x[0]}_{x[1]}' for x in matched)),
      'least_fine_similarity':min((x[4] for x in matched),default=None)}
 rng_counts=Counter(f'{x[0]}_{x[1]}' for x in external)
 strict=b['strict']['matching_class_split_rows']
 role_options={'whole_public_archive':('training','testing'),'official_testing_folder_only':('testing',)}
 lower={}
 for role,rr in role_options.items():
  M={}
  for key in ('meningioma','glioma','pituitary'):
   c=CLASSES[key]
   n=sum(rng_counts[f'{s}_{c}'] for s in rr);m=sum(strict.get(f'{s}_{c}',0) for s in rr)
   M[key]={'pool':n,'candidate_links':m,'lower_bound_for_100':max(0,100-(n-m))}
  lower[role]={'classes':M,'total_lower_bound':sum(x['lower_bound_for_100'] for x in M.values())}
 return {'external_source':external_meta,'pool_counts':dict(rng_counts),
         'strict_links_lower_bound_given_100_per_tumor_class':lower,
         'equal_native_size_and_exported_grayscale_pixels':{
             'n_with_unique_source':sum(x[-3] for x in top if x[1]!=0),'n_equal_with_compatible_class':sum(x[-1] for x in top if x[1]!=0),
             'class_split_rows_with_unique_source':dict(Counter(f'{x[0]}_{x[1]}' for x in top if x[-3] and x[1]!=0))},
         'registered_similarity_tiers':b}
if __name__=='__main__':
 with ThreadPoolExecutor(4) as exec:
  fa=exec.submit(orig); f1=exec.submit(load_jpeg_pool,1); f2=exec.submit(load_jpeg_pool,2)
  r,fold,h=fa.result();summary=analyze(r,fold,h)
  summary['external_whole_pool_candidate_provenance']={str(q[0]):cross_atlas(r,*q) for q in (f1.result(),f2.result())}
 print(json.dumps(summary,ensure_ascii=False))
