import urllib.request as u,re,json,csv,collections,concurrent.futures as f,hashlib,tarfile,gzip,io
base='https://www.cbioportal.org/api'
study_ids=['thca_tcga','thca_tcga_pub','thca_tcga_pan_can_atlas_2018','thca_mskcc_2016']
def get(path):
 url=(base+path) if path.startswith('/') else path
 r=u.urlopen(u.Request(url,headers={'Accept':'application/json','User-Agent':'Mozilla/5.0'}),timeout=18)
 b=r.read(); return json.loads(b),{'source':r.url,'sha':hashlib.sha256(b).hexdigest(),'bytes':len(b)}

import numpy as np
from scipy.stats import chi2
from statistics import median
def lr(ids,clinical,positive,t,e):
 D=[];E=[];G=[]
 for k in sorted(ids):
  x=clinical.get(k,{})
  if t not in x or e not in x or x[e] not in ('0:LIVING','1:DECEASED','0:DiseaseFree','1:Recurred/Progressed','0:CENSORED','1:PROGRESSION'):
   continue
  try:
   val=float(x[t]); D.append(val); E.append(x[e].startswith('1:'));G.append(k in positive)
  except ValueError:pass
 D=np.array(D);E=np.array(E);G=np.array(G)
 if G.sum()==0 or (~G).sum()==0:return None
 oe=var=0.
 for x in np.unique(D[E]):
  r=D>=x; dr=(D==x)&E;n=r.sum();n1=(r&G).sum();d=dr.sum();d1=(dr&G).sum()
  oe+=d1-n1*d/n
  if n>1:var+=n1*(n-n1)*d*(n-d)/(n*n*(n-1))
 if var==0:return None
 return [int(G.sum()),int((~G).sum()),int((G&E).sum()),int((~G&E).sum()),float(chi2.sf(oe**2/var,1))]
def task(id):
 PS={'raw':'rna_seq_v2_mrna','dip':'rna_seq_v2_mrna_median_Zscores','allref':'rna_seq_v2_mrna_median_all_sample_Zscores'}
 if 'pan_can' in id:PS['normal']='rna_seq_v2_mrna_median_all_sample_ref_normal_Zscores'
 paths={k:f'/molecular-profiles/{id}_{v}/molecular-data?sampleListId={id}_rna_seq_v2_mrna&entrezGeneId=6366&projection=SUMMARY' for k,v in PS.items()}
 paths['mut']=f'/molecular-profiles/{id}_mutations/mutations?sampleListId={id}_sequenced&entrezGeneId=6366&projection=SUMMARY'
 paths.update({k:f'/sample-lists/{id}_{n}/sample-ids' for k,n in [('all','all'),('cnaesq','cnaseq'),('three','3way_complete')]})
 for k in ('OS_STATUS','OS_MONTHS','DFS_STATUS','DFS_MONTHS','PFS_STATUS','PFS_MONTHS'):
  paths[k]=f'/studies/{id}/clinical-data?clinicalDataType=PATIENT&attributeId={k}&projection=SUMMARY&pageSize=30000'
 def get2(kv):
  p,x=kv
  try:return p,*get(x)
  except Exception as e:return p,[],{'e':repr(e),'source':x}
 out={}
 with f.ThreadPoolExecutor(6) as ex:
  for k,rows,m in ex.map(get2,paths.items()):out[k]=(rows,m)
 H={}; statuses={}
 for field in ('OS_STATUS','OS_MONTHS','DFS_STATUS','DFS_MONTHS','PFS_STATUS','PFS_MONTHS'):
  rows=out[field][0]
  for x in rows:
   if x['clinicalAttributeId']!=field:continue
   H.setdefault(x['patientId'],{})[field]=x['value']
  if field.endswith('STATUS'): statuses[field]=dict(collections.Counter(h[field] for h in H.values() if field in h))
 scores={k:{r['sampleId']:r['value'] for r in out[k][0]} for k in PS}
 mutation={r['sampleId'] for r in out['mut'][0]}
 payload={'sampleListId':id+'_cna','entrezGeneIds':[6366]}
 for k in ('HOMDEL','AMP'):
  url=base+f'/molecular-profiles/{id}_gistic/discrete-copy-number/fetch?alterationType={k}&projection=SUMMARY'
  try:
   q=u.Request(url,data=json.dumps(payload).encode(),headers={'Content-Type':'application/json','Accept':'application/json'})
   with u.urlopen(q,timeout=12) as r:bb=r.read();m={'source':r.url,'sha':hashlib.sha256(bb).hexdigest(),'bytes':len(bb)}
   out[k]=(json.loads(bb),m)
  except Exception as e:out[k]=([],{'e':repr(e),'source':url})
 alteration=mutation|{r['sampleId'] for k in ('HOMDEL','AMP') for r in out[k][0] if r.get('entrezGeneId')==6366}
 tests={}
 for samplelist in ('all','rna_only','three','cnaesq'):
  for k,v in scores.items():
   sampleids=set(out[samplelist][0]) if samplelist!='rna_only' else set(v)
   for tri in ['gt2','abs2','abs2_dna','median','dna']:
    if tri=='median' and not v:continue
    m=median(v.values()) if v else 0
    match={'gt2':lambda x:x>2,'abs2':lambda x:abs(x)>2,'abs2_dna':lambda x:abs(x)>2,'median':lambda x:x>m,'dna':lambda x:False}[tri]
    group={i for i,val in v.items() if match(val)}
    if tri in ('dna','abs2_dna'):group|=alteration
    tocase=lambda arr:{x[:12] for x in arr}
    dd=tocase(sampleids&set(v) if tri!='dna' else sampleids);g=tocase(group)
    a=lr(dd,H,g,'OS_MONTHS','OS_STATUS'); b=lr(dd,H,g,'DFS_MONTHS','DFS_STATUS'); j=lr(dd,H,g,'PFS_MONTHS','PFS_STATUS')
    if a or b or j:tests['/'.join([samplelist,k,tri])]=[a,b,j]
 return {'study':id,'statuses':statuses,'counts':{k:len(v[0]) for k,v in out.items()},'sources':{k:v[1] for k,v in out.items()},'tests':tests}
with f.ThreadPoolExecutor(2) as ex:
 for v in ex.map(task,study_ids[:3]):print('CBIO',json.dumps(v,separators=(',',':')),flush=True)
