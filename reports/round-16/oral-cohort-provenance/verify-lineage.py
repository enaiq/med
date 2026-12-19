#!/usr/bin/env python3
import urllib.request,hashlib,gzip,io,csv,re,json,concurrent.futures,collections
import numpy as np
FTP='https://ftp.ncbi.nlm.nih.gov/geo/'
G=('GSE30784','GSE41613','GSE42743','GSE23558','GSE37991')
def req(u,extra=None):
 a={'User-Agent':'Mozilla/5.0'}
 if extra:a.update(extra)
 return urllib.request.urlopen(urllib.request.Request(u,headers=a),timeout=55)
def dl(u):
 with req(u) as f:return f.read()
def digest(b):return hashlib.sha256(b).hexdigest()
def matrix(g,picking=range(0,110000,13)):
 u=FTP+f'series/{g[:-3]}nnn/{g}/matrix/{g}_series_matrix.txt.gz'
 b=dl(u);m=collections.defaultdict(list)
 Q={};pick=set(picking);full={}
 with gzip.open(io.BytesIO(b),'rt',encoding='latin1') as f:
  for l in f:
   if l.startswith('!Sample_'):
    k,*v=next(csv.reader([l],delimiter='\t'));m[k[8:]].append(v)
   elif l.startswith('!series_matrix_table_begin'):break
  hdr=next(csv.reader([next(f)],delimiter='\t'))[1:];assert hdr==m['geo_accession'][0]
  for j,l in enumerate(f):
   if l.startswith('!series_matrix_table_end'):break
   if j not in pick:continue
   a,s=l.rstrip('\r\n').split('\t',1);row=s.split('\t')
   Q[a.strip('"')]=[float(z.strip('"')) if z.strip('"').casefold() not in ('null','na','') else np.nan for z in row]
  k=collections.defaultdict(dict)
  for j,i in enumerate(hdr):
   for d in ('title','source_name_ch1','supplementary_file','platform_id'):
    k[i][d]=[x[j] for x in m[d] if x[j]]
   for z in m['characteristics_ch1']:
    a,yes,s=z[j].partition(':')
    if yes:k[i][a.strip().lower()]=s.strip()
 return u,digest(b),dict(k),Q
def num(m):
 a=re.search(r'[# ](\d+)$',m['title'][0]);return int(a[1]) if a else None
def url(m):
 p=[z for z in m['supplementary_file'] if z.casefold().endswith('.cel.gz')]
 return p[0].replace('ftp:','https:',1) if len(p)==1 else None
def raw(items):
 i,u,j,v=items
 try:
  b,c=dl(u),dl(v);m,n=gzip.decompress(b),gzip.decompress(c)
  return {'GSE30784_GSM':i,'GSE41613_GSM':j,'url_a':u,'url_b':v,'raw_sha_a':digest(m),'raw_sha_b':digest(n),'a_bytes':len(m),'b_bytes':len(n),'exact_bytes':m==n,'gzip_sha_a':digest(b),'gzip_sha_b':digest(c)}
 except Exception as e:return {'GSE30784_GSM':i,'GSE41613_GSM':j,'error':str(e)}
with concurrent.futures.ThreadPoolExecutor(16) as p:
 D=dict(zip(G,p.map(matrix,G)))
 B=D['GSE30784'][2];V=D['GSE41613'][2];J={num(q):i for i,q in B.items()}
 info={}
 for g,(u,h,R,Q) in D.items():
  info[g]={'url':u,'sha256':h,'n':len(R),
    'group_counts':{k:dict(collections.Counter(m.get(k,'' if k not in ('source_name_ch1','platform_id') else [''])[0] if k in ('source_name_ch1','platform_id') else m.get(k,'') for m in R.values())) for k in ('source_name_ch1','platform_id','status','vital','tissue type','tu-vs-nl','oc vs. op')}}
 print('BASE',json.dumps(info,allow_nan=False),flush=True)
 match=[(k,J[num(q)],i,num(q)) for k,(i,q) in enumerate(V.items()) if num(q) in J]
 print('SUMMARY',len(match),sum(B[i].get('age','')==V[j].get('age','') for _,i,j,_ in match),sum(B[i].get('sex','')==V[j].get('sex','') for _,i,j,_ in match),collections.Counter(B[i].get('status') for _,i,j,_ in match),flush=True)
 P=sorted(set(D['GSE30784'][3])&set(D['GSE41613'][3]));x,y=map(np.array,([D[g][3][n] for n in P] for g in ('GSE30784','GSE41613')))
 h=np.isfinite(x).all(1)&np.isfinite(y).all(1);x=x[h];y=y[h]
 def cs(a,b):
  a=a-a.mean(0);b=b-b.mean(0)
  a/=np.linalg.norm(a,axis=0);b/=np.linalg.norm(b,axis=0)
  return a.T@b
 m0=cs(x,y);m1=cs(x-x.mean(1,keepdims=True),y-y.mean(1,keepdims=True));idx={i:k for k,i in enumerate(B)}
 for k,i,j,n in match:
  ii=idx[i];c0=float(m0[ii,k]);rr=m1[:,k];c1=float(rr[ii]);jj=np.argmax(rr);second=float(np.partition(rr,-2)[-2])
  print('MATCH',json.dumps({'GSE30784_GSM':i,'GSE41613_GSM':j,'sample_number':n,'expression_native_r':c0,'row_centered_r':c1,'next_r':second,'best_GSE30784':list(B)[jj],'source_malignant':B[i].get('status',''),'age_same':B[i].get('age')==V[j].get('age'),'sex_same':B[i].get('sex')==V[j].get('sex'),'url_a':url(B[i]),'url_b':url(V[j])}),flush=True)
 print('PROBES',len(P),int(h.sum()),flush=True)
 # evenly spaced accession titles, and one near top; limited first pass
 K=sorted(set([0,1,2,5,11,23,33,44,58,71,85,96])&set(range(len(match))))
 for r in p.map(raw,[(i,url(B[i]),j,url(V[j])) for kk in K for _,i,j,n in [match[kk]]]):
  print('RAW',json.dumps(r),flush=True)
