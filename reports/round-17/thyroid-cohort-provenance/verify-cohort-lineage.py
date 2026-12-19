import concurrent.futures as f, numpy as np, urllib.request as u, gzip, io, hashlib,json,csv,collections,re,statistics
IDS=("GSE33630","GSE35570")
def url(id,what):
 leaf=id[:-3]+'nnn'; base=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{leaf}/{id}/{what}/'
 return base+{'soft':f'{id}_family.soft.gz','matrix':f'{id}_series_matrix.txt.gz','suppl':f'{id}_RAW.tar'}[what]
def sm(id):
 b=u.urlopen(url(id,"matrix"),timeout=40).read()
 with gzip.GzipFile(fileobj=io.BytesIO(b)) as g:
  rows=csv.reader(io.TextIOWrapper(g,encoding='utf-8',errors='replace'),delimiter='\t')
  S={}; arr={}; j=0; title=[]; summaries=[]
  for row in rows:
   if not row:continue
   if row[0] in ('!Series_title','!Series_summary','!Series_overall_design','!Series_pubmed_id'):summaries.append(row)
   if row[0].startswith('!Sample_'):S.setdefault(row[0],[]).append(row[1:])
   elif row[0]=='ID_REF':title=row[1:]
   elif row[0][:1].isdigit() and len(row)==len(title)+1:
    try:arr[row[0]]=np.array(row[1:],dtype=np.float64);j+=1
    except ValueError:pass
  names=S['!Sample_title'][0]; links=S.get('!Sample_supplementary_file',[[]])[0]; meta=S.get('!Sample_characteristics_ch1',[]); source=S['!Sample_source_name_ch1'][0]
  D=[{'gsm':i,'name':n,'source':source[k], 'first_chars':[v[k] for v in meta[:4]],'file':links[k] if links else ''} for k,(i,n) in enumerate(zip(title,names))]
 return id,D,arr,{'source':url(id,'matrix'),'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'series':summaries}
def zprofile(X):
 if np.median(X)>40: X=np.log2(np.maximum(X,1e-3))
 X-=np.mean(X,axis=1,keepdims=True); X-=np.mean(X,axis=0); return X/(np.linalg.norm(X,axis=0)+1e-15)
def pairs(D1,D2):
 a,ad,x,_=D1;b,bd,y,_=D2
 probes=sorted(x.keys()&y.keys()); X=np.array([x[k] for k in probes]);Y=np.array([y[k] for k in probes]); good=np.isfinite(X).all(1)&np.isfinite(Y).all(1);X=X[good];Y=Y[good]; C=zprofile(X).T@zprofile(Y)
 def case_and_tissue(s,source):
  raw=s['name'].rsplit('-',1)[-1].upper()
  m=re.fullmatch(r'(?:GR_(?:N_)?)?(\d+)[TN]?',raw)
  if not m:return None
  if source=='a':t='T' if raw.endswith('T') else 'N'
  else:t='T' if s['source'].startswith('PTC') else 'N'
  return m[1]+t
 an={case_and_tissue(s,'a'):i for i,s in enumerate(ad) if case_and_tissue(s,'a')}; bn={case_and_tissue(s,'b'):i for i,s in enumerate(bd) if case_and_tissue(s,'b')}
 out=[]; used=set()
 for k in sorted(an.keys()&bn.keys()):
  i,j=an[k],bn[k]; used.add((i,j))
  out.append({'code':k,'a':ad[i],'b':bd[j],'residual_r':float(C[i,j]),'a_first':bd[C[i,:].argmax()]['name'],'b_first':ad[C[:,j].argmax()]['name'],'a_second_r':float(np.max(np.delete(C[i,:],j))),'b_second_r':float(np.max(np.delete(C[:,j],i)))})
 other=[]
 for i,j in zip(*np.where(C>.74)):
  if (i,j) in used:continue
  other.append([ad[i]['name'],bd[j]['name'],ad[i]['gsm'],bd[j]['gsm'],float(C[i,j]),bool(C[i,:].argmax()==j),bool(C[:,j].argmax()==i)])
 return {'a':a,'b':b,'n_probes':len(X),'n_match':len(out),'matches':out,'other':sorted(other,key=lambda v:-v[4])}
def main():
 with f.ThreadPoolExecutor(4) as ex:M={i:(i,s,a,h) for i,s,a,h in ex.map(sm,IDS)}
 a,b=(M[i] for i in IDS)
 q=pairs(a,b)
 assert q['n_match']==65 and q['n_probes']==54613
 q={**q,'matches':[{'gsm_33630':x['a']['gsm'],'gsm_35570':x['b']['gsm'],'tissue':x['code'][-1],'residual_r':x['residual_r'],'reciprocal':x['a_first']==x['b']['name'] and x['b_first']==x['a']['name'],'other_best_33630':x['a_second_r'],'other_best_35570':x['b_second_r']} for x in q['matches']]}
 q['other']=[{'gsm_33630':t[2],'gsm_35570':t[3],'r':t[4],'reciprocal':t[5] and t[6]} for t in q['other']]
 print(json.dumps(q,indent=2))
if __name__=='__main__': main()
