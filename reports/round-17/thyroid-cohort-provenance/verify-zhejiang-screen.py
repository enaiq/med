import concurrent.futures as f, numpy as np, urllib.request as u, gzip, io, hashlib,json,csv,collections,re,statistics
IDS=("GSE33630","GSE35570","GSE29265","GSE129562")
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
   elif (row[0][:1].isdigit() or row[0].startswith('ILMN_')) and len(row)==len(title)+1:
    try:arr[row[0]]=np.array(row[1:],dtype=np.float64);j+=1
    except ValueError:pass
  names=S['!Sample_title'][0]; links=S.get('!Sample_supplementary_file',[[]])[0]; meta=S.get('!Sample_characteristics_ch1',[]); source=S['!Sample_source_name_ch1'][0]
  D=[{'gsm':i,'name':n,'source':source[k], 'first_chars':[v[k] for v in meta[:4]],'file':links[k] if links else ''} for k,(i,n) in enumerate(zip(title,names))]
 return id,D,arr,{'source':url(id,'matrix'),'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'series':summaries}

from scipy.stats import mannwhitneyu, ttest_ind, ttest_rel
def platform(platform_id='GPL570'):
 url=f'https://ftp.ncbi.nlm.nih.gov/geo/platforms/{platform_id[:-3]}nnn/{platform_id}/annot/{platform_id}.annot.gz'
 b=u.urlopen(url,timeout=45).read()
 s=gzip.decompress(b).decode('utf-8','replace')
 ls=s[s.index('!platform_table_begin'):].splitlines()[1:-1]
 r=csv.DictReader(ls,delimiter='\t');out={}
 for t in r:
  if t.get('Gene symbol'):out[t['ID']]=re.split(r'\s*///\s*',t['Gene symbol'])
 return out,{"url":url,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"keys":r.fieldnames}
def fold(x):
 if np.nanmedian(x)>40: return np.log2(np.maximum(x,0.001))
 return x
def auc(yA,yB,sign=1):
 return float(mannwhitneyu(sign*yA,sign*yB,alternative='two-sided').statistic/(len(yA)*len(yB)))
def group(id,s):
 if id=='GSE33630':return 'ATC' if s['name'].startswith('ATC') else ('PTC' if s['name'].endswith('T') else 'N')
 if id=='GSE35570':return 'PTC' if s['source'].startswith('PTC') else 'N'
 if id=='GSE60542':return {'Papillary thyroid carcinoma':'PTC','Normal thyroid':'N','Lymph node metastasis':'LNM'}.get(s['name'].split(',')[1],'Other')
 if id=='GSE29265':return 'ATC' if s['name'].startswith('Anaplastic') else ('PTC' if s['source']=='tumor' else 'N')
 if id=='GSE65144':return 'ATC' if s['source']=='Anaplastic Thyroid Carcinoma' else 'N'
 raise ValueError(id)
def stattests(X,case,control):
 a=X[:,case];b=X[:,control]; x=ttest_ind(a,b,axis=1,equal_var=False,nan_policy='omit').pvalue; q=bh(x)
 return a.mean(1)-b.mean(1),x,q
def bh(p):
 p=np.nan_to_num(np.asarray(p),nan=1.);i=np.argsort(p);scaled=p[i]*len(p)/np.arange(1,len(p)+1)
 out=np.empty_like(p);out[i]=np.minimum(np.minimum.accumulate(scaled[::-1])[::-1],1)
 return out
def probe_summary(sigs,genes):
 nmap={g:[] for g in genes}
 for pr in sigs:
  for g in genes:
   if g in mapping.get(pr,[]):nmap[g].append(pr)
 return nmap
def boot_pairwise_ci(yA,yB,sign=1):
 x=sign*yA[:,None]-sign*yB[None,:];wins=(x>0)+.5*(x==0)
 vals=wins.mean(1),wins.mean(0)
 est=float(wins.mean());se=np.sqrt(np.var(vals[0],ddof=1)/len(yA)+np.var(vals[1],ddof=1)/len(yB))
 return est,[float(max(0,est-1.95996398454*se)),float(min(1,est+1.95996398454*se))]
def cluster_ci(v, pg, ng, signs, samples, reps=4000):
 ids=[re.fullmatch(r'(?:GR_(?:N_)?)?(\d+)[TN]?',s['name'].upper().rsplit('-',1)[-1])[1] for s in samples]
 visible={k:j for j,k in enumerate(sorted({k for k, ok in zip(ids,pg|ng) if ok}))}
 ii=np.array([visible[k] for k,ok in zip(ids,pg) if ok]); jj=np.array([visible[k] for k,ok in zip(ids,ng) if ok])
 rng=np.random.default_rng(17019);num=len(visible);weights=rng.multinomial(num,np.ones(num)/num,size=reps)
 x=signs*(v[pg,None]-v[None,ng]); wins=(x>0)+.5*(x==0)
 a=weights[:,ii];b=weights[:,jj];d=a.sum(1)*b.sum(1); keep=d>0
 z=((a@wins)*b).sum(1)[keep]/d[keep]; return [float(t) for t in np.quantile(z,[.025,.975])]

from scipy.stats import t as tdist
from scipy.special import digamma,polygamma
from scipy.optimize import brentq
def moderated(Y,is_case):
 A=Y[:,is_case];B=Y[:,~is_case];na,nb=A.shape[1],B.shape[1];df=na+nb-2
 a,b=A.mean(1),B.mean(1);fc=a-b
 raw=((A-a[:,None])**2).sum(1)+((B-b[:,None])**2).sum(1);s2=raw/df
 s2=np.maximum(s2,1e-5*np.median(s2[s2>0]));e=np.log(s2)-digamma(df/2)+np.log(df/2)
 excess=np.var(e,ddof=1)-float(polygamma(1,df/2))
 if excess>0:
  d0=2*brentq(lambda k:float(polygamma(1,k))-excess,1e-5,1e8)
  s0=np.exp(np.mean(e)+digamma(d0/2)-np.log(d0/2))
  mod=(d0*s0+df*s2)/(d0+df); tot=min(df+d0,df*len(s2))
 else:
  d0=None;s0=np.exp(np.mean(e));mod=s0;tot=df*len(s2)
 stat=fc/np.sqrt(mod*(1/na+1/nb));return fc,2*tdist.sf(np.abs(stat),tot),[d0,float(s0),float(tot)]
def select(M,platforms):
 out={}
 a,b=M['GSE33630'][1],M['GSE35570'][1]
 def case(s):
  x=re.fullmatch(r'(?:GR_(?:N_)?)?(\d+)[TN]?',s['name'].upper().rsplit('-',1)[-1]);return x[1] if x else None
 shared={q for s in a if (q:=case(s))}
 sets={}
 for i,ss,ar,h in M.values():
  label=np.asarray([('N' if 'normal' in s['name'].lower() else 'PTC') if i=='GSE129562' else group(i,s) for s in ss])
  picks={'published':label!='ATC'}
  if i=='GSE35570':
   yes=np.asarray(['not exposed' in s['name'] or s['source'].startswith('normal') for s in ss])
   pres=np.asarray([case(s) in shared for s in ss])
   picks={'published':picks['published']&yes,'held_out_codes':picks['published']&yes&~pres}
  mp=platforms[1 if i=='GSE129562' else 0][0]
  if i=='GSE129562' and sum(label=='N')!=8:
   # Series labels have explicit paired identifiers: standard N/normal rather than ambiguous healthy.
   raise ValueError([s['name'] for s in ss])
  PS=sorted(set(ar)&set(mp)); GX=fold(np.stack([ar[p] for p in PS])); med=np.median(GX,axis=1)
  pool=collections.defaultdict(list)
  for k,p in enumerate(PS):
   if len(mp[p])==1:
    z=mp[p][0].strip()
    if z and re.fullmatch(r'[A-Za-z0-9_.-]+',z):pool[z].append(k)
  sy=sorted(pool)
  U=np.stack([np.mean(GX[pool[g]],axis=0) for g in sy])
  V=GX[[max(pool[g],key=lambda ix:(med[ix],PS[ix])) for g in sy]]
  out[i]={'samples':int(len(ss)),'genes':len(sy),'data':h,'top':{}}
  for choice,m in picks.items():
   yl=label[m]=='PTC'
   for agr,y in [('average',U),('largest_overall_median',V)]:
    fc,p,par=moderated(y[:,m],yl); w=[j for j in range(len(sy)) if fc[j]>0 and p[j]<.001]
    for ord in ('p','fc'):
     j=sorted(w,key=lambda j:(p[j],-fc[j],sy[j]) if ord=='p' else (-fc[j],p[j],sy[j]))
     sets[i,choice,agr,ord]=set(sy[k] for k in j[:50]); out[i]['top'][choice,agr,ord]=[sy[k] for k in j[:50]]
    k=sy.index('METTL7B') if 'METTL7B' in sy else -1
    cs=out[i].setdefault('METTL7B',{});cs[choice,agr]=[int(yl.sum()),int((~yl).sum()),par,float(fc[k]),float(p[k]),j.index(k)+1 if k in j else None]
  out[i]['top']={'/'.join(k):v for k,v in out[i]['top'].items()}
  out[i]['METTL7B']={'/'.join(k):v for k,v in out[i]['METTL7B'].items()}
 intersections={}
 for o in ('p','fc'):
  for a in ('average','largest_overall_median'):
   for c in ('published','held_out_codes'):
    intersections[(o,a,c)]=set.intersection(*(sets[i,c if i=='GSE35570' else 'published',a,o] for i in IDS))
 return out,{'/'.join(k):sorted(v) for k,v in intersections.items()}
if __name__=='__main__':
 with f.ThreadPoolExecutor(4) as ex:M={i:(i,s,a,h) for i,s,a,h in ex.map(sm,IDS)}
 plats=[platform(i) for i in ('GPL570','GPL10558')]
 out,sets=select(M,plats)
 print('ZJ',json.dumps({'platforms':[k[1] for k in plats],'detail':out,'intersection':sets},separators=(',',':'),allow_nan=False))
