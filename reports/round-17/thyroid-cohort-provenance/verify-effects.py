import concurrent.futures as f, numpy as np, urllib.request as u, gzip, io, hashlib,json,csv,collections,re,statistics
IDS=("GSE33630","GSE35570","GSE29265","GSE60542")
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

from scipy.stats import mannwhitneyu, ttest_ind, ttest_rel
def platform():
 url='https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz'
 b=u.urlopen(url,timeout=45).read()
 s=gzip.decompress(b).decode('utf-8','replace')
 ls=s[s.index('!platform_table_begin'):].splitlines()[1:-1]
 r=csv.DictReader(ls,delimiter='\t');out={}
 for t in r:
  if t.get('Gene symbol'):out[t['ID']]=t['Gene symbol'].split(' /// ')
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
def tests_roc(M,mapping,exclude):
 id='GSE35570';_,samples,sigs,_=M[id]; ia={s['gsm']:i for i,s in enumerate(samples)}; labels=np.array([group(id,s) for s in samples])
 gene_names='TFF3 MMRN1 WDR72 GPM6A LGALS1 ODAM TMEM139 TCEAL2 LOC646736 ITGA2'.split()
 groups={}
 for k,exclude_ids in exclude.items():
  keep=np.array([s['gsm'] not in exclude_ids for s in samples]); pg=(labels=='PTC') & keep; ng=(labels=='N') & keep
  groups[k]=(pg,ng); 
 ps=probe_summary(sigs,gene_names); out={}
 for gene,probes in ps.items():
  contrast=1 if gene in ['ITGA2','LGALS1'] else -1
  mat=fold(np.stack([sigs[p] for p in probes])); summary={'probes':probes,'sign':int(contrast),'aucs':{}}
  for k,(pg,ng) in groups.items():
   summary['aucs'][k]={}
   for j,p in enumerate(probes+['median']):
    v=mat[j] if p!='median' else np.median(mat,axis=0)
    est,ci=boot_pairwise_ci(v[pg],v[ng],contrast)
    summary['aucs'][k][p]=[est,*ci]
    if p=='median':summary['aucs'][k]['cluster_boot_95pct']=cluster_ci(v,pg,ng,contrast,samples);
  out[gene]=summary
 return {'denominators':{k:[int(pg.sum()),int(ng.sum())] for k,(pg,ng) in groups.items()},'results':out}
def tests_Gland(M,mapping,exclude):
 parts={}; out={}
 base=set.intersection(*(set(M[id][2]) for id in ('GSE33630','GSE35570','GSE60542','GSE29265')))
 idx=sorted(base)
 for id in ('GSE33630','GSE35570','GSE60542','GSE29265'):
  _,samples,sigs,_=M[id]; X=fold(np.stack([sigs[p] for p in idx])); labs=np.array([group(id,s) for s in samples]); ordinary=np.ones(len(samples),dtype=bool)
  if id=='GSE29265':
   # GEO identifies hospital sporadic samples either PTC# or NPTC# (ten of each).
   ordinary=np.array([bool(re.fullmatch(r'N?PTC\d+',s['name'].split()[-1])) for s in samples])
  if id=='GSE60542':
   pick=[]
   for i,s in enumerate(samples):
    s1=s['name'].split(',')[0]
    if labs[i] in ('PTC','N') and bool(re.fullmatch(r'\d+-(?:PT-N[01]|N[12]?)',s1)):
     k=(int(re.match(r'\d+',s1)[0]),labs[i])
     if k not in pick: pick.append(k)
   back={}
   for i,s in enumerate(samples):
    if labs[i] not in ('PTC','N'):continue
    subject=s['name'].split('-',1)[0]
    hit=re.fullmatch(r'(\d+)([a-z]?)',subject)
    key=(int(hit[1]),labs[i])
    candidate=(bool(hit[2]),s['name'].split(',')[0].endswith('N2'),i)
    if key not in back or candidate<back[key]:back[key]=candidate
   one=np.zeros(len(samples),dtype=bool);one[[v[-1] for v in back.values()]]=True
  masks={'ordinary':ordinary}
  if id=='GSE35570':
   for k,v in exclude.items():
    masks[k]=np.array([s['gsm'] not in v for s in samples])
  if id=='GSE60542':masks['single_per_person_per_tissue']=one
  for k,keep in masks.items():
   cs=(labs=='PTC')&keep; ns=(labs=='N')&keep
   if id=='GSE33630':out['gse33630_counts']=[int(cs.sum()),int(ns.sum())]
   scores=stattests(X,cs,ns); out[id+' '+k]={'n':[int(cs.sum()),int(ns.sum())]}
   for crit in ('nominal','FDR'):
    de=((np.abs(scores[0])>1) & (scores[1 if crit=='nominal' else 2]<.05))
    sigs={(idx[j],int(np.sign(scores[0][j]))) for j in np.flatnonzero(de)}
    out[id+' '+k][crit]=len(sigs); parts[(id,k,crit)]=sigs
 # Intersections require same direction and same probe. This is a sensitivity assay.
 main=['GSE33630','GSE35570','GSE60542','GSE29265']; sc={}
 for k in ['ordinary',*exclude]:
  for crit in ('nominal','FDR'):
   for d in ('ordinary','single_per_person_per_tissue'):
    keys=[(i, k if i=='GSE35570' else (d if i=='GSE60542' else 'ordinary'),crit) for i in main]
    v=set.intersection(*(parts[q] for q in keys))
    sc[(k,crit,d)] = v
 result={}
 for (k,crit,d),v in sc.items():
  orig=sc['ordinary',crit,'ordinary']
  result[" / ".join((k,crit,d))]={'count':len(v),'retained':len(v&orig),'lost':len(orig-v),'gained':len(v-orig),'annotated_genes':len({g for p,_ in v for g in mapping.get(p,[])})}
 return {'probe_universe':len(idx),'cohorts':out,'intersections':result}
def tests_met(M,mapping,exclude):
 out={}
 for id in ('GSE29265','GSE33630','GSE35570'):
  _,s,a,h=M[id]; gs=sorted(p for p in a if 'METTL7B' in mapping.get(p,[])) if id!='GSE129562' else sorted(p for p in a if p in ('METTL7B','196410'))
  if not gs and id=='GSE129562':continue
  labs=np.array([group(id,x) for x in s]); X=fold(np.stack([a[p] for p in gs]))
  keep0=np.ones(len(s),dtype=bool)
  if id=='GSE35570':keep0=np.array(['not exposed' in v['name'] or v['source'].startswith('normal') for v in s])
  selections={'ordinary':keep0}
  if id=='GSE35570':
   for k,v in exclude.items():selections[k]=keep0 & np.array([sg['gsm'] not in v for sg in s])
  out[id]={}
  for k,keep in selections.items():
   cs=(labs=='PTC')&keep;ns=(labs=='N')&keep
   fc,p,q=stattests(X,cs,ns)
   out[id][k]={'n':[int(cs.sum()),int(ns.sum())],'probes':{r:[float(fc[j]),float(p[j]),auc(X[j,cs],X[j,ns])] for j,r in enumerate(gs)}}
 return out
def tests_CCL21(M,mapping):
 id='GSE60542';_,s,x,_=M[id]; gs=sorted(p for p in x if 'CCL21' in mapping.get(p,[]));labels=np.array([group(id,k) for k in s]);groups={}
 for i,k in enumerate(s):
  first=k['name'].split(',',1)[0]; match=re.match(r'^(\d+)([a-z]?)-',first)
  if not match:continue
  p=(int(match[1]),labels[i]); tier=(bool(match[2]),first.endswith(('N2','LNM2')),i)
  if p not in groups or tier<groups[p]:groups[p]=tier
 paired={a:sorted(set(k for k,c in groups if c==a)&set(k for k,c in groups if c=='PTC')) for a in ('N','LNM')}
 results={}
 for pr in gs:
  v=fold(x[pr][None,:])[0];r={}
  for ctl in ('N','LNM'):
   idlist=paired[ctl]; tc=groups; j=[tc[(k,'PTC')][-1] for k in idlist];l=[tc[(k,ctl)][-1] for k in idlist]
   old_a=v[labels=='PTC'];old_b=v[labels==ctl]
   r[ctl]={'all_n':[len(old_a),len(old_b)],'all_fc':float(np.mean(old_a)-np.mean(old_b)),'all_p':float(ttest_ind(old_a,old_b,equal_var=False).pvalue),'paired_n':len(j),'paired_fc':float(np.mean(v[j]-v[l])),'paired_p':float(ttest_rel(v[j],v[l]).pvalue)}
  results[pr]=r
 return {'groups':{k:int((labels==k).sum()) for k in np.unique(labels)},'n_people_by_tissue':dict(collections.Counter(k[1] for k in groups)),'results':results}
def main():
 global mapping
 mapping,ann=platform()
 with f.ThreadPoolExecutor(5) as ex:M={i:(i,s,a,h) for i,s,a,h in ex.map(sm,IDS)}
 a,b=M['GSE33630'][1],M['GSE35570'][1]
 def num(s):
  z=re.fullmatch(r'(?:GR_(?:N_)?)?(\d+)[TN]?',s['name'].upper().rsplit('-',1)[-1]);return z[1] if z else None
 def item(s,i):
  return (num(s),group(i,s))
 first={item(s,'GSE33630'):s for s in a if num(s)}
 mapped={s['gsm'] for s in b if item(s,'GSE35570') in first}
 # One GSE33630 mirrored title pair mixes 103T/130T; strict counts put it aside.
 strict={s['gsm'] for s in b if s['gsm'] in mapped and num(s)!='103'}
 cases={num(s) for s in a if num(s)}
 subject={s['gsm'] for s in b if num(s) in cases}
 # Exact count not equated to prior disclosed 65; neither audit threshold requires the ambiguous 501N/280N.
 extended=subject|{s['gsm'] for s in b if num(s)=='280'}
 excludes={'strict_tissue':strict,'mapped_tissue':mapped,'shared_case_codes':subject,'plus_candidate_case':extended}
 assert [len(v) for v in excludes.values()]==[64,65,67,69]
 roc=tests_roc(M,mapping,{'ordinary':set(),**excludes})
 print('RESULT',json.dumps({'annotation':ann,'gsm_removals':{k:sorted(v) for k,v in excludes.items()},'matrix_sources':{i:h for i,_,_,h in M.values()},'roc':roc,'gland':tests_Gland(M,mapping,excludes),'METTL7B':tests_met(M,mapping,excludes),'CCL21':tests_CCL21(M,mapping)},separators=(',',':'),allow_nan=False),flush=True)
if __name__=='__main__':main()
