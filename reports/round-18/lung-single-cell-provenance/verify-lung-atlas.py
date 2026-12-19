import urllib.request as u,gzip,io,csv,collections,hashlib,re,zipfile,xml.etree.ElementTree as ET,json,concurrent.futures as f,sys
g='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE131nnn/GSE131907/'

def get(url):
 r=u.urlopen(u.Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=25);b=r.read()
 return b,{'url':r.url,'size':len(b),'sha256':hashlib.sha256(b).hexdigest()}
def xls(b):
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  n='http://schemas.openxmlformats.org/spreadsheetml/2006/main';q=lambda x:'{'+n+'}'+x
  shared=[]
  if 'xl/sharedStrings.xml' in z.namelist():
   for si in ET.fromstring(z.read('xl/sharedStrings.xml')).iter(q('si')):shared.append(''.join(v.text or '' for v in si.iter(q('t'))))
  tables={}
  for p in z.namelist():
   if not re.fullmatch('xl/worksheets/sheet[0-9]+.xml',p):continue
   rows=[]
   for row in ET.fromstring(z.read(p)).iter(q('row')):
    line=[]
    for c in row.findall(q('c')):
     v=c.find(q('v'));text=v.text if v is not None else ''.join(v.text or '' for v in c.iter(q('t')))
     if c.attrib.get('t')=='s':text=shared[int(text)]
     line.append([c.attrib['r'],text])
    rows.append(line)
   tables[p]=rows
 return tables

import numpy as np,itertools,tarfile
from scipy.stats import mannwhitneyu, fisher_exact,ttest_ind,wilcoxon
AN=g+'suppl/GSE131907_Lung_Cancer_cell_annotation.txt.gz'
FEAT=g+'suppl/GSE131907_Lung_Cancer_Feature_Summary.xlsx'
MAT=g+'matrix/GSE131907_series_matrix.txt.gz'
RAW=g+'suppl/GSE131907_Lung_Cancer_raw_UMI_matrix.txt.gz'
EXT='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE203nnn/GSE203360/suppl/GSE203360_RAW.tar'
EPI=('EPCAM','KRT8','KRT18','KRT19','KRT7'); IMM=('PTPRC','LST1','CD3D','NKG7')
PROL=('MKI67','TOP2A','UBE2C','CCNB1','CENPF','CDC20','BIRC5','NUSAP1')
HK=('GAPDH','ACTB','RPLP0','RPS18','PPIA','TBP','PSMB4','OAZ1','RPL13A')
EXTRA=('HMGB2','FOXM1','E2F7','HMGA1','HSPA1A','HSPA1B','IL7R','CD40LG','NDRG1','SFTPA1','SFTPA2','SFTPB','SFTPC','SFTPD','HMGB3','KRT6A','TMPRSS11E','PDK4')
genes=set(EPI+IMM+PROL+HK+EXTRA)
def native():
 with f.ThreadPoolExecutor(3) as ex:
  (b,ha),(sb,hs),(bm,hm)=list(ex.map(get,(AN,FEAT,MAT)))
 md=list(csv.DictReader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(b)),encoding='utf-8'),delimiter='\t'))
 rows=xls(sb)['xl/worksheets/sheet1.xml'][3:]; sample={}
 for ln in rows:
  x={re.sub(r'\d','',k):v for k,v in ln}
  if re.fullmatch(r'P\d+',x.get('B','')):sample[x['C']]={'p':x['B'],'type':x['D'],'stage':x['K'],'source_count':int(x['L'])}
 prompts={}
 for row in csv.reader(io.StringIO(gzip.decompress(bm).decode()),delimiter='\t'):
  if row and row[0] in ('!Sample_title','!Sample_geo_accession'):prompts[row[0]]=row[1:]
 for name,gsm in zip(prompts['!Sample_title'],prompts['!Sample_geo_accession']):
  sample[name]['gsm']=gsm
 return md,sample,{'annotation':ha,'feature':hs,'matrix_metadata':hm}
class Hist:
 def __init__(self,f):self.f=f;self.c=hashlib.sha256();self.n=0
 def read(self,n):
  b=self.f.read(n);self.c.update(b);self.n+=len(b);return b
def parse(gz,ext=False):
 h=gz.readline().decode().strip().split('\t')
 ids=h if ext else h[1:];seen={};k=0;sha={}
 for line in gz:
  name,_,v=line.partition(b'\t')
  key=name.decode('ascii','replace').strip('" \n\r')
  if key in genes:
   vals=np.fromstring(v.decode('ascii'),sep='\t',dtype=np.int32)
   assert len(vals)==len(ids),(key,len(vals),len(ids))
   seen[key]=vals;sha[key]=hashlib.sha256(line).hexdigest()
  k+=1
 return ids,seen,k,sha
def raw():
 with u.urlopen(RAW,timeout=75) as r:
  x=Hist(r); gz=gzip.GzipFile(fileobj=x)
  ids,d,n,sha=parse(gz)
  return ids,d,{'url':r.url,'bytes':x.n,'sha256':x.c.hexdigest(),'rows':n,'included_row_sums':{g:int(v.sum()) for g,v in d.items()},'row_hashes':sha}
def build_expr(d,n):
 def mat(gs):
  return np.vstack([d.get(x,np.zeros(n,dtype=np.int32)) for x in gs])
 E=mat(EPI);I=mat(IMM);P=mat(PROL);H=mat(HK);X=mat(EXTRA);c=P.sum(0);hk=H.sum(0)
 q=(E>0).sum(0)
 masks={'all':np.ones(n,dtype=bool),'epithelial_2_excl':(q>=2)&(I.sum(0)==0),'epithelial_3_excl':(q>=3)&(I.sum(0)==0)}
 fields={'prol_ge_one':(P>0).any(0),'prol_ge_two':((P>0).sum(0)>=2),'prol_detect_count':(P>0).sum(0),'prol_umi':c,'housekeeping_umi':hk,'ratio_per_100_hk':100*c/np.maximum(hk,1)}
 for k,row in zip(PROL,P):fields[k+'_detected']=row>0
 for k,row in zip(EXTRA,X):
  fields[k+'_detected']=row>0;fields[k+'_umi']=row
 fields['HSP70_any']=(fields['HSPA1A_umi']+fields['HSPA1B_umi'])>0
 fields['SFTP_umi']=sum(fields[k+'_umi'] for k in ('SFTPA1','SFTPA2','SFTPB','SFTPC','SFTPD'))
 return masks,fields
def collect(m,f):
 n=int(m.sum())
 if n==0:return {'n':0}
 return {'n':n,'cell_mean':{k:float(v[m].mean()) for k,v in f.items()},'sum':{k:int(v[m].sum()) for k,v in f.items() if v.dtype.kind in 'biu'}}
def official_summaries(md,im):
 for k,x in im.items():
  j=[r for r in md if r['Sample']==k]
  assert len(j)==x['source_count'],(k,len(j),x['source_count'])
  c=collections.Counter(z['Cell_type'] for z in j); sub=collections.Counter(z['Cell_subtype'] for z in j)
  x['composition']={'cells':len(j),'epithelial':c['Epithelial cells'],'t_or_nk':c['T lymphocytes']+c['NK cells'],'t_only':c['T lymphocytes'],'myeloid':c['Myeloid cells'],'Treg':sub['Treg'],'malignant':sub['Malignant cells']}
def external():
 b,h=get(EXT);zz=[]
 with tarfile.open(fileobj=io.BytesIO(b)) as t:
  for m in t:
   if not m.isfile():continue
   q=t.extractfile(m).read();a,bG,k,_=parse(gzip.GzipFile(fileobj=io.BytesIO(q)),ext=True)
   assert None not in a and len(a)==len(set(a))
   M,F=build_expr(bG,len(a));mm=re.match(r'(GSM\d+)_(P\d+)-(GG|S)',m.name)
   zz.append({'gsm':mm[1],'p':mm[2],'type':'GGO' if mm[3]=='GG' else 'Solid', 'member':m.name,'member_sha256':hashlib.sha256(q).hexdigest(),'raw_cells':len(a),'gene_rows':k,'stats':{k1:collect(v,F) for k1,v in M.items()}})
 return zz,h
def compare_composition(im):
 groups=collections.defaultdict(list)
 for s,x in im.items():groups[x['type']].append(x)
 agg={}
 for k,x in groups.items():
  vals=[v['composition'] for v in x]
  agg[k]={'n_libraries':len(x),'n_people':len({v['p'] for v in x}),'cells':sum(v['cells'] for v in vals),'mean':{t:float(np.mean([v[t]/v['cells'] for v in vals])) for t in vals[0] if t!='cells'},'pooled':{t:float(sum(v[t] for v in vals)/sum(v['cells'] for v in vals)) for t in vals[0] if t!='cells'}}
 cmp={}
 for ref in ('tLung','tL/B'):
  a,b=groups['mBrain'],groups[ref]
  coeff={}
  for k in ('epithelial','malignant','t_or_nk','myeloid','Treg'):
   den='t_or_nk' if k=='Treg' else 'cells'
   x1=[u['composition'][k]/u['composition'][den] for u in a]; x2=[u['composition'][k]/u['composition'][den] for u in b]
   aa=sum(u['composition'][k] for u in a);bb=sum(u['composition'][k] for u in b);da=sum(u['composition'][den] for u in a);db=sum(u['composition'][den] for u in b)
   coeff[k]={'brain_total':[aa,da],'primary_total':[bb,db],'brain_donor_avg':float(np.mean(x1)),'primary_donor_avg':float(np.mean(x2)),'cell_p_fisher':float(fisher_exact([[aa,da-aa],[bb,db-bb]]).pvalue),'donor_p_exact_MWU':float(mannwhitneyu(x1,x2,method='exact').pvalue),'mean_difference':float(np.mean(x1)-np.mean(x2)),'brain_donor_range':[float(min(x1)),float(max(x1))],'primary_donor_range':[float(min(x2)),float(max(x2))]}
  cmp[ref]={'comparison':coeff,'people_overlap':len({v['p'] for v in a}&{v['p'] for v in b})}
 return agg,cmp
def donor_values(t,kind,metric):
 gp=collections.defaultdict(lambda:[0,0.0])
 for v in t:
  s=v['stats'][kind];n=s['n']
  if not n:continue
  a=gp[v['p']];a[0]+=n;a[1]+=s['cell_mean'][metric]*n
 return {p:(n,y/n) for p,(n,y) in gp.items()}
def cmp_stats(a,b,kind,metric):
 A=donor_values(a,kind,metric);B=donor_values(b,kind,metric); overlap=sorted(A.keys()&B.keys())
 av,bv=[s[1] for s in A.values()],[s[1] for s in B.values()]
 if not av or not bv:return {'n_people':[len(A),len(B)],'estimable':False}
 qa=[sum(n*v for n,v in A.values())/sum(n for n,v in A.values()),sum(n*v for n,v in B.values())/sum(n for n,v in B.values())]
 # Conditional patient-label permutation keeps overlapping paired cases in both groups.
 fixed=[(A[p][1],B[p][1]) for p in overlap];y1=[v for p,(_,v) in A.items() if p not in overlap];y2=[v for p,(_,v) in B.items() if p not in overlap];p0=y1+y2;u=len(y1);v=len(y2)
 obs=float(np.mean(av)-np.mean(bv)); summ=sum(p0); test=ext=0
 for ca in itertools.combinations(range(len(p0)),u):
  total_a=sum(p0[j] for j in ca)
  for flips in itertools.product((False,True),repeat=len(fixed)):
   s1=total_a+sum(pair[int(flip)] for pair,flip in zip(fixed,flips));s2=summ-total_a+sum(pair[1-int(flip)] for pair,flip in zip(fixed,flips))
   test+=1;ext+=int(abs(s1/len(av)-s2/len(bv))>=abs(obs)-1e-12)
 return {'n_people':[len(A),len(B)],'cells':[sum(n for n,_ in A.values()),sum(n for n,_ in B.values())],'shared_people':len(overlap),'cell_weighted_average':qa,'equal_donor_average':[float(np.mean(av)),float(np.mean(bv))],'donor_mean_delta':obs,'p_exact_patient_permutation':ext/test,'perm_n':test,'leave_one_patient_out_deltas':[float(min(np.mean([v[1] for n,v in A.items() if n!=p])-np.mean([v[1] for n,v in B.items() if n!=p]) for p in (A.keys()|B.keys()) if len(A)-(p in A)>0 and len(B)-(p in B)>0)),float(max(np.mean([v[1] for n,v in A.items() if n!=p])-np.mean([v[1] for n,v in B.items() if n!=p]) for p in A.keys()|B.keys()))]}
def tidy(v):
 keep={'prol_ge_one','prol_ge_two','MKI67_detected','TOP2A_detected','HSP70_any','IL7R_detected','prol_umi','housekeeping_umi'}
 out={k:w for k,w in v.items() if k not in ('p','stats','member')}
 if 'stats' in v:
  out['stats']={g:{k:({p:w for p,w in a.items() if p in keep} if isinstance(a,dict) else a) for k,a in t.items()} for g,t in v['stats'].items()}
 return out
def main():
 with f.ThreadPoolExecutor(3) as ex:
  fm=ex.submit(native); fl=ex.submit(raw); fe=ex.submit(external)
  md,im,H=fm.result(); official_summaries(md,im);a,c=compare_composition(im)
  ext,H['external']=fe.result(); ids,d,H['matrix_umi']=fl.result()
 look={x['Index']:x for x in md}; assert len(ids)==len(look)==208506 and set(ids)==set(look)
 arr=[look[w] for w in ids];labels=np.asarray([y['Sample'] for y in arr]);origin=np.asarray([y['Sample_Origin'] for y in arr]);sub=np.asarray([y['Cell_subtype'] for y in arr]);ct=np.asarray([y['Cell_type'] for y in arr])
 M,F=build_expr(d,len(ids));M['author_malignant']=sub=='Malignant cells';M['author_T_or_NK']=np.isin(ct,['T lymphocytes','NK cells']);M['author_T']=ct=='T lymphocytes'
 for name,src in im.items():
  m=labels==name; src['stats']={k:collect(m&v,F) for k,v in M.items()}
 pp=[x for x in im.values() if x['type']=='PE'];tg=[x for x in im.values() if x['type']=='tLung'];ad=[x for x in im.values() if x['type']=='tL/B'];br=[x for x in im.values() if x['type']=='mBrain'];vals={}
 for k,b in [('atlas_surgical_primary',tg),('atlas_advanced_primary',ad),('external_all',ext),('external_solid_only',[x for x in ext if x['type']=='Solid'])]:
  for m in ('epithelial_2_excl','epithelial_3_excl','author_malignant'):
   if m=='author_malignant' and k.startswith('external_'):continue
   for p in ('prol_ge_one','prol_ge_two','MKI67_detected','TOP2A_detected','ratio_per_100_hk'):
    vals[k,m,p]=cmp_stats(pp,b,m,p)
 for k,pts in [('brain_vs_surgical',tg),('brain_vs_advanced',ad)]:
  for gate in ('author_T_or_NK','author_T','author_malignant'):
   for p in ('HSPA1A_detected','HSPA1B_detected','HSP70_any','IL7R_detected','HMGB3_detected','HMGB2_detected','SFTP_umi'):
    vals[k,gate,p]=cmp_stats(br,pts,gate,p)
 pairs={f'{k}/{j}':len({s['p'] for s in im.values() if s['type']==k}&{s['p'] for s in im.values() if s['type']==j}) for k,j in itertools.combinations(a,2)}
 ret={'sources':H,'n_people':len({s['p'] for s in im.values()}),'atlas_groups':a,'atlas_composition_tests':c,'groups_with_people_overlap':{k:v for k,v in pairs.items() if v},'stage_group':{k:dict(collections.Counter(x['stage'] for x in im.values() if x['type']==k)) for k in a},'marker_panel':{'epithelial':EPI,'immune':IMM,'proliferation':PROL,'housekeeping':HK,'additional':EXTRA},'donor_comparisons':{' / '.join(k):v for k,v in vals.items()},'external_libraries':[tidy(x) for x in ext],'atlas_by_gsm':{a['gsm']:tidy(a) for n,a in im.items()}}
 b=[x for x in im.values() if x['type']=='mBrain' and x['stage']=='IV']
 p=[x for x in im.values() if x['type']=='tL/B' and x['stage']=='IV']
 iv={}
 for k in ('epithelial','t_or_nk','myeloid','Treg'):
  den='t_or_nk' if k=='Treg' else 'cells'
  x=[v['composition'][k]/v['composition'][den] for v in b];y=[v['composition'][k]/v['composition'][den] for v in p]
  z=mannwhitneyu(x,y,method='exact')
  iv[k]={'n_donors':[len(x),len(y)],'means':[float(np.mean(x)),float(np.mean(y))],'U':float(z.statistic),'p':float(z.pvalue),'n':len(list(itertools.combinations(range(len(x)+len(y)),len(x)))),'raw_cells':[sum(v['composition']['cells'] for v in b),sum(v['composition']['cells'] for v in p)]}
 ret['strict_iv_composition']=iv
 ret['donor_comparisons']={k:v for k,v in ret['donor_comparisons'].items() if v.get('estimable',True)}
 if '--csv' in sys.argv:
  wr=csv.writer(sys.stdout,lineterminator='\n')
  wr.writerow(['gsm','tissue','source_cells','epithelial','T_or_NK','myeloid','Treg','epi_gate2_cells','epi_gate2_ge2_prolif_markers'])
  for x in im.values():
   c=x['composition']; z=x['stats']['epithelial_2_excl']
   wr.writerow([x['gsm'],x['type'],x['source_count'],c['epithelial'],c['t_or_nk'],c['myeloid'],c['Treg'],z['n'],z.get('sum',{}).get('prol_ge_two',0)])
 else:
  del ret['atlas_by_gsm']
  print(json.dumps(ret,ensure_ascii=False,indent=2,allow_nan=False))
if __name__=='__main__':main()
