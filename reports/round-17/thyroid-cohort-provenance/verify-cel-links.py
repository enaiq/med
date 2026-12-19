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
from struct import unpack_from
import numpy as np, urllib.request as u,gzip,re,hashlib,io,sys,json
def c3(b):
 hdr,body=b.split(b'[INTENSITY]',1); body=body.split(b'[',1)[0]
 rows=int(re.search(rb'(?m)^Rows=(\d+)',hdr)[1]);cols=int(re.search(rb'(?m)^Cols=(\d+)',hdr)[1]);body=body.split(b'CellHeader=',1)[1].split(b'\n',1)[1]
 a=np.fromstring(body.decode('ascii'),sep=' ',dtype=np.float32).reshape(-1,5)
 assert len(a)==rows*cols,(len(a),rows,cols)
 perm=a[:,0].astype(np.int32)+a[:,1].astype(np.int32)*cols
 v=np.empty(rows*cols,np.float32);v[perm]=a[:,2]
 dat=re.search(rb'(?m)^DatHeader=([^\r\n]+)',hdr)
 return v,{'type':'CELv3','rows':rows,'cols':cols,'scan_header':dat[1].decode('latin-1') if dat else None},[a[:,3],a[:,4]]
class Reader:
 def __init__(self,b,p=0): self.b,self.p=b,p
 def num(self,fmt='i'):
  n=unpack_from('>'+fmt,self.b,self.p);self.p+=sum({'i':4,'I':4,'B':1}[k] for k in fmt);return n[0] if len(n)==1 else n
 def bs(self,n=None):
  if n is None:n=self.num()
  assert 0<=n<=len(self.b)-self.p,(self.p,n,len(self.b))
  v=self.b[self.p:self.p+n];self.p+=n;return v
 def txt(self,wide=False):
  n=self.num();return self.bs(n*(2 if wide else 1)).decode('utf-16-be' if wide else 'utf-8','replace')
 def params(self):
  out={}
  for _ in range(self.num()):
   k=self.txt(True);v=self.bs();t=self.txt(True)
   if 'text/plain' in t:w=v.decode('utf-16-be','replace').rstrip('\0')
   elif 'text/ascii' in t:w=v.decode('latin-1').rstrip('\0')
   elif 'integer' in t:w=int.from_bytes(v[:4],'big',signed='unsigned' not in t)
   else:w=v[:12].hex()
   out[k]=w
  return out
 def header(self):
  out={'data_type':self.txt(),'file_id':self.txt(),'time':self.txt(True),'locale':self.txt(True),'parameters':self.params()}
  out['parents']=[self.header() for _ in range(self.num())]
  return out
def cc(b):
 rr=Reader(b);magic,version,numgroups,pg=rr.num('BBiI');assert (magic,version)==(59,1)
 gen=rr.header()
 params={}
 def search(h):
  params.update(h['parameters'])
  for p in h['parents']:search(p)
 search(gen)
 cds=[]
 for _ in range(numgroups):
  r=Reader(b,pg);pg,ps,ns=r.num('IIi');g=r.txt(True); 
  for _ in range(ns):
   r=Reader(b,ps);dp,ps=r.num('II');name=r.txt(True);pq=r.params()
   columns=[(r.txt(True),*r.num('Bi')) for _ in range(r.num())]; n=r.num()
   cds.append((g,name,dp,columns,n))
 found={}
 for g,name,dp,columns,n in cds:
  if len(columns)==1 and columns[0][1] in (2,3,4,5,6):
   dt={2:'>i2',3:'>u2',4:'>i4',5:'>u4',6:'>f4'}[columns[0][1]]
   found[name]=np.frombuffer(b,dtype=dt,offset=dp,count=n).astype(np.float32)
 v=found['Intensity']
 meta={'type':'Calvinv1','rows':params.get('affymetrix-cel-rows'),'cols':params.get('affymetrix-cel-cols'),'file_id':gen['file_id'],'time':gen['time'],'selected_params':{k:v for k,v in params.items() if re.search('scan|dat-header|array-barcode|cel-cols|cel-rows',k,re.I)}}
 return v,meta,[found.get('StdDev'),found.get('Pixel')]
def xda(b):
 magic,version,rows,cols,n=unpack_from('<5i',b,0)
 assert (magic,version,rows*cols)==(64,4,n)
 p=20;tags=[]
 for _ in range(3):
  size=unpack_from('<i',b,p)[0];p+=4
  tags.append(b[p:p+size].decode('latin-1'));p+=size
 p+=16
 d=np.frombuffer(b,dtype=np.dtype([('intensity','<f4'),('sd','<f4'),('npix','<i2')]),count=n,offset=p)
 h=re.search(r'(?:^|\n)DatHeader=([^\r\n]+)',tags[0])
 return d['intensity'],{'type':'CELv4','rows':rows,'cols':cols,'scan_header':h[1] if h else ''},[d['sd'],d['npix']]
def parse(b):
 if b.startswith(b'[CEL]'):return c3(b)
 if b.startswith(b'\x40\x00\x00\x00'):return xda(b)
 if b.startswith(b'\x3b\x01'):return cc(b)
 raise ValueError(b[:40])
def get(url):
 for k in range(3):
  try:return gzip.decompress(u.urlopen(url.replace("ftp://","https://"),timeout=40).read())
  except Exception:
   if k==2:raise
from scipy.stats import spearmanr
PROBES='https://raw.githubusercontent.com/lorainelab/affyprobesetsforigb/master/data/HG-U133_Plus_2.probe_tab.gz'
conf={
 'GSE33630':(['GSM831760','GSM831769','GSM831776','GSM831777','GSM831790','GSM831846','GSM831848','GSM831849'],['GSM831760','GSM831769']),
 'GSE29265':(['GSM7233'+str(j) for j in range(20,29)]+['GSM723329','GSM723342','GSM723362','GSM723363'],['GSM723321','GSM723322']),
}
def main(series):
 ACS=conf[series][0]
 with f.ThreadPoolExecutor(3) as pool:
  fm=pool.submit(sm,series); fp=pool.submit(lambda:u.urlopen(PROBES,timeout=40).read())
  ser,samples,arr,record=fm.result(); probe_bytes=fp.result()
  rows=csv.reader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(probe_bytes)),encoding='ascii'),delimiter='\t')
  assert next(rows)[:3]==['Probe Set Name','Probe X','Probe Y']
  inds=collections.defaultdict(list)
  for name,x,y,*_ in rows:
   if name in arr:inds[name].append(int(x)+1164*int(y))
  filt=[p for p,ii in inds.items() if len(ii)>=8]
  indices=[]; split=[0]
  for p in filt:indices.extend(inds[p]);split.append(len(indices))
  indices=np.asarray(indices);split=np.asarray(split[:-1]);denom=np.array([len(inds[p]) for p in filt])
  chosen=[(s['gsm'],i,s['name'],s['file']) for i,s in enumerate(samples) if s['gsm'] in ACS]
  blob={}
  def summary(a):
   key,_,_,u1=a; bb=get(u1);a,meta,_=parse(bb)
   pos=np.log2(np.maximum(a[indices],.1))
   pm=np.add.reduceat(pos,split)/denom
   return key,pm,hashlib.sha256(bb).hexdigest(),meta.get('scan_header','').split(']')[-1].split(':')[0].strip()
  for k,v,h,t in pool.map(summary,chosen):blob[k]=(v,h,t)
 T=np.stack([arr[p][[j for _,j,_,_ in chosen]] for p in filt]);G=np.stack([blob[k][0] for k,_,_,_ in chosen],axis=1)
 if np.median(T)>40:T=np.log2(T)
 def res(q):
  q=q-q.mean(1,keepdims=True); q=q-q.mean(0,keepdims=True); return q/np.linalg.norm(q,axis=0,keepdims=True)
 C=res(T).T@res(G); ix={k:i for i,(k,j,t,_) in enumerate(chosen)}
 a,b=conf[series][1]; k0,k1=ix[a],ix[b]; td=T[:,k0]-T[:,k1];gd=G[:,k0]-G[:,k1]
 out={'probe_source':{'url':PROBES,'compressed_bytes':len(probe_bytes),'sha256':hashlib.sha256(probe_bytes).hexdigest(),'sets':len(filt),'cells_used':len(indices)},'matrix_source':record, 'samples':[{'gsm':k,'name':t,'file':link,'file_sha':blob[k][1],'header_name':blob[k][2]} for k,_,t,link in chosen], 'registered_matrix_by_linked_cel':C.tolist(),'matrix_'+a[3:]+'_minus_'+b[3:]+'_vs_linked_cel_same_order':{'pearson':float(np.corrcoef(td,gd)[0,1]),'spearman':float(spearmanr(td,gd).statistic),'direction_agreement':float(np.mean(np.sign(td)==np.sign(gd)))},'aligned_probeset_log2_scale_median':float(np.median(T))}
 return out

if __name__=='__main__':
 argv=sys.argv[1:]
 print(json.dumps({s:main(s) for s in (argv or list(conf))},indent=2,allow_nan=False))
