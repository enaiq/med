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
def parse(b):
 if b.startswith(b'[CEL]'):return c3(b)
 if b.startswith(b'\x3b\x01'):return cc(b)
 raise ValueError(b[:40])
def get(url):
 for k in range(3):
  try:return gzip.decompress(u.urlopen(url.replace("ftp://","https://"),timeout=40).read())
  except Exception:
   if k==2:raise
def comp(z):
 try:
  alias,a,ua,bname,b,ub,_=z;ba,bb=get(ua),get(ub); va,ma,othera=parse(ba);vb,mb,otherb=parse(bb)
  assert ma.get('rows')==mb.get('rows') and ma.get('cols')==mb.get('cols') and len(va)==len(vb)
  ea=(va==vb)
  return {'name':alias,'title_other':bname,'a':a,'b':b,'a_url':ua.replace("ftp://","https://"),'b_url':ub.replace("ftp://","https://"),'a_file_sha256':hashlib.sha256(ba).hexdigest(),'b_file_sha256':hashlib.sha256(bb).hexdigest(),'a_format':ma['type'],'b_format':mb['type'],'cells':len(va),'equal_cells':int(ea.sum()),'rounded_1dp_equal_cells':int(np.count_nonzero(va==np.round(vb,1))),'intensity_mae':float(np.mean(np.abs(va-vb),dtype=np.float64)),'same_npix':int(np.count_nonzero(othera[1]==otherb[1])) if othera[1] is not None and otherb[1] is not None else None,'a_meta':ma,'b_meta':mb,'log1p_raw_r':float(np.corrcoef(np.log1p(va),np.log1p(vb))[0,1])}
 except Exception as e:return {'z':z,'err':repr(e)}
if __name__=='__main__':
 import concurrent.futures as f
 rows=json.loads("[[\"\",\"GSM831760\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM831nnn/GSM831760/suppl/GSM831760_130T_Plus.CEL.gz\",\"\",\"GSM870782\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM870nnn/GSM870782/suppl/GSM870782.CEL.gz\",false],[\"\",\"GSM831776\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM831nnn/GSM831776/suppl/GSM831776_145T_Plus.CEL.gz\",\"\",\"GSM870788\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM870nnn/GSM870788/suppl/GSM870788.CEL.gz\",false],[\"\",\"GSM831846\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM831nnn/GSM831846/suppl/GSM831846_758N_33_Plus.CEL.gz\",\"\",\"GSM870894\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM870nnn/GSM870894/suppl/GSM870894.CEL.gz\",false],[\"\",\"GSM831848\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM831nnn/GSM831848/suppl/GSM831848_886N_37_Plus.CEL.gz\",\"\",\"GSM870897\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM870nnn/GSM870897/suppl/GSM870897.CEL.gz\",false],[\"\",\"GSM831849\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM831nnn/GSM831849/suppl/GSM831849_905N_39_Plus.CEL.gz\",\"\",\"GSM870899\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM870nnn/GSM870899/suppl/GSM870899.CEL.gz\",false],[\"\",\"GSM831851\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM831nnn/GSM831851/suppl/GSM831851_954N_41_Plus.CEL.gz\",\"\",\"GSM870901\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM870nnn/GSM870901/suppl/GSM870901.CEL.gz\",false],[\"\",\"GSM831826\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM831nnn/GSM831826/suppl/GSM831826_147N_Plus.CEL.gz\",\"\",\"GSM870822\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM870nnn/GSM870822/suppl/GSM870822.CEL.gz\",false],[\"\",\"GSM831837\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM831nnn/GSM831837/suppl/GSM831837_501N_47_Plus.CEL.gz\",\"\",\"GSM870870\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM870nnn/GSM870870/suppl/GSM870870.CEL.gz\",false],[\"\",\"GSM831845\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM831nnn/GSM831845/suppl/GSM831845_710N_Plus.CEL.gz\",\"\",\"GSM870827\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM870nnn/GSM870827/suppl/GSM870827.CEL.gz\",false],[\"\",\"GSM831769\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM831nnn/GSM831769/suppl/GSM831769_103T_Plus.CEL.gz\",\"\",\"GSM870782\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM870nnn/GSM870782/suppl/GSM870782.CEL.gz\",false],[\"\",\"GSM831818\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM831nnn/GSM831818/suppl/GSM831818_130N_Plus.CEL.gz\",\"\",\"GSM870870\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM870nnn/GSM870870/suppl/GSM870870.CEL.gz\",false],[\"\",\"GSM831790\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM831nnn/GSM831790/suppl/GSM831790_501T_48_Plus.CEL.gz\",\"\",\"GSM870796\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM870nnn/GSM870796/suppl/GSM870796.CEL.gz\",false],[\"\",\"GSM831837\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM831nnn/GSM831837/suppl/GSM831837_501N_47_Plus.CEL.gz\",\"\",\"GSM870881\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM870nnn/GSM870881/suppl/GSM870881.CEL.gz\",false],[\"\",\"GSM831760\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM831nnn/GSM831760/suppl/GSM831760_130T_Plus.CEL.gz\",\"\",\"GSM870786\",\"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM870nnn/GSM870786/suppl/GSM870786.CEL.gz\",false]]")
 with f.ThreadPoolExecutor(2) as ex:
  for a in ex.map(comp,rows):print(json.dumps(a,ensure_ascii=False,separators=(',',':')),flush=True)
