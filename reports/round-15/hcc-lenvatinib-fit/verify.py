#!/usr/bin/env python3
"""pip install scipy pymupdf; python verify.py [cache]. Public metadata and printed aggregates only."""
import sys,json,io,zipfile,hashlib,csv,itertools,concurrent.futures as F
from pathlib import Path
import urllib.parse as U,urllib.request as R,xml.etree.ElementTree as E
import fitz
import numpy as np
from scipy.optimize import brentq,minimize,linprog
from scipy.stats import chi2,norm,hypergeom
from scipy.special import xlogy
O='https://pmc-oa-opendata.s3.amazonaws.com/PMC11412978.1/'
PDF='https://www.nature.com/articles/s41392-024-01963-5.pdf'
SUP='https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41392-024-01963-5/MediaObjects/41392_2024_1963_MOESM1_ESM.docx'
NLM=O+'41392_2024_1963_MOESM1_ESM.docx'
P=Path(sys.argv[1] if len(sys.argv)>1 else 'cache');P.mkdir(parents=True,exist_ok=True)
S=lambda b:hashlib.sha256(b).hexdigest()
def get(n,u):
 p=P/n
 if not p.exists():
  with R.urlopen(R.Request(u,headers={'User-Agent':'Mozilla/5.0','Accept':'*/*'}),timeout=35) as s:p.write_bytes(s.read())
 return p.read_bytes()
def url(host,**kwargs):return host+'?'+U.urlencode(kwargs)
projects=['PRJNA1131297','PRJNA1130017']
fields='run_accession,experiment_accession,sample_accession,library_name,experiment_title,library_layout,instrument_model,read_count,base_count,study_accession,fastq_md5'
def project(id):
 u=url('https://www.ebi.ac.uk/ena/portal/api/filereport',accession=id,result='read_run',fields=fields,format='tsv')
 b=get(id+'.tsv',u);z=sorted(csv.DictReader(io.StringIO(b.decode()),delimiter='\t'),key=lambda t:t['run_accession'])
 return (id,z,dict(url=u,sha256_canonical_sorted_rows=S(json.dumps(z,sort_keys=True,separators=(',',':'),ensure_ascii=False).encode())))
def alias(run):
 u='https://www.ebi.ac.uk/ena/browser/api/xml/'+run
 b=get(run+'.xml',u);e=E.fromstring(b).find('RUN')
 return run,dict(url=u,sha256=S(b),alias=e.get('alias'),archive_title=e.findtext('TITLE'))
with F.ThreadPoolExecutor(5) as f:
 a=list(f.map(project,projects)); aliases=dict(f.map(alias,[row['run_accession'] for row in a[0][1]]))
rr=[r['run_accession'] for id,z,_ in a for r in z]
u=url('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',db='sra',id=','.join(rr),rettype='runinfo')
rb=get('ncbi-all.xml',u); nc={s.findtext('Run'):s for s in E.fromstring(rb).findall('Row')}; assert set(nc)==set(rr)
for id,z,w in a:
 for row in z:
  k=row['run_accession'];n=nc[k];count=int(n.findtext('spots')); bases=int(n.findtext('bases'))
  assert count==int(row['read_count']) and bases==int(row['base_count'])
  assert row['library_layout']==n.findtext('LibraryLayout') and row['instrument_model']==n.findtext('Model')
  row.update(spots=count,bases=bases,bases_per_spot=round(bases/count,8),ncbi_reported_avg_length=int(n.findtext('avgLength')))
  if k in aliases:
   row.update(aliases[k]);assert row['alias'].startswith('ONT_') and row['alias'].endswith('_clean.fq.gz')
   assert row['library_layout']=='SINGLE' and bases/count>600
  else:assert row['library_layout']=='PAIRED' and 290<bases/count<300
b=get('Shan-Publisher.pdf',PDF)
m=get('Shan-Supp-NLM.docx',NLM)
try:s=get('Shan-Supp.docx',SUP)
except (OSError, TimeoutError) as exc:
 print(f'Publisher supplement temporarily unavailable ({exc}); using independently pinned NLM copy.',file=sys.stderr)
 s=m
assert S(b)=='5eead9539c6693726c2419ce55fa5d2d3625c948afefb6b470c33849c6899eba'
assert s==m and S(s)=='5b7d78a7be90657bdf406978c9ed60cae6d69927239f04ada23473c304cfb325'
f=fitz.open(stream=b,filetype='pdf')
blocks={i+1:[{'bbox':list(k[:4]),'text':' '.join(k[4].split())} for k in f[i].get_text('blocks') if 'PRJNA' in k[4]] for i in [11,12]}
assert blocks[12][0]['text'].split()[-1]=='PRJNA11397.'
assert 'PRJNA1131297' in blocks[13][0]['text']
q=f.extract_image(136)
assert f[2].get_image_rects(136) and S(q['image'])=='faab13e3eb00b9eb3cc2606477b2c01a01eb7867124747ec769fc982cafcda04'
z=zipfile.ZipFile(io.BytesIO(s)); members={f'word/media/image{j}.png':S(z.read(f'word/media/image{j}.png')) for j in (8,9,10)}
assert members['word/media/image9.png']=='087769faa3de268c3b892763292457067ba0e104fcdb6cef4935a94f83bdd2aa'
assert members['word/media/image10.png']=='dd616a978f3592317fb774d0ddaf9d92542d2099337e70dcec930092ba1b3f07'
doc=E.fromstring(z.read('word/document.xml')); rel=E.fromstring(z.read('word/_rels/document.xml.rels')); target={n.get('Id'):n.get('Target') for n in rel}
def transcribed(p0):return ' '.join(''.join(x.text or '' for x in p0.iter() if x.tag.endswith('}t')).split())
paras=list(doc.findall('.//{http://schemas.openxmlformats.org/wordprocessingml/2006/main}body/*'))
caps={}
for n,p0 in enumerate(paras):
 for a0 in p0.iter():
  for k,i in a0.attrib.items():
   if k.endswith('}embed') and target.get(i) in ('media/image8.png','media/image9.png','media/image10.png'):
    caps[target[i]]=[transcribed(p1) for p1 in paras[max(0,n-3):n+4] if 'Supplementary Table' in transcribed(p1) or 'raw data of colony formation' in transcribed(p1)]
A={
'S6_univariate':{
'Age':'1.172 .650 2.111 .598','Gender':'.556 .235 1.315 .181','Differentiation':'.424 .234 .767 .005','HBV':'.905 .436 1.878 .788','Tumor number':'.509 .182 1.421 .197','Tumor size':'1.795 .888 3.627 .103','AFP':'2.252 1.247 4.067 .007','Cirrhosis':'1.058 .569 1.967 .858','MVI':'2.881 1.546 5.37 .001','AJCC stage':'2.131 1.186 3.830 .011','p-MYH9':'2.083 1.127 3.850 .019'},
'S6_multivariate':{'Differentiation':'.553 .300 1.018 .553','AFP':'1.441 .741 2.803 .282','MVI':'2.335 1.071 5.093 .033','AJCC stage':'.779 .333 1.820 .564','p-MYH9':'2.825 1.454 5.487 .002'},
'S7_univariate':{'Age':'.459 .269 .813 .008','Gender':'1.356 .608 3.024 .457','Surgery':'1.193 .669 2.127 .551','Tumor number':'.87 .494 1.531 .628','Tumor size':'.602 .332 1.092 .095','p-MYH9':'2.034 1.144 3.615 .016'},
'S7_multivariate':{'Age':'.461 .259 .821 .009','p-MYH9':'2.030 1.131 3.642 .018'}}
Z=norm.ppf(.975)
def rbox(s):
 v=float(s); d=.5*10**(-len(s.split('.')[-1]));return v-d,v+d
def wald(a):
 s=a.split(); h,l,u,p=map(float,s); b0,b1=np.log(rbox(s[0]));l0,l1=np.log(rbox(s[1]));u0,u1=np.log(rbox(s[2]));z0,z1=norm.isf(np.array(rbox(s[3])[::-1])/2);sgn=1 if h>1 else -1
 feas=linprog([0,0],A_ub=[[1,-Z],[-1,Z],[1,Z],[-1,-Z],[sgn,-z1],[-sgn,z0]],b_ub=[l1,-l0,u1,-u0,0,0],bounds=[(b0,b1),(1e-9,None)],method='highs').success
 se=np.log(u/l)/(2*Z)
 return dict(printed=s,log_wald_feasible_at_printed_precision=feas,geometric_CI_center=np.sqrt(l*u),wald_p_using_printed_HR_and_CI_width=2*norm.sf(abs(np.log(h)/se)),symmetric_CI_lower_from_point_and_upper=h*h/u)
cox={k:{e:wald(a) for e,a in d.items()} for k,d in A.items()}
Y=np.array([[0,0,2],[1,4,4]]);D=np.log([1,10,100])
def ll(v,y,n):L=np.exp(v);return np.sum(xlogy(y,-np.expm1(-L))-(n-y)*L)
def estimate(y,n=5):
 def sc(a):
  L=np.exp(a+D)
  return (y*L/np.expm1(np.minimum(L,670))-(n-y)*L).sum()
 x=brentq(sc,-35,4,xtol=1e-13);return x,ll(x+D,y,n)
t,c,g=estimate(Y[0]),estimate(Y[1]),estimate(Y.sum(0),10)
def compare(d,df=1):return {'lr_chi2':d,'df':df,'p':chi2.sf(d,df)}
def fit(y,ps):
 def obj(p):
  v=p[:-1,None]+p[-1]*D;L=np.exp(v)
  w=y*L/np.expm1(np.minimum(L,670))-(5-y)*L
  return -ll(v,y,5),-np.append(w.sum(1),w.sum(0)@D)
 a=minimize(obj,ps,jac=True,method='BFGS',options={'gtol':1e-8});assert np.linalg.norm(a.jac)<1e-5;return a.x[-1],-a.fun
G={'common_slope':[Y,[t[0],c[0],1.],t[1]+c[1]],'resistant_slope':[Y[1:], [c[0],1.],c[1]]}
T=Y.sum(0)
tab=np.array(list(itertools.product(*[[i for i in range(6) if 0<=j-i<=5] for j in T])))
prob=np.prod(hypergeom.pmf(tab,10,T,5),axis=1)
sat=lambda y,n:float((xlogy(y,y/n)+xlogy(n-y,1-y/n)).sum())
estimates=[{'inverse_rate':1e4/np.exp(z0[0]),'expected_rates':list(-np.expm1(-np.exp(z0[0]+D))),'CI95_inverse_rate_profile':sorted(1e4/np.exp([brentq(lambda a:2*(z0[1]-ll(a+D,y,5))-chi2.ppf(.95,1),lo,hi) for lo,hi in [(z0[0]-12,z0[0]),(z0[0],z0[0]+12)]]))} for z0,y in zip((t,c),Y)]
e=dict(dose=[10**4,10**5,10**6],groups=['HuH-7','HuH-7-LR'],positive=Y.tolist(),animals_per_cell=5,fixed_elda=estimates,rate_ratio=estimates[0]['inverse_rate']/estimates[1]['inverse_rate'],between_groups=compare(2*(t[1]+c[1]-g[1])),omnibus_fit=compare(2*(sat(Y,5)-t[1]-c[1]),4),resistant_fit_saturated=compare(2*(sat(Y[1],5)-c[1]),2),count_stratified_exact_two_sided=prob[abs(tab.sum(1)-T.sum()/2)>=abs(Y[1].sum()-T.sum()/2)].sum())
for k,(ys,ps,base) in G.items():
 sl,lf=fit(ys,ps);e[k]={'slope':sl,**compare(2*(lf-base))}
print(json.dumps(dict(pmid=39300073,doi='10.1038/s41392-024-01963-5',primary_pdf=dict(url=PDF,sha256=S(b),locator=blocks,figure1=dict(page=3,xref=136,sha256=S(q['image']))),supplement=dict(url=SUP,mirror=NLM,sha256=S(s),members=members,captions=caps),archive=dict(source=u,sha256=S(rb),projects={id:{**w,'runs':z} for id,z,w in a}),ELDA=e,cox=cox),ensure_ascii=False,indent=2))
