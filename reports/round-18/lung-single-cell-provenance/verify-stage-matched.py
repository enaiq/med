import urllib.request as u,gzip,io,csv,collections,hashlib,re,zipfile,xml.etree.ElementTree as ET,json,concurrent.futures as f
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

import numpy as np,itertools
from scipy.stats import mannwhitneyu
pb='https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC12979737.1/'
DATA=pb+'41467_2026_70715_MOESM22_ESM.xlsx'
A1=pb+'41467_2026_70715_MOESM3_ESM.xlsx'
A4=pb+'41467_2026_70715_MOESM6_ESM.xlsx'
P1=pb+'41467_2026_70715_MOESM1_ESM.pdf'
F1=g+'suppl/GSE131907_Lung_Cancer_Feature_Summary.xlsx'
S1=g+'matrix/GSE131907_series_matrix.txt.gz'
def get_data():
 return dict(zip(('FigS4I','Discovery','Validation','SuppFig','GEO_Feature','GEO_Matrix'),ex.map(get,(DATA,A1,A4,P1,F1,S1))))
def tabs(b,selected=None):
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  n='http://schemas.openxmlformats.org/spreadsheetml/2006/main';q=lambda x:'{'+n+'}'+x
  rn='http://schemas.openxmlformats.org/officeDocument/2006/relationships';rr=lambda x:'{'+rn+'}'+x
  rel={a.attrib['Id']:a.attrib['Target'] for a in ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))}
  names={a.attrib['name']:rel[a.attrib[rr('id')]] for a in ET.fromstring(z.read('xl/workbook.xml')).iter(q('sheet'))}
  shared=[]
  if 'xl/sharedStrings.xml' in z.namelist():
   for si in ET.fromstring(z.read('xl/sharedStrings.xml')).iter(q('si')):shared.append(''.join(v.text or '' for v in si.iter(q('t'))))
  tables={}
  for name,link in names.items():
   if selected is not None and name not in selected:continue
   pp=link.lstrip('/') if link.startswith('/') else 'xl/'+link
   rows=[]
   for row in ET.fromstring(z.read(pp)).iter(q('row')):
    line={}
    for c in row.findall(q('c')):
     v=c.find(q('v'));text=v.text if v is not None else ''.join(v.text or '' for v in c.iter(q('t')))
     if c.attrib.get('t')=='s':text=shared[int(text)]
     line[re.sub(r'\d','',c.attrib['r'])]=text
    rows.append(line)
   tables[name]=rows
 return tables
def link_variants(b):
 refs=[r for r in list(tabs(b).values())[0][2:] if r.get('D')]
 out=collections.defaultdict(lambda:collections.Counter())
 for r in refs:out[r['A']][r['D']]+=1
 rank=lambda rows,bm: np.linalg.matrix_rank(np.array([[int(r['A']==a) for a in sorted({x['A'] for x in rows})]+([int(r['D']=='Brain metastases')] if bm else []) for r in rows]))
 real=[r for r in refs if r.get('I')!='Integrated for batch removal']
 outall={k:dict(v) for k,v in out.items()};outr={k:dict(collections.Counter(r['D'] for r in real if r['A']==k)) for k in out}
 return refs,real,{'counts_source_table':outall,'counts_by_source_minus_bridge':outr,'all_source_rows':len(refs),'actual_rows_minus_bridge':len(real),'source_effect_rank_only':int(rank(real,False)),'source_and_tissue_rank':int(rank(real,True)),'with_bridge_source_only_rank':int(rank(refs,False)),'with_bridge_source_and_tissue_rank':int(rank(refs,True))}
def normalize_variant(x):
 v=x.strip(); v=v[2:] if v.lower().startswith('p.') else v
 return re.sub(r'[^A-Za-z0-9]','',v).upper()
def map_discovery(d,geo,gmat,refs):
 raw=[x for x in list(tabs(geo).values())[0][3:] if x.get('D') in ('tLung','mBrain','tL/B','PE')]
 by={r[0]:r[1:] for r in csv.reader(io.StringIO(gzip.decompress(gmat).decode('utf8')),delimiter='\t') if r and r[0] in ['!Sample_title','!Sample_geo_accession']}
 gsm=dict(zip(by['!Sample_title'],by['!Sample_geo_accession']))
 donors={r['B']:r for r in raw}
 ds=[x for x in list(tabs(d).values())[0][2:] if x.get('B')=='GSE131907']
 original=[r for r in raw if r['D']=='mBrain']
 possible=[]
 for r in ds:
  cand=[s for s in original if normalize_variant(s['J'])==normalize_variant(r['H']) and (s['H']!='Never')==(r['G']=='1') and int(s['L'])>=int(r['M'])]
  possible.append(cand)
 sols=[k for k in itertools.product(*possible) if len({x['B'] for x in k})==len(ds)]
 rr=[]
 if len(sols)==1:
  for row,s in zip(ds,sols[0]):
   assert any(q['C'].endswith('_'+s['B']) and q['I']=='Integrated for batch removal' for q in refs)
   rr.append((gsm[s['C']],int(s['L']),int(row['M'])))
 unequal_stage=0
 for row in refs:
  if row['A']!='GSE131907':continue
  q=donors[row['C'].split('_',1)[1]]
  if q['K']!=row['F']:unequal_stage+=1
 return {'unique_via_variant_smoking_and_count':len(sols),'matched_geo_gsm_accessions':sorted(a for a,_,_ in rr),'n_discovery_rows_also_in_bridge':len(rr),'smallest_listed_discovery_cells_and_source':list(min(((after,source) for _,source,after in rr),default=())), 'n_source_stage_differences':unequal_stage}
def fig(b):
 ft=tabs(b,{'Fig. S4I','Fig. S2G'}) 
 groups=collections.defaultdict(lambda:collections.defaultdict(list)); ls=ft['Fig. S4I']
 for r in ls[1:]:
  if r.get('C') not in ('',None):groups[r['A']][r['B']].append(float(r['C']))
 out={}
 for k,v in groups.items():
  if set(v)!={'PT','BM'}:raise ValueError(v.keys())
  x,y=v['PT'],v['BM']; t=mannwhitneyu(x,y,alternative='two-sided',method='asymptotic')
  rr={'n':[len(x),len(y)],'median':[float(np.median(x)),float(np.median(y))],'U':float(t.statistic),'p_wilcoxon_asympt':float(t.pvalue),'p_wilcoxon_exact_if_no_ties':float(mannwhitneyu(x,y,method='exact').pvalue) if len(set(x+y))==len(x+y) else None}
  if k=='CD4_IL7R':
   matches=[]
   ps=[]
   if len(x)>=19:
    for drop in itertools.combinations(range(len(x)),len(x)-19):
     xs=[a for i,a in enumerate(x) if i not in drop];t=mannwhitneyu(xs,y,method='asymptotic').pvalue;ps.append(float(t))
     if round(t,3)==.012:matches.append(list(drop))
   rr['if_only_19_primary']={'combinations':len(ps),'p_range':[min(ps),max(ps)] if ps else None,'matches_rounding_0.012':len(matches)}
   rr['source_positions_have_sample_names']=any('Sample' in v for v in ls[0].values())
  out[k]=rr
 return {'clusters':out,'format_columns':ls[0],'total_data_rows':sum(len(q) for v in groups.values() for q in v.values()),'figure_s2g_tissues':dict(collections.Counter(r['A'] for r in ft['Fig. S2G'][1:] if r.get('A')))}
if __name__=='__main__':
 with f.ThreadPoolExecutor(5) as ex:d=get_data()
 refs,real,design=link_variants(d['Validation'][0]); p=map_discovery(d['Discovery'][0],d['GEO_Feature'][0],d['GEO_Matrix'][0],refs)
 result={'sources':{k:v[1] for k,v in d.items()},'design':design,'crosswalk':p,'figure_source':fig(d['FigS4I'][0])}
 print(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False))
