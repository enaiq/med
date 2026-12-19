#!/usr/bin/env python3
"""Trace the published CCI figures to official GEO and author sources. Output aggregates only."""
import argparse,csv,gzip,hashlib,io,json,re,subprocess,unicodedata,zipfile
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import fitz,numpy as np
from openpyxl import load_workbook
from PIL import Image
from scipy import stats

DOI='10.1038/s41392-022-00946-8'
REV='e14f6ea5ac758545d0f5bef1961e4e3620076f65'

def sha_bytes(b):
 return hashlib.sha256(b).hexdigest()

def sha_file(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for z in iter(lambda:f.read(1<<20),b''):h.update(z)
 return h.hexdigest()

def soft(path):
 for part in path.read_text().split('^SAMPLE = ')[1:]:
  keys=defaultdict(list)
  for row in part.splitlines()[1:]:
   if row.startswith('!Sample_') and ' = ' in row:
    k,v=row[len('!Sample_'):].split(' = ',1); keys[k].append(v)
  yield keys

def discovery(p):
 result=Counter()
 donor_tissues=defaultdict(Counter)
 for rec in soft(p):
  m=re.fullmatch(r'(Patient[1-6])(?:_ESCC[12]|_normal)?',rec['title'][0])
  assert m,rec['title']
  title=rec['title'][0]
  disease='normal' if title.endswith('_normal') else 'tumor'
  result[disease]+=1; donor_tissues[m.group(1)][disease]+=1
 return {'GSM_records':sum(result.values()),'GEO_patient_prefixes':len(donor_tissues),
         'specimen_type_counts':dict(result),'patient_prefixes_carrying_tumor':sum('tumor' in x for x in donor_tissues.values()),
         'patient_prefixes_carrying_both':sum(len(x)==2 for x in donor_tissues.values()),
         'number_of_tumor_groups_per_prefix_histogram':dict(sorted(Counter(x['tumor'] for x in donor_tissues.values()).items()))}

def array_metadata(p,q):
 A=defaultdict(set)
 for r in soft(p):
  chip=r['platform_id'][0]
  title=r['title'][0]
  m=re.fullmatch(r'(AE\d+)([NT])',title)
  assert m
  A[chip].add(m.groups())
 assert set(A)=={'GPL96','GPL97'}
 J={k:{g for g,_ in v if {(g,'N'),(g,'T')}<=v} for k,v in A.items()}
 assert len(J['GPL96'])==53 and len(J['GPL97'])==51 and J['GPL97']<=J['GPL96']
 paired=defaultdict(set)
 for r in soft(q):
  m=re.fullmatch(r'(cancer|normal) tissue from patient (\d+)',r['title'][0],flags=re.I)
  assert m
  typ,i=m.groups();paired[i].add(typ.casefold())
 return {'GSE23400':{'specimens_per_platform':{k:len(v) for k,v in A.items()},
          'paired_subjects_per_platform':{k:len(v) for k,v in J.items()},
          'same_specimens_cross_platform':len(A['GPL96']&A['GPL97']),
          'same_subjects_cross_platform':len(J['GPL96']&J['GPL97']),
          'unique_subject_codes':len(J['GPL96']|J['GPL97']),
          'platform_observations_across_five_methods_array_analyses':17+53+51+17+119,
          'max_subject_count_across_five_methods_array_analyses_if_other_sources_disjoint':17+53+17+119},
         'GSE53624_paired_positive_control':{'paired_subjects':sum(len(x)==2 for x in paired.values()),
                      'specimens':sum(len(x) for x in paired.values())}}

def stage_metadata(s):
 w=load_workbook(s,read_only=True,data_only=True)
 x=w['S1a_scCohort']
 assert tuple(y.value for y in list(x[2])[:4])[::3]==('Sample ID','Pathologic stage')
 D={r[0]:r[3] for r in x.iter_rows(min_row=3,max_col=4,values_only=True) if r[0]}
 assert set(D.values())=={'I','II','III'}
 return D

def marker_metadata(p,x):
 g=defaultdict(set)
 with p.open(encoding='utf-8-sig') as f:
  for z in csv.DictReader(f):g[z['cluster']].add(z['gene'])
 w=load_workbook(x,read_only=True,data_only=True)
 b={(r[5],r[6]) for r in w['Supplementary Table 2'].iter_rows(min_row=3,values_only=True) if r[3] is not None and r[3]<.4}
 assert b=={(c,gene) for c,genes in g.items() for gene in genes}
 return g

def expression(p,supp,marker):
 want=set().union(*marker.values())
 with gzip.open(p,'rb') as f:
  ids=f.readline().decode().split()
  n=len(ids);total=np.zeros(n,dtype=np.int64);active={};gene_rows=0
  assert len(set(ids))==n
  for line in f:
   name,raw=line.split(None,1); name=name.decode()
   count=np.fromstring(raw,dtype=np.int32,sep=' ')
   assert len(count)==n
   total+=count
   if name in want:active[name]=count
   gene_rows+=1
 with gzip.open(supp,'rt') as f:
  assert f.readline().split()==['cell','sample','annotated_type']
  ep=[]
  for l in f:
   cell,sample,label=l.split()
   if label=='Epithelial':ep.append(cell)
 assert len(ep)==n and set(ep)==set(ids)
 scales=np.divide(10000.,total,out=np.zeros(n),where=total>0)
 found={c:len(genes&active.keys()) for c,genes in marker.items()}
 M=np.array([np.mean([np.log1p(active[g]*scales) for g in sorted(genes&active.keys())],axis=0) for genes in marker.values()])
 norm=np.linalg.norm(M,axis=0)
 z=np.divide(M,norm,where=norm>0,out=np.full(M.shape,2.0))
 z[M==0]=2
 SD=z.std(axis=0,ddof=1)
 cci=np.divide(10,SD,where=SD>0,out=np.full(n,np.inf))
 return ids,cci,dict(gene_rows=gene_rows,intersecting_marker_rows=found,n_matrix_columns=n,
                    n_epithelial_annotated_external_file=len(ep),same_epithelial_barcode_set=True,
                    finite_cci_n=int(np.isfinite(cci).sum()))

def summarize(ids,cci,clinical):
 keys=defaultdict(list); typ=Counter(); stage=Counter()
 for name,x in zip(ids,cci):
  m=re.fullmatch(r'(P\d+)([TN])-[EI]-.*',name); assert m
  donor,typ_=m.groups()
  s=clinical[donor]; keys[(donor,typ_,s)].append(x);typ[typ_]+=1
  if typ_=='T':stage[s]+=1
 allmed={k:float(np.median(np.hstack([q for (_,t,_),q in keys.items() if t==k]))) for k in typ}
 modes={}
 for bound in (None,(20.,60.)):
  cell=[];donor=[]
  for stages in (('I',),('II','III')):
   arr=[np.asarray(q) for (d,t,s),q in keys.items() if t=='T' and s in stages]
   arr=[q[np.isfinite(q)] for q in arr]
   if bound is not None:arr=[q[(q>=bound[0]) & (q<=bound[1])] for q in arr]
   arr=[q for q in arr if len(q)]
   cell.append(np.hstack(arr));donor.append(np.asarray([np.median(q) for q in arr]))
  z=stats.mannwhitneyu(*cell,alternative='two-sided',method='asymptotic')
  v=stats.mannwhitneyu(*donor,alternative='two-sided',method='exact')
  donor_ties=len(set(np.hstack(donor)))!=sum(len(x) for x in donor)
  assert not donor_ties
  modes['all_finite' if bound is None else 'restrict_20_to_60']={
   'stage_order':['I','II_or_III'],'cell_n':[len(q) for q in cell],
   'donor_n':[len(q) for q in donor],'cell_median':[float(np.median(q)) for q in cell],
   'donor_median_of_per_donor_medians':[float(np.median(q)) for q in donor],
   'cell_rank_sum_two_sided_asymptotic_P':float(z.pvalue),'cell_U_for_early':float(z.statistic),
   'donor_rank_sum_two_sided_exact_P':float(v.pvalue),'donor_U_for_early':float(v.statistic),
   'late_greater_than_early_probability_from_donor_ranks':1-float(v.statistic)/(len(donor[0])*len(donor[1])),
   'late_minus_early_median_pairwise_donor_difference':float(np.median(donor[1][:,None]-donor[0]))}
 return {'stage_by_workbook_donors':dict(Counter(clinical.values())),'epithelial_cells_by_tissue':dict(typ),
         'tissues_per_type':{k:sum(t==k for (_,t,_) in keys) for k in typ},
         'stage_cells_in_tumor':dict(stage),'recomputed_CCI_pooled_median_by_tissue':allmed,
         'contrasts':modes}

def locate(c,visual):
 def anchor(file,pattern):
  return [i for i,z in enumerate(file.read_text().splitlines(),1) if re.search(pattern,z)]
 p=fitz.open(c/'cci.pdf')
 text={k:' '.join(unicodedata.normalize('NFKC',p[k-1].get_text()).split()) for k in (1,2,3,4,10)}
 assert 'from five pathologically confirmed ESCC patients' in text[1]
 assert '4,860' in text[2] or '4860' in text[2]
 assert '6801 cells' in text[2] and 'Wilcoxon signed-rank test' in text[2]
 assert '44,730 malignant cells' in text[3]
 assert '13,041 cells' in text[4] and '31,506 cells' in text[4] and 'Wilcoxon signed-rank test' in text[4]
 assert 'GSE23400_1' in text[10] and 'GSE23400_2' in text[10]
 s=zipfile.ZipFile(c/'suppfigs.docx')
 xref=p.extract_image(25)
 views=[('figure-1a-pdf.png',2,(44,44,292,179)),('figure-1h-pdf.png',2,(380,421,544,538))]
 images={'Fig1_original_jpeg':dict(pdf_page=2,xref=25,wh=(xref['width'],xref['height']),
               sha256=sha_bytes(xref['image'])),
         'Fig2_original_pdf_page':4}
 for i,num in [('S1',1),('S2',2),('S4',4)]:
  name=f'word/media/image{num}.tiff'; raw=s.read(name)
  im=Image.open(io.BytesIO(raw))
  images[i]=dict(ooxml_member=name,wh=im.size,sha256=sha_bytes(raw))
  if visual:im.save(visual/f'{i}-native.png')
 if visual:
  for n,pp,b in views:p[pp-1].get_pixmap(clip=fitz.Rect(*b),matrix=fitz.Matrix(2.4,2.4)).save(visual/n)
 cci_code=c/'Pan-Confused_score_in_Omics.md'
 sizes=anchor(cci_code,r'43\.18917|21\.18788')
 call=anchor(cci_code,r'stat_compare_means\(comparisons =list\(c\("(Normal_SE|I)"')
 default=anchor(c/'ggpubr04-stat_compare_means.R',r'paired = FALSE|\.add_item\(method.args, paired')
 patients=anchor(c/'Pan-scESCC_Ours.md',r'Patient <- c\(')
 assert len(sizes)==2 and len(call)==2 and len(patients)==1 and len(default)>=2
 return {'DOI':DOI,'public_author_repository_revision':REV,'image_sources':images,
         'author_figure_score_export_median_lines':sizes,'author_figure1h_figure2b_stat_call_lines':call,
         'author_Fig1_related_patient_vector_line':patients,'ggpubr_0_4_0_default_and_dispatch_lines':default}

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--cache',type=Path,default=Path('source-cache'))
 ap.add_argument('--output',type=Path,default=Path('reproduced.json'));ap.add_argument('--offline',action='store_true')
 ap.add_argument('--panels',type=Path)
 a=ap.parse_args();C=a.cache; C.mkdir(parents=True,exist_ok=True)
 if a.panels:a.panels.mkdir(parents=True,exist_ok=True)
 urls=json.loads(Path(__file__).with_name('sources.json').read_text())
 def get(item):
  n,u=item;p=C/n
  if not p.is_file():
   if a.offline:raise FileNotFoundError(p)
   tmp=p.with_suffix(p.suffix+'.partial')
   subprocess.run(['curl','-fLsS','-A','Mozilla/5.0','--retry','2','--max-time','240','-o',str(tmp),u],check=True)
   tmp.replace(p)
  return n,{'bytes':p.stat().st_size,'sha256':sha_file(p)}
 with ThreadPoolExecutor(5) as e:src=dict(e.map(get,urls.items()))
 evidence=locate(C,a.panels)
 D=stage_metadata(C/'Zhang-suppdata1.xlsx')
 G=marker_metadata(C/'BS_BK_DK_sig.csv',C/'supplement.xlsx')
 x,q,record=expression(C/'GSE160269_UMI_matrix_Epithelia.txt.gz',C/'GSE160269_CD45neg_cells.txt.gz',G)
 record['original_publisher_marker_rows_by_lineage']={k:len(v) for k,v in G.items()}
 r={'source_hashes':src,'evidence_locations':evidence,'discovery':discovery(C/'geo188900.soft'),
     'arrays':array_metadata(C/'GSE23400-gsm.soft',C/'GSE53624-gsm.soft'),
     'external_matrix':record,'external':summarize(x,q,D)}
 a.output.write_text(json.dumps(r,ensure_ascii=False,indent=2)+'\n')
if __name__=='__main__':main()
