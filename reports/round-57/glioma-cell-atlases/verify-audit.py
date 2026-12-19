#!/usr/bin/env python3
"""Audit official glioma atlas sources, published Cox intervals, and cohort units."""
import argparse,csv,gzip,hashlib,json,math,re,urllib.request,xml.etree.ElementTree as ET
from collections import Counter,defaultdict
from pathlib import Path
from statistics import NormalDist
from openpyxl import load_workbook

PMC='https://pmc-oa-opendata.s3.amazonaws.com/'
SRC={
 'GBmap.xlsx':PMC+'PMC12526130.1/noaf113_suppl_supplementary_tables_s1-s5.xlsx',
 'GBmap.xml':PMC+'PMC12526130.1/PMC12526130.1.xml',
 'Age.xml':PMC+'PMC9903136.1/PMC9903136.1.xml',
 'LDHA.xml':PMC+'PMC10914854.1/PMC10914854.1.xml',
 'LDHA.xlsx':PMC+'PMC10914854.1/41467_2024_46193_MOESM4_ESM.xlsx',
 'Abdelfattah.xml':PMC+'PMC8828877.1/PMC8828877.1.xml',
 'Abdelfattah.xlsx':PMC+'PMC8828877.1/41467_2022_28372_MOESM4_ESM.xlsx',
 'Neftel-anno.xlsx':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE131nnn/GSE131928/suppl/GSE131928_single_cells_tumor_name_and_adult_or_peidatric.xlsx',
}
GEO={
 'GSE131928':[''], 'GSE89567':[''], 'GSE163120':['-GPL20301','-GPL21103','-GPL24247'],
 'GSE182109':['-GPL20301','-GPL28038'],'GSE84465':[''],'GSE138794':[''], 'GSE117891':[''],
}
for g,Z in GEO.items():
 for z in Z:
  n=f'{g}{z}_series_matrix.txt.gz'
  SRC[n]=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/matrix/{n}'

def cli():
 p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=Path('sources'));p.add_argument('--download',action='store_true');return p.parse_args()

def digest(path):
 with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def wrap(s):
 return ' '.join(''.join(s.itertext()).split())

def mats(path):
 q=defaultdict(list)
 with gzip.open(path,'rt',errors='replace') as f:
  for l in f:
   if l.startswith('!series_matrix_table_begin'):break
   if l.startswith(('!Sample_','!Series_')):
    k,*r=next(csv.reader([l],delimiter='\t'))
    q[k].append(r)
 return q

def get_archives(a):
 archive={}; titles={}
 for g,plats in GEO.items():
  cells=Counter();keys=Counter();group_cells=Counter();organism_detailed={};study_id=set();official_title=''
  for pl in plats:
   q=mats(a.cache/(f'{g}{pl}_series_matrix.txt.gz'))
   org=q['!Sample_organism_ch1'][0] if q['!Sample_organism_ch1'] else []
   ts=q['!Sample_title'][0] if q['!Sample_title'] else []
   ids=q['!Sample_geo_accession'][0] if q['!Sample_geo_accession'] else []
   official_title=q['!Series_title'][0][0]
   for v in q['!Series_pubmed_id']:study_id.update(v)
   cells.update(org);organism_detailed[pl or 'sole_platform']={'organisms':dict(Counter(org)),'GSM_records':len(ids)}
   if g=='GSE182109':
    for str_ in ts:
     m=re.search(r'((?:ndGBM|rGBM|LGG)[-_ ]?\d+)',str_,re.I)
     if m:
      k=m[1].lower().replace('_','-').replace(' ','-');keys[k]+=1
      group_cells[re.split('[-0-9]',k)[0]]+=1
   titles.setdefault(g,set()).update(ids)
  archive[g]={'series_title':official_title,'GSM_records':len(titles[g]),'organism_GSM_records':cells,'platform_records':organism_detailed,'source_PMIDs':sorted(study_id)}
  if g=='GSE182109':
   archive[g].update({'per_tumor_key_group_fragment_records':dict(group_cells),
    'source_title_groups_by_pathology':dict(Counter(re.split('[-0-9]',k)[0] for k in keys)),'records_from_title_match':sum(keys.values())})
 return archive

def check_gbmap(a):
 wb=load_workbook(a.cache/'GBmap.xlsx',read_only=True,data_only=True)
 rows=list(wb['S7'].values)
 assert rows[0][:8]==('Variable','Coefficient','Exp.Coefficient.','Standard.Error','Z.Value','P.Value','Lower.95..CI','Upper.95..CI')
 w=NormalDist().inv_cdf(.975); ci_data=[];delta=[]
 for rec in rows[1:]:
  if not rec[0]:continue
  label=rec[0];b,hr,se,z,p,l,u=map(float,rec[1:8])
  L,U=math.exp(b-w*se),math.exp(b+w*se)
  err=max(abs(math.exp(L)-l),abs(math.exp(U)-u));delta.append(err)
  ci_data.append({'term':label,'reported_beta':b,'reported_HR':hr,'reported_se':se,
   'reported_z':z,'reported_p':p,'wald_p_from_printed_beta_se':math.erfc(abs(b/se)/math.sqrt(2)),
   'reported_CI':[l,u],'wald_HR_CI':[L,U],'double_exp_CI':[math.exp(L),math.exp(U)],
   'reported_contains_HR_1':l<=1<=u,'recalculated_contains_HR_1':L<=1<=U,
   'abs_max_reported_vs_second_exp':err})
 S1=[]
 for rr in wb['S1'].values:
  if any(s in str(rr[1]).lower() for s in ('neftel','darmanis','antunes','abdelfattah')):
   S1.append({'study_label':rr[1],'patients_in_table':rr[7] if rr[7] is not None else None,'cells_after_filtering':rr[8] if rr[8] is not None else None,
    'reported_types':rr[6],'assay':rr[11]})
 S4=[]
 for rr in wb['S4'].values:
  for off in range(0,28,7):
   if len(rr)>off+6 and rr[off+6]=='PTPRZ1':
    p,b,p1,p2,q,group,g=rr[off:off+7]
    S4.append({'level':off//7+1,'cluster':group,'pct_cluster':p1,'pct_all_other_cells':p2,'avg_log2_FC':b,'adjusted_p_reported':q})
 return {'S7_Cox':{'n_rows':len(ci_data),'normal_critical_value':w,
  'max_abs_difference_if_second_exp':max(delta),'n_reported_intervals_inconsistent_with_HR_and_p_at_05':sum(t['reported_contains_HR_1'] != (t['reported_p']>.05) for t in ci_data),
  'n_printed_HRs_below_printed_lower_bound':sum(y['reported_HR']<y['reported_CI'][0] for y in ci_data),'terms':ci_data},'S1_origin_subsets':S1,'S4_PTPRZ1':S4}

def check_neftel(a):
 w=load_workbook(a.cache/'Neftel-anno.xlsx',read_only=True,data_only=True)
 counts=defaultdict(Counter); donors=defaultdict(set);donor_ages=defaultdict(set); seen=set()
 for r in w.active.values:
  if r[3]!='Homo sapiens' or r[8] not in ('adult','pediatric') or not r[7]:continue
  identity,tumor,age=str(r[0]),str(r[7]).upper(),str(r[8])
  tech='Smartseq2' if 'Smartseq2' in r[5] else '10X'
  assert (tech,identity) not in seen
  seen.add((tech,identity))
  # Source series and prior published re-audit identify suffix A of donor MGH105 as this donor's additional piece.
  donor='MGH105' if tumor=='MGH105A' else tumor
  counts[tech][age]+=1;donors[tech].add(donor);donor_ages[age].add(donor)
 return {'cells_by_arm_and_age_label':dict(counts),'donor_keys_by_arm_after_MGH105A_collapse':{k:len(v) for k,v in donors.items()},
  'cross_assay_donor_key_intersection':len(donors['Smartseq2']&donors['10X']),
  'donor_keys_in_union':len(set.union(*donors.values())),'donor_keys_by_age_label':{k:len(v) for k,v in donor_ages.items()}}

def check_age(a):
 doc=ET.parse(a.cache/'Age.xml')
 table=None
 for tw in doc.findall('.//table-wrap'):
  if ' '.join(tw.findtext('label','').split()).rstrip('.')=='Table 1' or tw.get('id')=='T1':
   table=tw;break
 if table is None:raise ValueError('Table 1 unavailable')
 rows={}
 for tr in table.findall('.//tbody/tr'):
  t=[wrap(x) for x in tr.findall('td')]
  if not t or len(t)<7 or not t[0].isdigit():continue
  fields=[None if z.strip() in ('—','–','-','') else int(z.replace(',','')) for z in t[1:6]]
  rows[int(t[0])]=fields
 if len(rows)!=6:raise ValueError('unexpected adult/aged table columns')
 both=[z for z in rows.values() if z[3] and z[4]]
 young=sum(z[1] or 0 for z in rows.values());old=sum(z[2] or 0 for z in rows.values())
 return {'row_fields':['total_cells','adult_cells','aged_cells','adult_donors','aged_donors'],
  'groups':rows,'young_table_cell_n':young,'aged_table_cell_n':old,
  'donor_n_from_shared_source_rows':[sum(z[3] for z in both),sum(z[4] for z in both)],
  'aged_cells_percent_in_no_adult_donor_sources':100*sum(z[2] or 0 for z in rows.values() if z[3]==0)/old,
  'figure2_caption_names_9_adult_13_aged':any('nine adult and thirteen aged' in wrap(z) for z in doc.findall('.//fig') if ' '.join(z.findtext('label','').split()).rstrip('.')=='Figure 2')}

def check_papers(a):
 paper=ET.parse(a.cache/'LDHA.xml'); A=ET.parse(a.cache/'Abdelfattah.xml')
 p=[wrap(p) for p in paper.findall('.//body//p')]
 old=[wrap(p) for p in A.findall('.//p')]
 ref=lambda q:' '.join(wrap(z) for z in q.findall('.//ref') if '28372' in wrap(z))
 return {'Lactate_2024_has_GSE131928_in_body':any('GSE131928' in t for t in p),
 'Lactate_2024_has_44_fragment_18_people_claim':any(re.search(r'44 fragments.{0,50}18 glioma patients',t,re.I) for t in p),
 'Lactate_2024_cites_Abdelfattah_2022':bool(ref(paper)),
 'Abdelfattah_2022_has_GSE182109_body_or_data_statement':any('GSE182109' in t for t in old),
 'Abdelfattah_2022_has_44_fragment_18_people_claim':any(re.search(r'44 fragments.{0,65}18 glioma patients',t,re.I) for t in old)}

def main():
 a=cli()
 for n,url in SRC.items():
  dest=a.cache/n
  if not dest.is_file():
   if not a.download:raise FileNotFoundError(dest)
   dest.parent.mkdir(parents=True,exist_ok=True);urllib.request.urlretrieve(url,dest)
 result={'archive':get_archives(a),'GBmap':check_gbmap(a),'Neftel':check_neftel(a),'age_atlas_Table1':check_age(a),
         'publication_roles':check_papers(a),'input_sha256':{k:digest(a.cache/k) for k in SRC}}
 print(json.dumps(result,sort_keys=True,indent=2,ensure_ascii=False,allow_nan=False))
if __name__=='__main__':main()
