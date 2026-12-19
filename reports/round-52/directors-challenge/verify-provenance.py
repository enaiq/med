#!/usr/bin/env python3
"""Rebuild control-file identity and article-figure aggregate checks; never emit IDs."""
import argparse,csv,gzip,hashlib,io,json,re,tarfile,urllib.request,importlib.util
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET
import numpy as np

URL={
'jacob-caarray.tar.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE68nnn/GSE68465/suppl/GSE68465_caArray_jacob-00182.tar.gz',
'GSE68465.matrix.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE68nnn/GSE68465/matrix/GSE68465_series_matrix.txt.gz',
'ge.xml':'https://pmc-oa-opendata.s3.amazonaws.com/PMC10895292.1/PMC10895292.1.xml',
'Ge-fig3.jpg':'https://pmc-oa-opendata.s3.amazonaws.com/PMC10895292.1/img_3.jpg',
'Ge-fig4.jpg':'https://pmc-oa-opendata.s3.amazonaws.com/PMC10895292.1/img_4.jpg',
'gyorffy.xml':'https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0082241&type=manuscript',
}
spec=importlib.util.spec_from_file_location('stats',Path(__file__).with_name('verify-audit.py'))
stats=importlib.util.module_from_spec(spec);spec.loader.exec_module(stats)

def h(x):return hashlib.sha256(x).hexdigest()

def control(cache):
 wanted={'Controls.sdrf','jacob-00182.sdrf'}
 tables={}; sums={}
 with tarfile.open(cache/'jacob-caarray.tar.gz','r|gz') as t:
  for x in t:
   key=Path(x.name).name
   if key in wanted:
    raw=t.extractfile(x).read()
    sums[key]=h(raw)
    rows=csv.reader(io.StringIO(raw.decode('utf-8-sig')),delimiter='\t')
    head=next(rows); occ=Counter(); cols=[]
    for z in head:
     occ[z]+=1; cols.append(z if occ[z]==1 else f'{z} ({occ[z]})')
    tables[key]=[dict(zip(cols,r)) for r in rows]
    if tables.keys()==wanted: break
 orig=tables['Controls.sdrf']; exp=[a for a in tables['jacob-00182.sdrf'] if a['Provider']=='Stratagene']
 k='Array Data File'
 n1={a[k].lower() for a in orig}; n2={a[k].lower() for a in exp}
 with gzip.open(cache/'GSE68465.matrix.gz','rt') as f:
  for line in f:
   if line.startswith('!Sample_source_name_ch1'):
    source=next(csv.reader([line],delimiter='\t'))[1:]
   if line.startswith('!Sample_characteristics_ch1') and 'disease_state:' in line:
    disease=next(csv.reader([line],delimiter='\t'))[1:]
   if line.startswith('!Sample_supplementary_file') and '.CEL.gz' in line:
    suppl=next(csv.reader([line],delimiter='\t'))[1:];break
 n3={re.sub(r'^GSM[0-9]+_', '', Path(f).name,flags=re.I).lower().removesuffix('.gz') for i,f in enumerate(suppl) if source[i]=='Stratagene'}
 return {'sdrf_members_sha256':sums,'control_n':len(n1),'control_provider':dict(Counter(a['Provider'] for a in orig)),'control_material_types_by_stage':{stage:dict(Counter(row[col] for row in orig)) for stage,col in [('source','Material Type'),('array_sample','Material Type (2)'),('extract','Material Type (3)'),('labelled_extract','Material Type (4)')]},'original_export_n':len(n2),'original_export_organism_part_empty':sum(not a['Characteristics[OrganismPart]'].strip() for a in exp),'original_export_disease_state_empty':sum(not a['Characteristics[DiseaseState]'].strip() for a in exp),'geo_n':len(n3),'geo_control_disease_state':dict(Counter(disease[i].split(': ',1)[1] for i in range(len(source)) if source[i]=='Stratagene')),'CEL_identical_key_set':n1==n2==n3}

def prior_parts(cache):
 x=ET.parse(cache/'gyorffy.xml')
 tab=x.find('.//table-wrap')
 ca=[[(''.join(v.itertext())).strip() for v in tr.findall('td')] for tr in tab.findall('.//tr') if tr.find('td') is not None and ''.join(tr.find('td').itertext()).strip()=='caArray']
 refs=[re.sub(r'\s+',' ',''.join(z.itertext())).strip() for z in x.findall('.//ref') if z.findtext('label')=='17']
 return {'caArray_row_leading':ca[0][:4],'PLOS_caArray_ref17':refs[0]}

def figure_sensitivity(cache):
 x=ET.parse(cache/'ge.xml')
 tab=x.find('.//table-wrap')
 tcj_table={}
 for tr in tab.findall('.//tr'):
  d=[''.join(a.itertext()).strip() for a in tr.findall('td')]
  if len(d)==4 and d[0].startswith('GSE'):tcj_table[d[0]]=list(map(int,d[1:]))
 m,c,e=stats.read_geo(cache/'GSE68465.matrix.gz',{'204033_at'})
 vals=e['204033_at']; tumor=np.array(c['disease_state'])=='Lung Adenocarcinoma'
 times=np.array([float(v) if re.fullmatch(r'[0-9.]+',v) else np.nan for v in c['months_to_last_contact_or_death']])
 status=np.array(c['vital_status'])
 event=status=='Dead';valid=np.isfinite(times)&np.isin(status,['Dead','Alive'])
 radiation=np.array(c['clinical_treatment_adjuvant_rt'])=='Yes'
 output={}
 inputs=[('A',tumor,[0,50,100,150,200],[220,87,25,7,1],[222,123,19,4,0],.0007),('B',tumor&radiation,[0,25,50,75,100,125],[32,18,9,4,2,0],[32,23,15,8,3,1],.037)]
 for fig,source,grids,actualhi,actuallo,p in inputs:
  trials={}
  for median_scope in ('source_labels','complete_OS','full_tumor_complete_OS'):
   basis={'source_labels':source,'complete_OS':source&valid,'full_tumor_complete_OS':tumor&valid}[median_scope]
   cut=float(np.median(vals[basis]))
   for rule in ('equal_low','equal_high','exclude_equal'):
    keep=source&valid
    if rule=='exclude_equal': keep=keep&(vals!=cut)
    group=vals>=cut if rule=='equal_high' else vals>cut
    hix=keep&group; lox=keep&~group
    phi=[int(np.sum(hix&(times>=t))) for t in grids];plo=[int(np.sum(lox&(times>=t))) for t in grids]
    trials[median_scope+'_'+rule]={'n':int(keep.sum()),'at_risk_high':phi,'at_risk_low':plo,'logrank_p':stats.km(times[keep],event[keep],group[keep]),'distance_risk_counts_L1':sum(abs(a-b) for a,b in zip(phi+plo,actualhi+actuallo))}
  output[fig]={'visual_read':{'reported_p':p,'at_risk_high':actualhi,'at_risk_low':actuallo,'time_marks':grids},'public_probe_trials':trials}
 return {'table_1_tumor_comparison_total':tcj_table,'figure_4':output}

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=Path('geo'));p.add_argument('--download',action='store_true');a=p.parse_args()
 for f,url in URL.items():
  if not (a.cache/f).is_file():
   if not a.download:p.error(f'missing {a.cache/f}')
   a.cache.mkdir(parents=True,exist_ok=True);urllib.request.urlretrieve(url,a.cache/f)
 print(json.dumps({'source_sha256':{k:stats.sha(a.cache/k) for k in URL},'original_controls':control(a.cache),'KM_Plotter_2013':prior_parts(a.cache),'Ge_2024':figure_sensitivity(a.cache)},indent=2,ensure_ascii=False,sort_keys=True))
