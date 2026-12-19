#!/usr/bin/env python3
"""Rebuild article-specific source checks from original PDF, JATS, STR and TCGA records.

Usage: python verify.py RAW_DIRECTORY [--download]
Needs Poppler (pdftotext), PyMuPDF (fitz), and openpyxl. No participant-level
records are included in output. The download flag retrieves public originals.
"""
from pathlib import Path
from collections import Counter, defaultdict
from decimal import Decimal
from math import erfc, sqrt, log10
from urllib.request import Request, urlopen
from urllib.parse import urlencode
from concurrent.futures import ThreadPoolExecutor
import xml.etree.ElementTree as ET
import argparse, csv, gzip, hashlib, json, re, subprocess
import fitz
import openpyxl

ap=argparse.ArgumentParser()
ap.add_argument('raw',type=Path)
ap.add_argument('--download', action='store_true')
opt=ap.parse_args()
root=opt.raw
PMC='https://pmc-oa-opendata.s3.amazonaws.com/'
U={
'jbr.pdf':PMC+'PMC13851467.1/PMC13851467.1.pdf',
'jbr.xml':PMC+'PMC13851467.1/PMC13851467.1.xml',
'jbr-s1.pdf':PMC+'PMC13851467.1/jbr-40-6-628-S1.pdf',
'nat.pdf':PMC+'PMC12749498.1/PMC12749498.1.pdf',
'nat.xml':PMC+'PMC12749498.1/PMC12749498.1.xml',
'nat-sup.pdf':PMC+'PMC12749498.1/41467_2025_66319_MOESM1_ESM.pdf',
'nat-report.pdf':PMC+'PMC12749498.1/41467_2025_66319_MOESM2_ESM.pdf',
'nat-peer.pdf':PMC+'PMC12749498.1/41467_2025_66319_MOESM3_ESM.pdf',
'plos.xml':'https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0170384&type=manuscript',
'ye.pdf':'https://journals.plos.org/plosone/article/file?id=10.1371%2Fjournal.pone.0170384&type=printable',
'vendor.pdf':'https://www.ubigene.com/instruction/product/Cell%20Use%20Instruction%20-%20SGC-7901%20Cell%20Line.pdf',
'vendor-us.pdf':'https://www.ubigene.us/instruction/product/Cell%20Use%20Instruction%20-%20SGC-7901%20Cell%20Line.pdf',
'vendor-mgc.pdf':'https://www.ubigene.com/instruction/product/Cell%20Use%20Instruction%20-%20MGC-803%20Cell%20Line.pdf',
'vendor-bgc.pdf':'https://www.beyotime.com/Manual/C6123%20BGC-823%20%28Human%20Gastric%20Cancer%20Cells%29.pdf',
'hela-atcc.html':'https://www.atcc.org/products/ccl-2',
'ags-atcc.html':'https://www.atcc.org/products/crl-1739',
'iclac.xlsx':'https://iclac.org/wp-content/uploads/Cross-Contaminations_v13_distribution.xlsx',
'aim-admixture.tsv':'https://api.gdc.cancer.gov/data/1300fae0-278d-4c73-8218-c140eee4f7fc',
'xena-old.tsv':'https://tcga.xenahubs.net/download/TCGA.STAD.sampleMap/STAD_clinicalMatrix',
'xena-hiseq.gz':'https://tcga.xenahubs.net/download/TCGA.STAD.sampleMap/HiSeqV2.gz',
'xena-hiseq.json':'https://tcga.xenahubs.net/download/TCGA.STAD.sampleMap/HiSeqV2.json',
}
def gdc(endpoint,fields,filters):
 return 'https://api.gdc.cancer.gov/'+endpoint+'?'+urlencode({'filters':json.dumps(filters,separators=(',',':')),'fields':fields,'size':1000})
U['gdc-stad.json']=gdc('cases','submitter_id,demographic.race,samples.submitter_id,samples.sample_type',{'op':'in','content':{'field':'project.project_id','value':['TCGA-STAD']}})
U['gdc-rna.json']=gdc('files','file_id,submitter_id,associated_entities.entity_submitter_id,associated_entities.entity_type,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type',{'op':'and','content':[{'op':'in','content':{'field':k,'value':[v]}} for k,v in {'cases.project.project_id':'TCGA-STAD','data_type':'Gene Expression Quantification','analysis.workflow_type':'STAR - Counts','access':'open'}.items()]})
if opt.download:
 root.mkdir(exist_ok=True,parents=True)
 def fetch(k):
  if not (root/k).exists():
   with urlopen(Request(U[k],headers={'User-Agent':'Mozilla/5.0'}),timeout=40) as f:
    (root/k).write_bytes(f.read())
 with ThreadPoolExecutor(8) as pool: list(pool.map(fetch,U))

def pdf(f,page=None):
 with fitz.open(root/f) as d:
  return '\n'.join(p.get_text() for p in d) if page is None else d[page-1].get_text()
def layout(f):
 return subprocess.check_output(['pdftotext','-layout',str(root/f),'-'],text=True)
def ws(t):
 return ' '.join(t.split())
def fmt_locus(k):
 k=k.upper().replace(' ','').replace('_','')
 return 'AMEL' if k=='AMELOGENIN' else k
def alleles(v):
 a=set()
 for t in re.split(r'[,\s]+',v.strip()):
  if t in ('X','Y'): a.add(t)
  elif re.fullmatch(r'\d+(?:\.\d+)?',t): a.add(str(Decimal(t).normalize().quantize(Decimal('1'))) if Decimal(t)%1==0 else str(Decimal(t).normalize()))
 return sorted(a)
def vendor(f):
 m={}
 with fitz.open(root/f) as d:
  for p in d[:2]:
   W=p.get_text('words')
   for k in W:
    if 40<k[0]<100 and re.fullmatch(r'(D\d+S\d+|VWA|TH01|AMEL|TPOX|CSF1PO|PENTA[DE]|FGA)',k[4]):
     vals=' '.join(w[4] for w in W if 110<w[0]<350 and abs(w[1]-k[1])<2)
     m[k[4]]=alleles(vals)
 assert len(m)==21 and all(m.values()),m
 return m
def atcc(f):
 s=(root/f).read_text()
 t=re.search(r'(?i)Amelogenin:.*?(?=</[a-z]+>)',s)
 # Match each bracket-delimited genotype in the product STR section.
 t=s[s.lower().index('amelogenin:'):]
 t=t.split('</p>',1)[0]
 r={fmt_locus(k):alleles(v) for k,v in re.findall(r'([A-Za-z0-9_]+):\s*([0-9XY, .]+)\s*</br>',t)}
 assert len(r)>=9 and r['AMEL']==['X'],r
 return r

sgc,mgc=vendor('vendor.pdf'),vendor('vendor-mgc.pdf')
assert (root/'vendor.pdf').read_bytes()==(root/'vendor-us.pdf').read_bytes()
sel=ET.parse(root/'plos.xml').find('.//table-wrap[@id="pone.0170384.t003"]')
rr=[[ws(''.join(td.itertext())) for td in tr] for tr in sel.findall('.//tr')]
def plos_row(k):
 return {fmt_locus(l):alleles(v) for l,v in zip(rr[0][1:],next(r for r in rr if r[0]==k)[1:])}
h1=plos_row('SGC-7901a1')
h2=plos_row('MGC-803b1')
ptext=ws(layout('ye.pdf'))
assert 'SGC-7901a1 13,14 11,12 27,28 16 18,19' in ptext and 'MGC-803b1 13 10,11,12 27,28 13 18,19' in ptext

# C6123 peak labels transcribed from the original PDF pages 2 and 3. The
# colored electropherograms are images, so this branch uses visual transcription.
btxt=ws(pdf('vendor-bgc.pdf'))
assert 'C6123' in btxt and 'HeLa' in btxt
bgc={k:alleles(v) for k,v in {'AMEL':'X','D16S539':'9,10','D7S820':'8,12','D5S818':'11,12','TH01':'7','TPOX':'8,12','VWA':'16,18','D13S317':'12,14','CSF1PO':'9,10'}.items()}

hela,ags=atcc('hela-atcc.html'),atcc('ags-atcc.html')
core={'D5S818','D13S317','D7S820','D16S539','VWA','TH01','TPOX','CSF1PO'}
def match(a,b,subset=None):
 common=sorted((a.keys()&b.keys()) if subset is None else (a.keys()&b.keys()&set(subset)))
 common_alleles=sum(len(set(a[k])&set(b[k])) for k in common)
 return {'matched_loci':sum(a[k]==b[k] for k in common),'common_loci':len(common),
  'shared_alleles':common_alleles,'alleles_total':sum(len(a[k])+len(b[k]) for k in common),
  'symmetric_allele_match':2*common_alleles/sum(len(a[k])+len(b[k]) for k in common),
  'rows':{k:[a[k],b[k]] for k in common}}
check={
 'SGC_vs_Huang2017_SGC_7901a1':match(sgc,h1),
 'MGC_vs_Huang2017_MGC_803b1':match(mgc,h2),
 'SGC_vs_ATCC_HeLa_core':match(sgc,hela,core),
 'SGC_vs_ATCC_AGS_core':match(sgc,ags,core),
 'BGC_vs_ATCC_HeLa_core':match(bgc,hela,core),
 'BGC_vs_ATCC_AGS_core':match(bgc,ags,core),
 'BGC_vs_ATCC_HeLa_all_published':match(bgc,hela),
 'SGC_vs_ATCC_HeLa_all_common':match(sgc,hela),
 'MGC_vs_ATCC_HeLa_core':match(mgc,hela,core),
}
assert check['SGC_vs_Huang2017_SGC_7901a1']['matched_loci']==20,check
assert check['MGC_vs_Huang2017_MGC_803b1']['matched_loci']==20,check
assert check['SGC_vs_ATCC_HeLa_core']['matched_loci']==8,check
assert check['SGC_vs_ATCC_AGS_core']['matched_loci']==0,check
assert check['BGC_vs_ATCC_HeLa_core']['matched_loci']==7,check
ms=openpyxl.load_workbook(root/'iclac.xlsx',read_only=True,data_only=True)
ids={'ICLAC-00570','ICLAC-00577','ICLAC-00588'}
iclac=[{'row':i,'name':r[0],'register_id':r[1],'reported_disease':r[3],'CVCL':r[4],'register_identity':r[5],'cited_pmids':r[10]} for i,r in enumerate(ms.worksheets[0].values,1) if r[1] in ids]
assert {x['register_id'] for x in iclac}==ids
assert all(x['register_identity'].startswith('HeLa') or x['register_identity'].startswith('Hybrid') for x in iclac)

def jats_text(f):
 return ws(''.join(ET.parse(root/f).getroot().itertext()))
p=ws(pdf('jbr.pdf',3));j=jats_text('jbr.xml')
assert 'YC-C055' in p and 'YC-C055' in j and 'short tandem repeat (STR) profiling' in p
assert '7.09 nmol/L' in j and '7.13 μmol/L' in j
assert len(re.findall(r'SGC[-‑]7901',p))>=2
r=ws(layout('nat-report.pdf'));p=ws(pdf('nat.pdf',11));j=jats_text('nat.xml')
assert 'Cell line source(s) ATCC.' in r and 'No commonly misidentified cell lines were used in the study.' in r
for c in ('CRL-3216','CRL-1739','CCL-121','YC-C081','YC-C055','C6123'):
 assert c in p.replace("- ","-") and c in j,c
assert 'Medical Genome Facility' in p
for pp in (2,13):
 assert 'The authors focus on two GC cell lines (AGS and MGC-803)' in ws(pdf('nat-peer.pdf',pp))
assert 'MGC-803-R xenograft tumor models' in ws(pdf('nat-sup.pdf'))
assert 'BGC-823 xenograft tumor models' in ws(pdf('nat-sup.pdf'))

sources={k:{'url':v,'sha256':hashlib.sha256((root/k).read_bytes()).hexdigest(),'bytes':(root/k).stat().st_size} for k,v in U.items()}

# Public TCGA case-to-sample joins; both expression snapshots have unique
# sample keys. Each count is based on reported race and solid tissue normal,
# with distinct counts at sample level and person level.
def label_counts(samples):
 by=defaultdict(set);cases=defaultdict(set)
 for sample,patient,race,kind in samples:
  by[(race,kind)].add(sample); cases[(race,kind)].add(patient)
 return {r:{k:{'samples':len(by[r,k]),'cases':len(cases[r,k])} for k in ('Primary Tumor','Solid Tissue Normal')} for r in sorted({z[0] for z in by})}
G=json.loads((root/'gdc-stad.json').read_text())['data']
F=json.loads((root/'gdc-rna.json').read_text())['data']
assert G['pagination']['total']==len(G['hits']) and F['pagination']['total']==len(F['hits'])
race={c['submitter_id']:c.get('demographic',{}).get('race','field missing') for c in G['hits']}
gdc_all=[(s['submitter_id'],c['submitter_id'],race[c['submitter_id']],s['sample_type']) for c in G['hits'] for s in c['samples']]
gdc_rna=[]
for f in F['hits']:
 for c in f['cases']:
  for s in c['samples']:
   assert any(a['entity_submitter_id'].startswith(s['submitter_id']+'-') for a in f['associated_entities'])
   gdc_rna.append((s['submitter_id'],c['submitter_id'],race[c['submitter_id']],s['sample_type']))
with gzip.open(root/'xena-hiseq.gz','rt') as f:
 columns=next(f).rstrip().split('\t')[1:]
assert len(columns)==len(set(columns))==450
with (root/'xena-old.tsv').open() as f:
 m={v['sampleID']:v for v in csv.DictReader(f,delimiter='\t')}
assert set(columns)=={k for k,v in m.items() if v['_GENOMIC_ID_TCGA_STAD_exp_HiSeqV2']}
xena=[(k,m[k]['_PATIENT'],race[m[k]['_PATIENT']],m[k]['sample_type']) for k in columns]
gdc_rna_counts=label_counts(gdc_rna);xena_counts=label_counts(xena)
assert gdc_rna_counts['asian']['Solid Tissue Normal']['samples']==7
assert xena_counts['asian']['Solid Tissue Normal']['samples']==8

# Independent ancestry field: published five-population ADMIXTURE summaries,
# joined on the TCGA case key, not on a phenotype/location proxy.
with (root/'aim-admixture.tsv').open() as f:
 aa=defaultdict(set)
 for v in csv.DictReader(f,delimiter='\t'):
  aa[v['PARTICIPANT'][:12]].add((float(v['EAS']),float(v['SAS'])))
ancestry={}
for name,sample_set in [('Xena_HiSeqV2',xena),('GDC_STAR',gdc_rna)]:
 pat={rec[1] for rec in sample_set if rec[3]=='Solid Tissue Normal'}
 # Retain all published aliquot tuples for each matched case. Exact call
 # bounds at each threshold assign every discordant case both ways.
 observed=[aa[k] for k in pat if aa[k]]
 missing=len(pat)-len(observed)
 stats={}
 for cut in (.5,.8,.9):
  out={}
  for lab, func in [('EAS_only',lambda v:v[0]),('EAS_plus_SAS',sum)]:
   out[lab+'_minimum']=sum(all(func(v)>=cut for v in vv) for vv in observed)
   out[lab+'_maximum']=sum(any(func(v)>=cut for v in vv) for vv in observed)
  out['EAS_plus_SAS_including_every_missing_as_positive']=out['EAS_plus_SAS_maximum']+missing
  stats[str(cut)]=out
 ancestry[name]={'solid_normal_n':len(pat),'unmapped':missing,
  'cases_with_distinct_aliquot_values':sum(len(vv)>1 for vv in observed),'thresholds':stats}
assert ancestry['Xena_HiSeqV2']['thresholds']['0.5']['EAS_plus_SAS_including_every_missing_as_positive']==9
assert ancestry['GDC_STAR']['thresholds']['0.5']['EAS_plus_SAS_including_every_missing_as_positive']==8

# Supplemental Fig. 1: count the published path rectangles, including
# plotted groups on each side of the explicit gap following column 17.
with fitz.open(root/'jbr-s1.pdf') as d:
 p=d[1];draw=p.get_drawings()
 supp={}
 for name,w,ylo,yhi,ntum in [('White',1.5,262,370,238),('Asian',1.6,405,512,64)]:
  rows=defaultdict(list)
  for z in draw:
   rc=z['rect']
   if z['type']=='f' and len(z['items'])==1 and round(rc.width,1)==w and 7<rc.height<9 and ylo<rc.y0<yhi:
    rows[round(rc.y0,1)].append(rc.x0)
  sizes=[]
  for xs in rows.values():
   xs.sort()
   i=max(range(len(xs)-1),key=lambda k:xs[k+1]-xs[k])+1
   sizes.append([i,len(xs)-i])
  assert len(sizes)==14 and all(v==[17,ntum] for v in sizes),sizes
  supp[name]={'pathway_rows':len(sizes),'normal_columns':sizes[0][0],'tumor_columns':sizes[0][1]}

# Fig. 6: native PDF step path quantization into half-month ticks and
# multiples of starting group sizes. Report event-group totals, not ID data.
H={}
with fitz.open(root/'jbr.pdf') as d:
 p=d[14];draw=p.get_drawings()
 shapes=sorted([z for z in draw if z['type']=='s' and len(z['items'])>18 and 375<z['rect'].x0<389 and 540<z['rect'].y0<557 and z['rect'].y1>640],key=lambda z:-len(z['items']))
 assert [len(z['items']) for z in shapes]==[26,20]
 for g,n,z in zip(('Han','Mongolian'),(20,14),shapes):
  tab={};geom=[]
  for kind,a,b in z['items']:
   if abs(a.x-b.x)>.005:continue
   t=(a.x-z['rect'].x0)/5.166
   cnt=(b.y-a.y)*n/z['rect'].height
   assert abs(t-round(2*t)/2)<.008 and abs(cnt-round(cnt))<.004
   tab[round(2*t)/2]=round(cnt)
   geom.append([round(t,5),round(cnt,6)])
  assert sum(tab.values())==n
  H[g]={'counts':tab,'geometry_months_count_units':geom}
counts={g:z['counts'] for g,z in H.items()}
u=0;v=0;nH=20;nM=14
for t in sorted(counts['Han'].keys()|counts['Mongolian'].keys()):
 dH=counts['Han'].get(t,0);dM=counts['Mongolian'].get(t,0);de=dH+dM;n=nH+nM
 u+=dH-de*nH/n
 if n>1:v+=nH*nM*de*(n-de)/(n*n*(n-1))
 nH-=dH;nM-=dM
lp=erfc(abs(u)/sqrt(2*v))
risks={g:[N-sum(d for t,d in counts[g].items() if t<time) for time in (0,5,10,15,20,25)] for g,N in (('Han',20),('Mongolian',14))}
assert round(lp,3)==.042 and risks=={'Han':[20,8,5,2,1,0],'Mongolian':[14,11,8,3,2,2]}

# Extra calibration: reported dose grids in the native supplemental PDF.
with fitz.open(root/'jbr-s1.pdf') as d:
 p=d[4]
 dose={}
 for name,xbase,lo,hi,expected in [('paclitaxel',177.142,174,282,[1,5,10,50,100]),('oxaliplatin',361.4,368,471,[2,5,10,20,50,100])]:
  xs=sorted((z['rect'].x0+z['rect'].x1)/2 for z in p.get_drawings() if z['type']=='fs' and len(z['items'])==4 and lo<z['rect'].x0<hi and 359<z['rect'].y0<470 and abs(z['rect'].width-4.22)<.12)
  assert len(xs)==len(expected),(name,xs)
  offsets=[(x-xbase)/(50.45 if name=='paclitaxel' else 50.47) for x in xs]
  assert max(abs(a-log10(v)) for a,v in zip(offsets,expected))<.012,(offsets,expected)
  dose[name]={'plotted_dose_units':expected,'log_axis_digitized':offsets}

print(json.dumps({'sources':sources,'catalogue_count':{'YC-C055':len(sgc),'YC-C081':len(mgc),'C6123':len(bgc)},
 'str_checks':check,'iclac':iclac,
 'TCGA_STAD':{'GDC_all_biospecimens':label_counts(gdc_all),'GDC_RNA_open_STAR_file_count':len(gdc_rna),
  'GDC_RNA_counts':gdc_rna_counts,'Xena_HiSeqV2_expression_columns':len(columns),'Xena_RNA_counts':xena_counts,
  'supplement_PDF_paths':supp,'independent_ancestry_sensitivity':ancestry},
 'positive_controls':{'Fig6':{'risk_table_reconstructed':risks,'all_published_curves_event_records':H,'log_rank_p':lp,'log_rank_statistic':u*u/v},
                       'S5_dose_grid':dose}},ensure_ascii=False,indent=2))
