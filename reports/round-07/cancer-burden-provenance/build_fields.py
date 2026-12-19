#!/usr/bin/env python3
"""Extract the audited fields from the original public archive files."""
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as E
import hashlib, json, re, subprocess, sys
S=Path(sys.argv[1]) if len(sys.argv)>1 else Path('../source')
P='https://pmc-oa-opendata.s3.amazonaws.com/'
sources={
 'han.pdf': [P+'PMC11256708.1/PMC11256708.1.pdf', '10.1016/j.jncc.2024.01.006', 'pp.48–52, Tables 1–4, Discussion'],
 'han-oa.xml': [P+'PMC11256708.1/PMC11256708.1.xml', '10.1016/j.jncc.2024.01.006', 'structured Tables 1–4'],
 'diao.pdf': [P+'PMC11833671.1/PMC11833671.1.pdf', '10.1002/cac2.12627', 'pp.178, 179, 187 (PDF 1,2,10)'],
 'diao-s.xlsx': [P+'PMC11833671.1/CAC2-45-178-s001.xlsx', '10.1002/cac2.12627', 'S1 H6; S2 H6; S3 A1,I6,J6,AB35:AE35,AG35:AJ35'],
 'gco160.pdf': ['https://gco.iarc.who.int/media/globocan/factsheets/populations/160-china-fact-sheet.pdf', '', 'GLOBOCAN 2022 v1.1, 08.02.2024, pp.1–2'],
 'wjco.pdf': [P+'PMC12198859.1/PMC12198859.1.pdf', '10.5306/wjco.v16.i6.107016', 'PDF pp.4,6: Table 1 and Top 10 cancers in China'],
 'wjco-oa.xml': [P+'PMC12198859.1/PMC12198859.1.xml', '10.5306/wjco.v16.i6.107016', 'structured Table 1 and Top 10 cancers in China'],
 'zeng.pdf': [P+'PMC11401485.1/PMC11401485.1.pdf', '10.1016/j.jncc.2024.06.005', 'pp.204, 209'],
 'zeng-s.pdf': ['https://ars.els-cdn.com/content/image/1-s2.0-S2667005424000498-mmc1.pdf', '10.1016/j.jncc.2024.06.005', 'S3 and S5'],
 'zeng18.pdf': ['https://research-repository.griffith.edu.au/server/api/core/bitstreams/8da359ab-c726-489c-9bcc-f8fa703fad7b/content', '10.1016/S2214-109X(18)30127-X', 'Methods p.e557 and Table 3 p.e559'],
}
def extractpdf(f):
 return subprocess.check_output(['pdftotext','-layout',str(S/f),'-'],text=True)
def jats(f, t):
 doc=E.parse(S/f)
 return [[''.join(q.itertext()).strip() for q in r] for r in doc.findall(".//table-wrap[@id='%s']/table/tbody/tr"%t)]
def paren_value(s):
 return re.match(r'^[-−]?\d+\.\d+',s)[0].replace('−','-')
def trends():
 out=[]
 for tab in ('tbl0003','tbl0004'):
  sex=None
  for c in jats('han-oa.xml',tab):
   sex=c[0] or sex
   ts=[]
   for i in (2,4,6):
    if c[i]=='–':continue
    a,b=map(int,c[i].split('–'))
    ts.append([a,b,paren_value(c[i+1])])
   out.append([tab,sex,c[1],ts,[paren_value(t) for t in c[8:]]])
 return out
def workbook(file):
 out=[]
 with ZipFile(file) as z:
  ss=[''.join(x.itertext()) for x in E.fromstring(z.read('xl/sharedStrings.xml'))]
  for j in range(1,4):
   e=E.fromstring(z.read(f'xl/worksheets/sheet{j}.xml')); d={}
   for c in e.iterfind('.//{*}c'):
    v=c.find('{*}v')
    if v is not None:
     d[c.attrib['r']]=ss[int(v.text)] if c.get('t')=='s' else v.text
   out.append(d)
 return out
gco_text=extractpdf('gco160.pdf')
gco=[]
for l in gco_text.split('\f')[1].splitlines():
 c=re.split(r' {2,}',l.strip())
 if len(c)==11 and c[2].isdigit():
  gco.append([c[0],int(c[1].replace(' ','')),int(c[2]),int(c[9].replace(' ',''))])
assert len(gco)==32
gco_pop=[int(x.replace(' ','')) for x in re.split(r' {2,}',next(l.strip() for l in gco_text.splitlines() if l.strip().startswith('Population')))[1:]]
w=E.parse(S/'wjco-oa.xml')
para=next(''.join(p.itertext()) for p in w.iter('p') if '46.61%' in ''.join(p.itertext()) and '21.98%' in ''.join(p.itertext()))
l=para.index('21.98%'); r=para.index('11.87%',l)+len('11.87%')
pub=re.findall(r'(\d+\.\d+)%',para[l:r]); assert len(pub)==10
han_n={r[1]:r[2] for r in jats('han-oa.xml','tbl0001')}
wc=[
 {'site':r[0],'icd10':r[1],'10k':r[3],'table_pct':r[4],'ncc_10k':han_n[r[1]],'prose_pct':p}
 for r,p in zip(jats('wjco-oa.xml','T1')[:10],pub)
]
s1,s2,s3=workbook(S/'diao-s.xlsx')
names=('Breast','Cervix uteri','Corpus uteri','Ovary','Prostate','Testis')
def pairs(s):
 def rows(cols):
  return {s[f'{cols[0]}{i}']:[s.get(f'{x}{i}') for x in cols]
          for i in range(6,55) if s.get(f'{cols[0]}{i}') not in ('-',None)}
 b=rows(('G','H','I'));m=rows(('W','X','Y'));f=rows(('AM','AN','AO'))
 return [{'site':a,'sex':'F' if a in f else 'M','all':b[a][1:],'sex_specific':(f if a in f else m)[a][1:]} for a in names]
def surv_v(t0,t1):
 f0=extractpdf('zeng18.pdf')
 f0=f0[f0.index('Oral cavity and pharynx      7627'):f0.index('Data are n or % (95% CI).',f0.index('Oral cavity and pharynx      7627'))]
 f1=extractpdf('zeng-s.pdf')
 f1=f1[f1.index('Oral/Pharynx            42.2'):f1.index('We used updated weight')]
 r0=[]; r1=[]
 for l in f0.splitlines():
  c=re.split(' {2,}',l.strip())
  if len(c)<6:continue
  n=c[0].replace('Oral cavity and pharynx','Oral/Pharynx').replace('Oesophagus','Esophagus').replace('Colon–rectum','Colon-rectum').replace('Leukaemia','Leukemia')
  v=[re.findall(r'[-−–]?\d+\.\d+',x.replace('·','.')) for x in c[2:6]]
  r0.append((n,v))
 for l in f1.splitlines():
  c=re.split(' {2,}',l.strip())
  if len(c)<7 or not re.match(r'\d+\.\d+ \(',c[1]):continue
  r1.append((c[0],[re.findall(r'[-−–]?\d+\.\d+',x) for x in c[1:5]]))
 assert len(r0)==len(r1)==27, (len(r0),len(r1))
 assert [n for n,_ in r0]==[n for n,_ in r1]
 return [[n,v0,v1] for (n,v0),(_,v1) in zip(r0,r1)]
f={'sources':{k:{'url':v[0],'doi':v[1],'locator':v[2],
      'sha256':hashlib.sha256((S/k).read_bytes()).hexdigest()} for k,v in sources.items()},
   'iarc_2022':{'population_male_female_all':gco_pop,'all_cases':int(s1['H6']),
      'all_deaths':int(s2['H6']),'site_cases_rank_prevalence':gco},
   'diao_s3':{'title_A1':s3['A1'], 'china_asr_table_pairs':{'S1':pairs(s1),'S2':pairs(s2)},
      'china_all_33_rows':[[s3[f'H{i}'],s3[f'I{i}'],s3[f'J{i}']] for i in range(6,39)],
      'aggregate_total_cells':{x:s3[x] for x in ('I6','J6','K6','AC6','AD6','AW6','AX6')},
      'eye_cells':{x:s3[x] for x in ('H38','I38','AV36','AW36','AB35','AC35','AD35','AE35','M38','N38','BA36','BB36','AG35','AH35','AI35','AJ35')}},
   'han_trends':trends(),'wjco10':wc,
   'relative_survival_17_registries':surv_v(None,None)}
print(json.dumps(f,indent=2,ensure_ascii=False))
