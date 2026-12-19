#!/usr/bin/env python3
"""Public-source audit for CACA, national bilingual guidance, and Liu et al.
Usage: python verify.py /path/to/source-files [--download] > results.json
Requirements: Python 3.9+, Poppler pdftotext; optional render: pdftoppm.
The scanned Liu PDF is source-linked; numbers are read from the page images.
"""
import argparse, concurrent.futures, hashlib, html, json, math, re, subprocess, unicodedata
from decimal import Decimal
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request, urlopen

src = {
 'caca21-jour.pdf': ('https://www.china-oncology.com/rc-pub/front/front-article/download/144054980/lowqualitypdf/'+quote('子宫颈癌诊断与治疗指南（2021年版）.pdf'), '10.19401/j.cnki.1007-3639.2021.06.06', 'publisher PDF pp.475–476', 'caff8db6d67d6cecb611508bcee39a3631c72565c5a696fde6dda5cacd1328c8'),
 'caca21-found.pdf': ('https://www.chzlfz.org.cn/storage/system/2021%E5%B9%B4%E7%89%88%EF%BC%89.pdf','10.19401/j.cnki.1007-3639.2021.06.06','China Cancer Foundation mirror of the issue pages','caff8db6d67d6cecb611508bcee39a3631c72565c5a696fde6dda5cacd1328c8'),
 'caca21-pres.pdf': ('https://jhxrmyy.com/upfile/202109/2021090652494497.pdf','10.19401/j.cnki.1007-3639.2021.06.06','hospital mirror of the issue pages','2f3ea4c61cc422c4b0728e5bac526235f6af42ba2b2ec14e4b0f822969bf1f4c'),
 'ajcc.pdf': ('https://www.facs.org/media/32rfk0iq/ajcc-cervix-uteri-version-9.pdf','10.3322/caac.21663','American College of Surgeons v9 training slide 24, PDF p.8','ef98aec04fc6b00023feb29b8c966d779dda15a79a74769397c15320ed7c922f'),
 'nhc-cn.pdf': ('https://www.nhc.gov.cn/cms-search/downFiles/361f086b71214c4e8336fa7d251dc020.pdf', None, 'National Health Commission 2022 Chinese version, pp.14,15,20','2fff6f9823da406ff6efd4ae613bf0c88ca7a5e1ce3f082f52fa287f041288e8'),
 'figo19cor.pdf': ('https://necervix.com/research/FIGO%20Staging%202019.pdf','10.1002/ijgo.12969','FIGO 2019 corrigendum, Box 1, original issue layout','c7e3feb3584ac254572fef88c8f1aaa5f5e1316a734a6d312f16e826e68d61be'),
 'figo19orig-pdf.pdf': ('https://portaldeboaspraticas.iff.fiocruz.br/wp-content/uploads/2021/04/ijgo.12611.pdf','10.1002/ijgo.12611','FIGO 2018 precursor, Table 1; copy hosted by Fiocruz','b9d44b358f5033a32888f2b7ec688acd2647129c37b019d3121a2459d6cfee04'),
 'figo25.pdf': ('https://pmc-oa-opendata.s3.amazonaws.com/PMC12411820.1/PMC12411820.1.pdf','10.1002/ijgo.70277','FIGO 2025 Table 1','2c3a49148c61665cd0f1111c8269409f4c60c267cef271fa0f6323f07224ab53'),
 'capital21-pdf-cdn.pdf': ('https://journal03.magtech.org.cn/Jweb_sdykdxxb/CN/article/downloadArticleFile.do?attachType=PDF&id=6782','10.3969/j.issn.1006-7795.2021.06.020','publisher PDF, printed pp.1028–1030 (file pp.3–5)','ff4e2039a731edbec853f5b8a2fdcd445e9d228f594a5d8dc37f49f4a8d88057'),
 'radiation25.html': ('https://cs.medjournals.cn/article/doi/full/10.3760/cma.j.cn113030-20250425-00160','10.3760/cma.j.cn113030-20250425-00160','publisher public HTML header, intro and embedded JATS appendix ap1', None),
 'fourc.html': ('https://link.springer.com/article/10.1186/s12893-025-02917-6','10.1186/s12893-025-02917-6','publisher Results, Figure 1 and sample definition',None),
}
URL_EN = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC9273580/'
p=argparse.ArgumentParser()
p.add_argument('source_dir',type=Path)
p.add_argument('--download',action='store_true')
a=p.parse_args()
raw=a.source_dir
if a.download:
 raw.mkdir(exist_ok=True,parents=True)
 def fetch(name):
  url=src[name][0]
  if (raw/name).is_file() and (raw/name).stat().st_size: return
  req=Request(url,headers={'User-Agent':'Mozilla/5.0', 'Referer':url.rsplit('/',1)[0]+'/'})
  with urlopen(req,timeout=45) as f: (raw/name).write_bytes(f.read())
 with concurrent.futures.ThreadPoolExecutor(max_workers=6) as e: list(e.map(fetch,src))

def pdf(name,start=None,end=None):
 pages=[] if start is None else ['-f',str(start),'-l',str(end or start)]
 return subprocess.check_output(['pdftotext',*pages,'-layout',str(raw/name),'-']).decode()
def clean(s):
 return re.sub(r'\s+','',unicodedata.normalize('NFKC',s))
def compact_lines(s):
 return [clean(x) for x in s.splitlines() if x.strip()]
def must(text,need):
 for s in need: assert clean(s) in clean(text), s

source_hashes={}
for name,(u,d,l,h) in src.items():
 b=(raw/name).read_bytes()
 got=hashlib.sha256(b).hexdigest()
 if h: assert b.startswith(b'%PDF-') and got==h, (name,got)
 source_hashes[name]={'url':u,'doi':d,'location':l,'sha256':got,'bytes':len(b)}
source_hashes['cjcr-en-original-html']={'url':URL_EN,'doi':'10.21147/j.issn.1000-9604.2022.03.06','location':'Table 2, sections 6.1.2 (1), 6.2 text after Table 3, manually inspected full-text typeset table'}

caca={}
for name in ('caca21-jour.pdf','caca21-found.pdf','caca21-pres.pdf'):
 caca_figo=pdf(name,2)
 caca_tnm=pdf(name,3)
 lines=compact_lines(caca_tnm)
 i=next(i for i,s in enumerate(lines) if s.startswith('T1b1'))
 assert lines[i:i+3]==['T1b1肿瘤间质浸润>5.0mm和肿瘤最大径≤2.0cm','肿瘤最大径>2.0cm,但≤4.0cm','T1b2肿瘤最大径>4.0cm'], lines[i:i+3]
 assert lines[i+3].startswith('T2肿瘤'),lines[i+3]
 assert not any(s.startswith('T1b3') for s in lines)
 must(caca_tnm,['表2 AJCC（第9版）TNM分期','临床可见的局限于子宫颈的肿瘤'])
 must(caca_figo,['ⅠB1 间质浸润深度＞5.0 mm而最大径线≤2.0 cm','ⅠB2 最大径线＞2.0 cm而≤4.0 cm','ⅠB3 最大径线＞4.0 cm'])
 caca[name]={'rows_pdf_3':[['T1b1','depth >5 mm; diameter <=2 cm'],[None,'diameter >2 cm and <=4 cm'],['T1b2','diameter >4 cm']],'same_edition_pdf_2_labels':['IB1','IB2','IB3']}
must(pdf('ajcc.pdf',8),['T1b1 >5mm stromal invasion depth','T1b2 >2cm and ≤4cm dimension','T1b3 New category >4cm dimension','Clinically visible lesion','removed per FIGO'])

fixed=['IA1 Measured stromal invasion ≤3 mm','IA2 Measured stromal invasion >3 mm and ≤5 mm','IB1 Invasive carcinoma >5 mm depth of stromal invasion and ≤2 cm','IB2 Invasive carcinoma >2 cm and ≤4 cm','IB3 Invasive carcinoma >4 cm','IIA1 Invasive carcinoma ≤4 cm','IIA2 Invasive carcinoma >4 cm']
for name in ('figo19cor.pdf','figo25.pdf'):
 must(pdf(name),fixed)
must(pdf('figo19orig-pdf.pdf'),['Measured stromal invasion <3 mm in depth','Measured stromal invasion ≥3 mm and <5 mm','<2 cm in greatest dimension','≥2 cm and <4 cm in greatest dimension','≥4 cm in greatest dimension'])
must(pdf('nhc-cn.pdf',14),['ⅠA1 所测量间质浸润深度＜3.0mm','ⅠA2 所测量间质浸润深度≥3.0mm 而≤5.0mm','ⅠB2 最大径线>2.0cm 而≤4.0cm','ⅠB3 最大径线>4.0cm','ⅡA1 最大径线≤4 cm'])
must(pdf('nhc-cn.pdf',15),['ⅠB1、IIB2、ⅡA1 期'])
must(pdf('nhc-cn.pdf',20),['ⅠA2～ⅠB1 期伴 LVSI 及ⅠB2 期'])

s=(raw/'radiation25.html').read_text()
# This publisher returns the appendix openly in the initial HTML's JSON strings.
s=html.unescape(re.sub(r'\\u([0-9a-fA-F]{4})', lambda m:chr(int(m[1],16)),s)).replace(r'\n','\n').replace(r'\"','"')
start=s.index('<app id="ap1">')
end=s.index('</app>',start)
appendix = dict(re.findall(r'<p id="[^"]+-(\d{5})">(.*?)</p>',s[start:end]))
for i,key in {'00082':'深度<3 mm','00083':'深度≥3 mm且<5 mm','00084':'浸润深度≥5 mm','00085':'最大径<2 cm','00086':'最大径≥2 cm且<4 cm','00087':'最大径≥4 cm','00090':'最大径<4 cm','00091':'最大径≥4 cm'}.items():
 assert key in appendix[i],(i,appendix)
assert 'FIGO）分期ⅠB3、ⅡA2~ⅣA期' in s

fourc=(raw/'fourc.html').read_text()
for marker in ('1,308 cases of IB2','47 hospitals in mainland China','840 and 468','1133 patients were included'):
 assert marker in fourc, marker

def ia(depth,old):
 d=Decimal(depth)
 if old: return 'IA1' if d<3 else ('IA2' if d<5 else 'IB')
 return 'IA1' if d<=3 else ('IA2' if d<=5 else 'IB')
def ib(diameter,old):
 d=Decimal(diameter)
 if old: return 'IB1' if d<20 else ('IB2' if d<40 else 'IB3')
 return 'IB1' if d<=20 else ('IB2' if d<=40 else 'IB3')
def iia(diameter,old):
 d=Decimal(diameter)
 if old: return 'IIA1' if d<40 else 'IIA2'
 return 'IIA1' if d<=40 else 'IIA2'
radiation_boundary=[
 {'geometry':'microscopy, depth 3 mm','rad_2025':ia('3',True),'figo_corrigendum_and_2025':ia('3',False),'NHC_CN_2022':'IA2','NHC_EN_2022':'IA1'},
 {'geometry':'microscopy, depth 5 mm, diameter <20 mm','rad_2025':ib('19',True),'figo_corrigendum_and_2025':ia('5',False),'NHC_CN_2022':'IA2','NHC_EN_2022':'IA2'},
 {'geometry':'cervix confined, depth >5 mm, diameter 20 mm','rad_2025':ib('20',True),'figo_corrigendum_and_2025':ib('20',False),'NHC_CN_2022':'IB1','NHC_EN_2022':'IB1'},
 {'geometry':'cervix confined, depth >5 mm, diameter 40 mm','rad_2025':ib('40',True),'figo_corrigendum_and_2025':ib('40',False),'NHC_CN_2022':'IB2','NHC_EN_2022':'IB2'},
 {'geometry':'upper two-thirds of vagina without parametrial involvement, diameter 40 mm','rad_2025':iia('40',True),'figo_corrigendum_and_2025':iia('40',False),'NHC_CN_2022':'IIA1','NHC_EN_2022':'IIA1'},
]

# Dual-reading transcription of scanned source: PDF pp.3–5; visual and OCR corroborated.
n=[195,167,65]
printed_rates=[97.9,93.4,81.5]
printed_fractions=[(191,195),(53,65),(154,167)]
risk_at_months={'0':[195,167,65],'30':[193,164,60],'60':[191,156,53],'90':[191,154,53],'120':[191,154,53]}
stages=['IB1','IB2','IB3']
assert sum(n)==427
printed_fraction_pct=[100*x/y for x,y in printed_fractions]
assert [round(x,1)==reported for x,reported in zip(printed_fraction_pct,printed_rates)]==[True,False,False]
assert [den==pop for (_,den),pop in zip(printed_fractions,n)]==[True,False,False]
assert [round(100*x/y,1) for x,y in zip(risk_at_months['60'],n)]==printed_rates

def rounded_range(v): return v-.005,v+.005
def overlaps(a,b): return max(a[0],b[0]) < min(a[1],b[1])
def beta_matches(beta,hr): return overlaps(tuple(map(math.exp,rounded_range(beta))),rounded_range(hr))
published_cox={'IB2':{'B':2.29,'SE':.58,'Wald':15.72,'HR':3.90,'P':'.017'},
               'IB3':{'B':1.36,'SE':.57,'Wald':5.67,'HR':9.87,'P':'<.001'},
               'IB3_vs_IB2':{'B':.93,'SE':.40,'Wald':5.38,'HR':2.53,'P':'.02'},
               'adenocarcinoma':{'B':1.39,'SE':.46,'Wald':9.02,'HR':4.02,'P':'.003'},
               'adenosquamous':{'B':2.14,'SE':.47,'Wald':31.87,'HR':8.51,'P':'<.001'}}
def wald_p(c): return math.erfc(math.sqrt(c/2))
def compare(block_from, outcome_from):
 x,y=published_cox[block_from],published_cox[outcome_from]
 p=wald_p(x['Wald'])
 return {'from':block_from,'outcome':outcome_from,'exp_reported_B':math.exp(x['B']),
  'expB_and_HR_2dp_ranges_overlap':beta_matches(x['B'],y['HR']),'wald_df1_P':p,'published_P':y['P']}
raw_rows=[compare(k,k) for k in published_cox]
swapped=[compare('IB3','IB2'),compare('IB2','IB3')]
assert all(not r['expB_and_HR_2dp_ranges_overlap'] for r in raw_rows[:2])
assert all(r['expB_and_HR_2dp_ranges_overlap'] for r in swapped+raw_rows[2:])
assert round(swapped[0]['wald_df1_P'],3)==.017 and swapped[1]['wald_df1_P']<.001
assert round(raw_rows[0]['wald_df1_P'],3)!=.017 and raw_rows[1]['wald_df1_P']>.001
# Table 1 cell order follows the source, group columns IB1/IB2/IB3.
table1_blocks={
 'age':([[63,78,52,5],[56,58,43,7],[17,31,15,2]],
        [[31.8,39.4,26.3,2.5],[34.1,35.4,26.2,4.3],[26.2,47.7,23.1,3.1]],[136,167,124]),
 'histological_type':([[183,12,3],[128,24,13],[41,12,11]],
        [[92.4,6.1,1.5],[76.6,14.5,7.9],[64.1,18.8,17.2]],[352,48,27]),
 'histological_grade':([[17,139,14,16],[5,124,37,7],[6,35,25,2]],
        [[9.1,74.7,7.5,8.6],[2.9,71.7,21.4,4.0],[8.8,51.5,36.8,2.9]],[326,76,25]),
 'deep_stromal_invasion':([[46,149],[100,67],[39,26]],None,[185,242]),
 'LVSI':([[55,140],[66,101],[29,36]],None,[150,277]),
 'POCT':([[26,169],[71,96],[31,34]],None,None),
 'PORT':([[38,157],[82,85],[37,28]],None,None),
}
tab1={}
from decimal import ROUND_HALF_UP
def pct1(x,y): return float((Decimal(100*x)/y).quantize(Decimal('0.1'),rounding=ROUND_HALF_UP))
for label,(groups,printed_pct,table2_cat_totals) in table1_blocks.items():
 col_n=[sum(row) for row in groups]
 assert sum(col_n)==427
 cat=[sum(col) for col in zip(*groups)]
 mapped=cat[:]
 if label=='age': mapped=[cat[0],cat[1],cat[2]+cat[3]]
 if label=='histological_grade': mapped=[cat[0]+cat[1],cat[2],cat[3]]
 if table2_cat_totals is not None: assert mapped==table2_cat_totals
 non_matching_pct=[]
 if printed_pct:
  for j,nums in enumerate(groups):
   for i,value in enumerate(nums):
    got=pct1(value,col_n[j])
    if got!=printed_pct[j][i]:
     non_matching_pct.append({'stage':stages[j],'cell_1_based':i+1,'count':value,'block_pct_recomputed':got,'printed_pct':printed_pct[j][i],'header_pct_recomputed':pct1(value,n[j])})
 tab1[label]={'counts_transcribed_in_3_stage_lists':groups,'sums_across_stages_by_source_category':cat,'stage_N_recomputed':col_n,
  'transcribed_percentages_from_table1':printed_pct,'percentage_cells_mismatch_to_local_N':non_matching_pct,
  'table2_category_marginals_if_present':table2_cat_totals,'same_427_person_min_stage_reassignments_vs_header':sum(abs(x-y) for x,y in zip(col_n,n))//2}
assert tab1['age']['stage_N_recomputed']==[198,164,65]
assert tab1['histological_type']['stage_N_recomputed']==[198,165,64]
assert tab1['histological_grade']['stage_N_recomputed']==[186,173,68]
assert all(tab1[x]['stage_N_recomputed']==n for x in ('deep_stromal_invasion','LVSI','POCT','PORT'))
assert len(tab1['histological_type']['percentage_cells_mismatch_to_local_N'])==1,tab1['histological_type']
assert not tab1['age']['percentage_cells_mismatch_to_local_N'] and not tab1['histological_grade']['percentage_cells_mismatch_to_local_N']
pairs={}
for i,k in enumerate(tab1):
 for j,l in enumerate(tab1):
  if i<j:
   pairs[k+'__'+l]=sum(abs(x-y) for x,y in zip(tab1[k]['stage_N_recomputed'],tab1[l]['stage_N_recomputed']))//2
assert max(pairs.values())==12
outside=[{'label':'FIGO stage','estimate':1.26,'ci':[.10,.66]},{'label':'Deep stromal invasion','estimate':.51,'ci':[1.02,3.55]}]
assert all(not r['ci'][0]<=r['estimate']<=r['ci'][1] for r in outside)
result={'source_files':source_hashes,'checked_caca':caca,
 'AJCC_v9_code_by_cervix_confined_diameter':[['<=2 cm','T1b1'],['>2 cm and <=4 cm','T1b2'],['>4 cm','T1b3']],
 'FIGO_boundary_cases':radiation_boundary,
 'NHC_CN_EN_labels':{'IA1_CN_table2':'<3 mm','IA1_EN_table2':'<=3 mm','IA2_CN_table2':'>=3 and <=5 mm','IA2_EN_table2':'>3 and <=5 mm',
                    'CN_p15_invasive_carcinoma':'IIB2','EN_6.1.2_1':'IB2','CN_p20_larger_class':'IB2','EN_6.2_larger_class':'IB1 >2 cm'},
 'independent_examples':{'capital_FIGO_stages':stages,'capital_IB_baseline':n,'capital_reference_range_with_blank_label':167,'capital_reference_range_with_moved_label':65,
                         'capital_sum':sum(n),'capital_sum_in_two_intervals':sum(n[1:]),'capital_percent_in_two_intervals':100*sum(n[1:])/sum(n),
                         'FOUR_C_IB2_selected_pre_matching':1308,'FOUR_C_IB2_selected_post_matching':1133,'FOUR_C_database_size':63926,'FOUR_C_hospitals':47},
 'capital_survival':{'PP1028_1030_5year_pct':printed_rates,'p1028_printed_pairs':printed_fractions,'p1028_pairs_arithmetic_pct':printed_fraction_pct,
       'fig2_risk_table_by_month':risk_at_months,'fig2_60mo_risk_divided_by_baseline_pct_arithmetic_only':[100*x/y for x,y in zip(risk_at_months['60'],n)],
       'table1_baseline_vs_covariate_margins':tab1,'same_427_person_min_stage_reassignment_by_block_pair':pairs,'model_table3':published_cox,'as_printed_B_HR_and_Wald_P':raw_rows,'after_IB2_IB3_block_swap':swapped,'table2_OR_outside_CI':outside}}
print(json.dumps(result,ensure_ascii=False,indent=2))
