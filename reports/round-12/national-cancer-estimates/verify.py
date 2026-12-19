#!/usr/bin/env python3
"""Read original publications and audit scope, count partitions and rankings."""
import argparse, hashlib, json, re, subprocess
from collections import Counter
from decimal import Decimal as D
from pathlib import Path
from urllib.request import Request,urlopen
from lxml import etree,html
from parse_nuxt import hydrate

PMC='https://pmc-oa-opendata.s3.amazonaws.com/PMC11256708.1/'
CAST='https://castjournals.cast.org.cn/joweb/zgzllc/CN/'
GCO='https://gco.iarc.who.int/media/globocan/factsheets/populations/'
SOURCES={
'ncc22-yiigle.html':('https://rs.yiigle.com/cmaid/1495403','b7dd374b110b1823b2647caf1a3b754e441defed74c38b6b765868afdb5ff73f'),
'ncc24-yiigle.html':('https://rs.yiigle.com/cmaid/1671111','44640cc5ba59d1c96214379140c309604431e5b0bb27812c829792eaf682966d'),
'us-comparison-yiigle.html':('https://rs.yiigle.com/cmaid/1502482','efb1266bf09b72000db90a5eca1ac0f338e4877198c0a280ea999b7a2e06f4d4'),
'PMC11256708.1.xml':(PMC+'PMC11256708.1.xml','d47efb409b79bf2143ad391d68bb5a1b1be12805f73ee2c8bb28ce87de5344a5'),
'PMC11256708.1.pdf':(PMC+'PMC11256708.1.pdf','35a2eb655d19192e3f1a79f1c1c93a4c24f0c1e3db4e65cb26ec3fbac0b4b0c9'),
'gco-current-china.pdf':(GCO+'160-china-fact-sheet.pdf','36ce210645092c1f6d6e2329344bf262eac80bc30046057d79e4b6d0692daaef'),
'gco22-who-world-arch.pdf':('https://www.chonlatit.com/data/bseRaj/globocan_2022_world.pdf','9c5b8623a83263213ec670fe7a6e7cbd2bfa1b5f340c99924dfe165679e308d8'),
'cjco-cast.html':(CAST+'1330280356604916613','a488860688ee00e5658a03e0c274a69b1a025e7d2f2ac08e29f267276b5e4622'),
'cjco-cast.pdf':(CAST+'PDF/1330280356604916613','4d81324815f544f408a8b7f24cc66f8a4a7e8b142c12cf40a7338a66ba0eaa9d'),
'wjo2025.xml':('https://pmc-oa-opendata.s3.amazonaws.com/PMC12198859.1/PMC12198859.1.xml','f3a7f7909350cd1687595ce0c275d9f7d564c9b1582feb365cde7df806b877c7'),
'ppt094.pdf':('https://www.nhsa.gov.cn/attach/Ypsn2024/YPSW202400094/YPSW202400094%28ppt%29.pdf','c9fdd97dbd278c61ee5a727f0d6e8d60d6d82d5197d2c5c1210015504d4b0cf6'),
}
SKIP={'-','–','—',''}
SEX_ONLY={'女性乳腺癌','子宫颈癌','子宫体癌','卵巢癌','前列腺癌','睾丸癌'}
SPAN=D('0.005')
def flat(x):
 return ' '.join(x.split())
def text(x):
 return flat(' '.join(x.itertext()))
def readxml(p):
 return etree.fromstring(hydrate(p)['xmlData'].encode(),parser=etree.XMLParser(resolve_entities=False,no_network=True))
def pdf(p,mode='-layout'):
 return subprocess.check_output(['pdftotext',mode,str(p),'-'],text=True)
def row_values(t):
 return [[flat(''.join(c.itertext())) for c in r.xpath('./th|./td')] for r in t.xpath('.//tr')]
def cn_tables(root):
 return {int(x.get('id')[1:]):{r[0]:r for r in row_values(x.xpath('.//table')[0])[2:]}
         for x in root.xpath('//table-wrap') if x.get('id') in [f'T{x}' for x in range(2,8)]}
def bounds(c,r):
 c,r=D(c),D(r)
 return (c-SPAN)*10**9/(r+SPAN),(c+SPAN)*10**9/(r-SPAN)
def divisions(t,offsets):
 data={}
 for j,name in [(2,'incidence'),(5,'mortality')]:
  checks=[]
  for site,national in t[j].items():
   for key,k in zip(['all','men','women'],offsets):
    tup=[national[k],t[j+1][site][k],t[j+2][site][k]]
    if any(v in SKIP for v in tup):continue
    d=D(tup[0])-D(tup[1])-D(tup[2])
    if abs(d)>3*SPAN:
     checks.append({'site':site,'sex':key,'numbers_count_unit_10000':tup,
      'published_gap_people':int(d*10000),'min_absolute_gap_with_display_precision_people':int((abs(d)-3*SPAN)*10000)})
    data.setdefault('tested',Counter())[name]+=1
  data[name]=checks
 return data
def percent(a,b):
 return D(a)*100/D(b)
def case_rank(t,offset):
 rows=[(k,int(D(r[offset])*10000)) for k,r in t.items() if k not in ['全部恶性肿瘤','其他恶性肿瘤'] and r[offset] not in SKIP]
 return sorted(rows,key=lambda x:-x[1])
def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('raw',type=Path);ap.add_argument('--fetch',action='store_true')
 args=ap.parse_args();d=args.raw
 if args.fetch:d.mkdir(parents=True,exist_ok=True)
 src={}
 for f,(u,h) in SOURCES.items():
  p=d/f
  if args.fetch and not p.exists():
   with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0','Referer':u}),timeout=40) as q:p.write_bytes(q.read())
  got=hashlib.sha256(p.read_bytes()).hexdigest()
  if got!=h:raise ValueError(f'{f}: version differs ({got} vs {h})')
  src[f]={'url':u,'sha256':h}
 a22,a24,compare=[readxml(d/x) for x in ['ncc22-yiigle.html','ncc24-yiigle.html','us-comparison-yiigle.html']]
 t22,t24=map(cn_tables,(a22,a24))
 p22,p24=divisions(t22,[1,5,9]),divisions(t24,[2,8,14])
 assert p22['incidence']==[] and len(p22['mortality'])==1 and p22['mortality'][0]['published_gap_people']==200
 assert p24['incidence']==[] and p24['mortality']==[]
 pop={}
 for i,t in t24.items():
  for sex,j in [('all',2),('men',8),('women',14)]:
   entries=[bounds(row[j],row[j+1]) for k,row in t.items()
        if all(z not in SKIP and D(z)>SPAN for z in row[j:j+2])
        and (sex!='all' or k not in SEX_ONLY)]
   a,b=max(x[0] for x in entries),min(x[1] for x in entries)
   assert a<=b
   pop[f'{i}_{sex}']={'checked_pairs':len(entries),'population_interval':[int(a),int(b)]}
 china=pdf(d/'gco-current-china.pdf')
 assert 'GLOBOCAN 2022' in china and '2 574 176' in china and '4 824 703' in china
 n22_exact=2574176; geographic_count_max=1400600+1173400+2*50
 assert n22_exact-geographic_count_max==76
 jncc=etree.parse(d/'PMC11256708.1.xml',parser=etree.XMLParser(resolve_entities=False,no_network=True))
 ejt=row_values(jncc.xpath('//table-wrap')[0])
 g=next(x for x in ejt if x and x[0]=='Stomach');b=next(x for x in ejt if x and x[0]=='Female breast')
 assert (g[2],b[2])==('35.87','35.72')
 page2=pdf(d/'PMC11256708.1.pdf').split('\f')[1]
 assert 'Stomach' in page2 and '35.87' in page2 and 'Female breast' in page2 and '35.72' in page2
 roots22=[text(x) for x in a22.xpath('//abstract|//trans-abstract')]
 assert any('女性乳腺癌35.72万' in x for x in roots22)
 assert any('female breast cancer 357 200' in x for x in roots22)
  # Locate precise estimates from the original 2022 IARC China fact sheet.
 exact={}
 for k,match in [('lung','Lung'),('colorectum','Colorectum'),('stomach','Stomach'),('breast','Breast'),('prostate','Prostate')]:
  patterns=rf'^\s*{match}\s{{2,}}([0-9 ]+?)\s{{2,}}([1-9][0-9]?)\s{{2,}}'
  mh=re.search(patterns,china,re.M); assert mh, match
  exact[k]={'cases':int(mh[1].replace(' ','')),'rank':int(mh[2])}
 assert [exact[x]['rank'] for x in ['lung','colorectum','stomach','breast','prostate']]==[1,2,5,6,9]
 rr=case_rank(t22[2],1)
 assert rr[4:6]==[('胃癌',358700),('女性乳腺癌',357200)]
 best=rr[:5]; alternate=rr[:4]+rr[5:6]
 ranks={'ncc22_table2_rank_under_published_case_counts':rr,'top5_published_table_counts':best,
  'top5_percent_using_stomach':str(percent(sum(x[1] for x in best),4824700)),
  'top5_percent_using_female_breast':str(percent(sum(x[1] for x in alternate),4824700)),
  'count_difference_min_range_rounded':[1400,1600],'IARC_2022_v1_1_exact_values':exact,'same_project_JNCC_table1_rows':{'stomach':g,'female_breast':b}}
 abr=[text(x) for x in compare.xpath('//abstract|//trans-abstract')]
 assert any('肺癌（9.5%）是美国发病前3位' in x for x in abr)
 assert any('top three malignant tumors in China were breast cancer (11.5%), prostate cancer (9.7%) and lung cancer (9.5%)' in x for x in abr)
 body=text(compare.find('body'))
 assert '2022年美国恶性肿瘤新发病例预计为238.0万' in body
 assert '女性乳腺癌（11.5%）、前列腺癌（9.7%）、肺癌（9.5%）' in body
 cap=text(compare.xpath('//fig[@id="F1"]/caption')[0])
 assert '4 824 703' in cap and '2 380 189' in cap
 audit_comp={'article_figure1_incidence_group_denominators':[4824703,2380189],
  'published_percentages_US_in_order':[11.5,9.7,9.5],
  'recomputed_percentages_China_same_sites':[str(percent(exact[v]['cases'],4824703)) for v in ['breast','prostate','lung']],
  'figure1_caption':cap}
 h=html.fromstring((d/'cjco-cast.html').read_bytes())
 hc=text(h);dp=flat(pdf(d/'cjco-cast.pdf','-raw'));first24=dp.split('20 世纪 70 年代中期和 2022 年')[0]
 assert '1 738.02万' in hc and '966.73万' in hc and '1 738.02 万例' in first24 and '966.73 万例' in first24
 assert '55.9%～205.0%' in hc and '260.8' in dp and 'Bray F, Laversanne M, Sung H' in hc
 t=next(z for z in h.xpath('//table') if '1973～1975年' in text(z) and '260.8' in text(z))
 rows=row_values(t)
 lung=next(r for r in rows if r and r[0]=='肺癌')
 assert lung==['肺癌','7.4','26.7','260.8']
 rr0,rr1=map(D,lung[1:3]); b0=(rr1-D('.05'))/(rr0+D('.05'))*100-100;b1=(rr1+D('.05'))/(rr0-D('.05'))*100-100
 assert b0>205
 ref=pdf(d/'gco22-who-world-arch.pdf')
 assert 'GLOBOCAN 2022' in ref and '19 976 499' in ref and '18 741 966' in ref
 global_compare={'article_total_reported':17380200,'article_deaths_reported':9667300,
  'cited_Bray_2024_text_incidence_in_millions':{'incl_NMSC':19.96,'excl_NMSC':18.73},
  'IARC_2022_v1_1_world_factsheet':{'incidence_including_NMSC':19976499,'incidence_excluding_NMSC':18741966,
     'deaths_including_NMSC':9743832,'deaths_excluding_NMSC':9674416},
  'reported_minus_IARC_v1_1_excluding_NMSC':17380200-18741966,
  'printed_abstract_upper_pct':205.0,'lung_table_row':lung,'lung_rounding_interval_pct':[str(b0),str(b1)]}
 doc=pdf(d/'ppt094.pdf').split('\f')[2]
 assert '结直肠癌在全部恶性肿瘤中排名第五' in doc and '51.71万' in doc and '20.10/10万' in doc
 wjo=etree.parse(d/'wjo2025.xml',parser=etree.XMLParser(resolve_entities=False,no_network=True)).getroot()
 wjo_p=next(text(x) for x in wjo.xpath('//body//p') if '46.61%' in text(x) and '35.87%' in text(x))
 wjo_rows={x[0]:x for x in row_values(wjo.xpath('//table-wrap')[0]) if len(x)==8}
 unit_switch={}
 for k,label in [('Thyroid','thyroid cancer'),('Liver','liver cancer'),('Stomach','stomach cancer'),('Female breast','female breast cancer'),
  ('Esophagus','esophageal cancer'),('Cervix','cervical cancer'),('Prostate','prostate cancer'),('Pancreas','pancreatic cancer')]:
  if k not in wjo_rows:
   k=next(x for x in wjo_rows if x.lower().startswith(k.lower()))
  m=re.search(re.escape(label)+r'\s*\(([0-9.]+)%',wjo_p,re.I);assert m,label
  key=wjo_rows[k]
  assert m[1]==key[3] and m[1]!=key[4],(m[1],key)
  unit_switch[k]={'narrative_percent_as_printed':m[1],'table_cases_10000':key[3],'table_percent':key[4]}
 t24inc,t24mort=t24[2],t24[5]
 cl24=[r for r in row_values(a24.xpath('//table-wrap[@id="T1"]//table')[0]) if '全部恶性肿瘤' in r]
 cl22=[r for r in row_values(a22.xpath('//table-wrap[@id="T1"]//table')[0]) if '全部恶性肿瘤' in r]
 assert 'D32' in cl24[0][1] and 'D45' in cl24[0][1] and 'D32' not in cl22[0][1]
 print(json.dumps({'sources':src,
  'domestic_NCC_partition':{'2022':p22,'2024_positive_control':p24,
    '2022_national_deaths_IARC':n22_exact,'2022_max_urban_rural_sum_with_display_precision':geographic_count_max,
    '2022_min_gap_to_IARC':n22_exact-geographic_count_max,'2024_crude_rates_common_population_by_table':pop},
  'national_incidence_ranking':ranks,'supporting_WJCO_2025_Case_counts_unit_switched_to_percents':unit_switch,'US_China_bilingual_abstract':audit_comp,'CJCO_50_year':global_compare,
  'NHSA_public_applicant_document':{'page':3,'applicant_CRC_rank':5,'NCC_CRC_rank':2,'published_cases_10000':51.71,
    'published_segi_standardized_rate_per_100000':20.1},
  'version_scope':{'2022_codes':cl22[0][1],'2024_codes':cl24[0][1],
    '2024_new_sites_containing_new_D_codes':{'brain_and_CNS_count_10000':t24inc['脑肿瘤'][2],
     'leukemia_count_10000':t24inc['白血病'][2], 'brain_and_CNS_deaths_10000':t24mort['脑肿瘤'][2],
     'leukemia_deaths_10000':t24mort['白血病'][2]}}},
 ensure_ascii=False,indent=2))
if __name__=='__main__':main()
