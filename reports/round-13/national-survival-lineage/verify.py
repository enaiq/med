#!/usr/bin/env python3
"""Compare published survival estimates within their weighting scheme and cohort."""
import argparse,csv,hashlib,json,re,subprocess
from decimal import Decimal as D
from pathlib import Path
from urllib.request import urlopen,Request
from lxml import etree,html
from openpyxl import load_workbook
import numpy as np
from scipy.stats import t

S3='https://pmc-oa-opendata.s3.amazonaws.com/'
SOURCES={
 'lancet18-griffith.pdf':('https://research-repository.griffith.edu.au/server/api/core/bitstreams/8da359ab-c726-489c-9bcc-f8fa703fad7b/content','48b7d3c72294b6f96b32d1634d6d7f59ea5cbdcd09fdeff5cfb522be45088b84'),
 'PMC11401485.1.pdf':(S3+'PMC11401485.1/PMC11401485.1.pdf','16db347f15c93614714d24bbdb9cf0ea92a748783ff4ca10139f3c9726da12cb'),
 'PMC11401485.1.xml':(S3+'PMC11401485.1/PMC11401485.1.xml','5d91f0070c91ed2eb28ae28517108699b537236ae0352161fb1eb1a92b279d01'),
 'PMC11401485-mmc1.pdf':(S3+'PMC11401485.1/mmc1.pdf','daac3b388512709cb084004e319f9649984417d6282ba238d948b69d03d4addf'),
 'PMC13285705.1.pdf':(S3+'PMC13285705.1/PMC13285705.1.pdf','495495feabef56a3d5d6600f0e40bf4b4a85e7a6d385b0a87f59600e38424032'),
 'PMC13285705.1.xml':(S3+'PMC13285705.1/PMC13285705.1.xml','c52cf00dc81912142a40ddc70d80d6226b3786f5f081a16987c4fcccdf6795ea'),
 'mmc1.xlsx':(S3+'PMC13285705.1/mmc1.xlsx','2998c8324b8442e50a404b87fef7fd4c5f32f1eaa7f607fff34f8e49b9635199'),
 'people-thyroid.html':('https://paper.people.com.cn/jksb/html/2024-07/02/content_26067401.htm','54cd90a880bd315273c93eea6b5ef32d5ab445bfd901e7f7d487c84cbbfd7678'),
 'people-thyroid.pdf':('https://paper.people.com.cn/jksb/images/2024-07/02/15/jksb2024070215.pdf','ee3811e4dcd1a77afd8599eb3ef5a65cafc54700d98c31c2da62dc8558a22f4d'),
 'gov19-cdc.pdf':('https://www.chinacdc.cn/jkyj/fsws/fgbz/fg/gfxwj/202410/P020241018525403132998.pdf','a6ff39335b691368888fb5c172ce4f8a98639894475ad5ea4ad554a359e40cb8'),
 'gr4.jpg':(S3+'PMC11401485.1/gr4.jpg','9cb13b9293959e2ffe917eee6738672812b844c08ca1b9499f47ad51646e82df'),
}
BASE=(7,12,23,29,29)
CHANGED={'Nasopharynx','Bone','Melanoma of skin','Cervix','Testis','Brain','Thyroid'}
ALIASES={'oral cavity and pharynx':'Oral/Pharynx','lip, oral cavity & pharynx':'Oral/Pharynx',
 'oesophagus':'Esophagus','leukaemia':'Leukemia','colon–rectum':'Colon-rectum','all sites':'All','all cancers':'All'}
def z(s):return ' '.join(s.split())
def txt(p):return subprocess.check_output(['pdftotext','-layout',str(p),'-'],text=True)
def xml(p):return etree.parse(p,etree.XMLParser(no_network=True,resolve_entities=False))
def cells(t):return [[z(''.join(c.itertext())) for c in r.xpath('./th|./td')] for r in t.xpath('.//tr')]
def numbers(s):return tuple(D(x) for x in re.findall(r'-?\d+(?:\.\d+)?',s.replace('−','-').replace('–','-').replace('·','.')))
def name(s,m=None):
 k=ALIASES.get(s.strip().lower(),s.strip())
 return m.get(k.lower(),k) if m is not None else k
def old_rows(pdf):
 p=next(x for x in pdf.split('\f') if 'Table 3: Trends in age-standardised' in x)
 q=r'([-–−]?\d+(?:[·.]\d+)?)%\s*\(\s*([-–−]?\d+(?:[·.]\d+)?)\s+to\s+([-–−]?\d+(?:[·.]\d+)?)\s*\)'
 rows={}
 for l in p.splitlines():
  matches=list(re.finditer(q,l))
  if len(matches)!=5:continue
  initial=l[:matches[0].start()].strip()
  prefix=re.match(r'(.+?)\s{2,}([0-9][0-9 ]*)$',initial)
  assert prefix, l
  rows[name(prefix[1])]=[numbers(m[0]) for m in matches]
 return rows
def supplement5(txt0):
 out={}
 q=r'([-−]?\d+\.\d+)\s*\(\s*([-−]?\d+\.\d+)\s*,\s*([-−]?\d+\.\d+)\s*\)'
 for l in txt0[txt0.index('Supplementary Table 5.'):].splitlines():
  matches=list(re.finditer(q,l))
  if len(matches)!=7:continue
  k=name(l[:matches[0].start()].strip())
  out[k]=([numbers(m[0]) for m in matches],z(l[matches[-1].end():]).replace('< ','<'))
 return out
def fit_weighted(rows):
 v=np.array(rows,dtype=float)
 y=v[:,0];w=(v[:,2]-v[:,1])**-2
 x=np.column_stack([np.ones(len(y)),np.arange(len(y))])
 c=np.linalg.inv((x.T*w)@x)
 parm=c@((x.T*w)@y)
 nu=len(y)-2
 scale=np.sum(w*(y-x@parm)**2)/nu
 se=np.sqrt(scale*c[1,1]); b=parm[1]
 crit=t.ppf(.975,nu);p=2*t.sf(abs(b/se),nu)
 return list(map(float,[b,b-se*crit,b+se*crit,p]))
def plife(mx):
 l=[];L=[];n=1.0
 for i,m in enumerate(mx):
  a=.1 if i==0 else .5;q=m/(1+(1-a)*m)
  l.append(n);L.append(n*(1-(1-a)*q));n*=1-q
 return [sum(L[i:])/l[i] for i in range(len(l))]
def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('raw',type=Path);ap.add_argument('--fetch',action='store_true')
 args=ap.parse_args();d=args.raw
 if args.fetch:d.mkdir(parents=True,exist_ok=True)
 provenance={}
 for f,(u,h) in SOURCES.items():
  p=d/f
  if args.fetch and not p.exists():
   with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0','Referer':u}),timeout=35) as resp:p.write_bytes(resp.read())
  got=hashlib.sha256(p.read_bytes()).hexdigest()
  assert got==h,(f,got,h)
  provenance[f]={'url':u,'sha256':h}
 t18=txt(d/'lancet18-griffith.pdf');t24=txt(d/'PMC11401485.1.pdf');S=txt(d/'PMC11401485-mmc1.pdf')
 assert '10.1016/S2214-109X(18)30127-X' in t18
 assert '34,845 non-ﬁrst primary records' in t24 or '34,845 non-first primary records' in t24
 j=xml(d/'PMC11401485.1.xml')
 tables={n.findtext('label'):{name(r[0]):r[1:] for r in cells(n) if len(r) in (4,7)}
         for n in j.xpath('//table-wrap')}
 total=tables['Table 2']; fixed=tables['Table 3']
 pub_old=old_rows(t18);new=supplement5(S)
 assert len(pub_old)==len(new)==27 and set(pub_old)==set(new)==set(total).intersection(pub_old)
 reweight={}
 triplets=0
 for k in pub_old:
  delta=[str(new[k][0][i][0]-pub_old[k][i][0]) for i in range(4)]
  diffs=[a!=b for a,b in zip(pub_old[k][:4],new[k][0][:4])]
  triplets+=sum(diffs)
  if any(diffs):reweight[k]={'historical_original':[list(map(str,a)) for a in pub_old[k][:4]],'historical_reweighted':[list(map(str,a)) for a in new[k][0][:4]],'difference_percentage_points':delta}
 assert set(reweight)==CHANGED and triplets==28
 printed=Path(__file__).with_name('cjcr-table3.tsv')
 slate=[r for r in csv.DictReader(printed.open(),delimiter='\t')]
 assert len(slate)==27
 links=[]
 for r in slate:
  k=name(r['site']);a,b,c,p=(r[k0] for k0 in ['table3_2003_05','table3_2019_21','table3_slope_ci','table3_p'])
  assert numbers(a)==pub_old[k][0] and numbers(b)==numbers(total[k][0]) and numbers(c)==new[k][0][-1] and p==new[k][1]
  up=new[k][0]; result={'site':k,'CJCR_display_between_two_endpoints_pct_points':str(numbers(b)[0]-numbers(a)[0]),
    'same_17_registries_and_same_updated_weights_pct_points':str(up[5][0]-up[0][0]),
    'reported_fixed17_fit_per_period':c,'reported_fixed17_fit_p':p,'independent_six_period_WLS':[round(z,6) for z in fit_weighted(up[:6])]}
  links.append(result)
 assert sum(n[0][-1][0]>0 and numericp(n[1])<.05 for k,n in new.items() if k not in ['All','All others'])==19
 summary=re.search(r'^2008-2019\s+281\s+6,545,514\s+9,082\s+\(0.1\)\s+89,661\s+\(1.4\)\s+34,854\s+\(0.5\)\s+977\s+\(0.0\)\s+6,410,940',S,re.M)
 assert summary
 flow={'initial':6545514,'DCO':89661,'non_first_primary_main':34845,'non_first_primary_s4':34854,
       'errors':9082,'age_out_of_range_s4':977,'final':6410940}
 flow.update(result_using_three_main_text_counts=flow['initial']-flow['DCO']-flow['non_first_primary_main']-flow['errors'],
             result_using_four_supplement_counts=flow['initial']-flow['DCO']-flow['non_first_primary_s4']-flow['errors']-flow['age_out_of_range_s4'])
 assert flow['result_using_three_main_text_counts']-flow['final']==986 and flow['result_using_four_supplement_counts']==flow['final']
 s4_lines=[]
 rx=r'^\s*([0-9]{4}(?:-[0-9]{4})?)\s+(47)\s+([0-9,]+)\s+([0-9,]+)\s*\([^)]*\)\s+([0-9,]+)\s*\([^)]*\)\s+([0-9,]+)\s*\([^)]*\)\s+([0-9,]+)\s*\([^)]*\)\s+([0-9,]+)'
 for m in re.finditer(rx,S,re.M):
  q=[int(v.replace(',','')) for v in m.groups()[2:]]
  assert q[0]-sum(q[1:5])==q[-1]
  s4_lines.append((m[1],q))
 assert len(s4_lines)==5 and [sum(q[i] for _,q in s4_lines[1:]) for i in range(6)]==s4_lines[0][1]
 flow['47_registry_control_S4_col_vector_initial_errors_DCO_non_first_age_final']=s4_lines
 weight={}
 for m in re.finditer(r'^(.+?)\s{2,}(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+100\s*$',S,re.M):
  if name(m[1]) in new:weight[name(m[1])]=tuple(map(int,m.groups()[1:]))
 assert {k for k,v in weight.items() if v!=BASE}==CHANGED
 mapnames={k.lower():k for k in new}
 w=load_workbook(d/'mmc1.xlsx',read_only=True,data_only=True)
 reconst=[]
 for sex,k,*vs in list(w['Table S4'].values)[3:]:
  if k is None or sex is None:continue
  k=name(k,mapnames)
  g=['Total','Male','Female'].index(sex)
  row=total[k][g]
  if not all(isinstance(q,(int,float)) for q in vs) or row in ['–','-','—']:continue
  d0=numbers(row)[0]
  d1=sum(D(str(a))*b for a,b in zip(vs,weight[k]))/100
  d2=sum(D(str(a))*b for a,b in zip(vs,BASE))/100
  reconst.append({'site':k,'sex':sex,'2026_input_5_age_percentages':vs,'2024_published_ASRS':str(d0),
    '2024_weights_reconstructed':str(d1),'2018_weights_reconstructed':str(d2),'residual_percentage_points':str(d1-d0)})
 assert len(reconst)==73 and max(abs(D(v['residual_percentage_points'])) for v in reconst)<=D('0.1')
 mrows={q[0]:q for q in w['Table S2'].values if isinstance(q[0],int)}
 prows={q[0]:q for q in w['Table S1'].values if isinstance(q[0],int)}
 life={q[0]:q for q in w['Table S6'].values if isinstance(q[0],int)}
 assert set(mrows)==set(prows)==set(life)==set(range(100))
 assert all(life[i][4]==mrows[i][1] and abs(life[i][3]-prows[i][1])<1e-6 for i in life)
 qmax=max(abs(life[i][5]-(mrows[i][1]/(1+(1-life[i][2])*mrows[i][1]))) for i in life)
 assert qmax<1e-12
 life_expected={g:plife([mrows[i][j] for i in range(100)]) for g,j in [('Total',1),('Male',2),('Female',3)]}
 assert max(abs(life[i][-1]-life_expected['Total'][i]) for i in life)<1e-8
 mmr=xml(d/'PMC13285705.1.xml')
 compn=0; maxgap=0
 for rr in cells(mmr.xpath('//table-wrap')[0])[2:]:
  if len(rr)!=9:continue
  age=int(rr[2])
  for sex,i in [('Male',5),('Female',7)]:
   # Normalize the en-dash separating the two positive endpoints before parsing.
   prep=lambda x:numbers(x.replace('−',' ').replace('–',' '))
   a,b=prep(rr[i]),prep(rr[i+1])
   if len(a)!=3 or len(b)!=3:continue
   sums=[a[0]+b[0],a[1]+b[2],a[2]+b[1]]
   maxgap=max(maxgap,*[abs(float(k)-life_expected[sex][age]) for k in sums])
   compn+=1
 assert maxgap<=.10000001
 latest=txt(d/'PMC13285705.1.pdf')
 assert 'Table S1 Population by age (millions)' in latest
 assert 'per 100,000' in latest and 'for Chinese males and females' in latest
 pht=z(html.fromstring((d/'people-thyroid.html').read_bytes()).text_content())
 jks=z(txt(d/'people-thyroid.pdf'))
 assert '患者中，有92.9%的人能够至少存活五年' in pht.replace(' ','')
 assert '92.9' in jks
 goal=z(txt(d/'gov19-cdc.pdf'))
 assert '43.3%和 46.6%' in goal
 output={'sources':provenance,
 'CJCR_2025_Table3_original_URL':'https://pmc.ncbi.nlm.nih.gov/articles/PMC12780754/#T3',
 'CJCR_printed_reference_9_DOI':'10.1016/S2214-109X(18)30113-X',
 'verified_target_paper_DOI':'10.1016/S2214-109X(18)30127-X',
 'early_same_four_periods':{'identical_triplets':108-triplets,'changed_triplets':triplets,'changed_sites':reweight},
 'mixed_cohorts_27_row_audit':links,
 'population_flow':flow,'2024_population_forecast_comparators':{'281_registry':total['All'][0],'47_registry':fixed['All'][3],'17_registry':list(map(str,new['All'][0][5]))},
 '2026_age_rows_independent_standardization_check':reconst,
 '2026_life_table_labels':{'S1_age0_as_count':prows[0][1],'S2_age0_as_fraction':mrows[0][1],
 'S2_age0_scaled_per_100000':mrows[0][1]*100000,
 'S6_100_combined_rows_all_match':len(life),'S6_max_q_roundtrip_error':qmax,
 'sex_specific_overall_LE_at_age64_mathematical_control':{k:v[64] for k,v in life_expected.items()},
 'sex_specific_Table1_LE_YLL_triplets_checked':compn,'max_roundtrip_residual_years':maxgap}}
 print(json.dumps(output,ensure_ascii=False,indent=2))
def numericp(s):
 return float(s.replace('<',''))
if __name__=='__main__':main()
