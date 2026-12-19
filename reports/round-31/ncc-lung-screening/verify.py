#!/usr/bin/env python3
"""Audit publicly reported counts and probabilities. --raw-dir re-parses native publications."""
from argparse import ArgumentParser
from decimal import Decimal as D
from hashlib import sha256
from math import exp
from pathlib import Path
from zipfile import ZipFile
import json,re
P=Path(__file__).resolve().parent
S=json.loads((P/'source-values.json').read_text())

def J(y):
 return str(y) if isinstance(y,D) else y

def allsum(rows): return sum(int(x) for x in rows)
def bounds(s):
 q=D(s)
 return q-D('0.5').scaleb(q.as_tuple().exponent),q+D('0.5').scaleb(q.as_tuple().exponent)

def possible(s,n,unit):
 # If the published value is interpreted literally as a percentage, unit=100.
 # The solution interval encloses the half-rounded ties; the result here is unchanged.
 lo,hi=bounds(s)
 a,b=lo*n/unit,hi*n/unit
 return [k for k in range(max(0,int(a)-1),min(n,int(b)+2)+1) if a<=k<=b]

def force_native(path):
 from lxml import etree
 def doc(s):
  with ZipFile(path/s) as z:t=etree.fromstring(z.read('word/document.xml'))
  NS={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
  tb=[[[''.join(c.xpath('.//*[local-name()="t"]/text()')) for c in r.xpath('w:tc',namespaces=NS)] for r in v.xpath('w:tr',namespaces=NS)] for v in t.xpath('//w:tbl',namespaces=NS)]
  pp=[''.join(v.xpath('.//*[local-name()="t"]/text()')) for v in t.xpath('/w:document/w:body/w:p',namespaces=NS)]
  return tb,pp
 def jt(s):return etree.parse(str(path/(s+'.xml')))
 def rr(k,id):
  return [[' '.join(''.join(c.itertext()).split()) for c in a.xpath('td|th')] for a in k.xpath('//table-wrap[@id=$name]//tr',name=id)]
 ec,ep=doc('economic-supp.docx'); ex,xp=doc('ext-supp.docx'); eg=S['guangzhou']; ys=S['yinzhou']
 assert [ec[0][2:],ec[1][2:]]==[eg['never_table_S1_threshold_prop_rates'],eg['ever_table_S2_threshold_prop_rates']]
 assert [ec[0][0],ec[1][0]]==eg['S1_S2_table_headers']
 assert [[int(x) for x in ec[2][i][1:]] for i in (1,2)]==[eg['table_S3_strata'],eg['table_S3_cancers']]
 assert any('11708' in a for a in ep)
 assert eg['S1_formula'] in ep
 assert ec[3]==eg['table_S4']
 es=jt('economic')
 txt=' '.join(' '.join(es.xpath('/article/body//text()')).split())
 assert all(c in txt for c in ['5966 nonsmokers and 2541 smokers','0.66','38,224'])
 for i,k in [(2,'table2_cost_qalys'),(3,'table3_cost_qalys')]:
  assert [a[:3] for a in rr(es,'Tab'+str(i))[1:]]==eg[k]
 xn=jt('external25')
 r=next(a for a in rr(xn,'tbl2') if a and a[0]=='No. of cases')
 assert [int(a) for a in r[1:6]]==ys['published_table2_case_counts']
 l=next(a for a in rr(xn,'tbl2') if a and 'Incidence (cases' in a[0])
 assert [float(a) for a in l[1:6]]==ys['published_table2_rates_per_100k']
 e=next(a for a in rr(xn,'tbl2') if a and a[0]=='Eligible')
 assert [int(re.match(r'[\d,]+',k)[0].replace(',','')) for k in e[1:6]]==ys['table2_screen_eligible']
 cs=next(v for tab in ex for v in tab if v and v[0]=='Cases' and '3217' in v)
 assert [int(x) for x in cs[1:4]]==ys['appendix_table_S2_counts']
 en=' '.join(' '.join(xn.xpath('/article/body//text()')).split())
 for text in ['6,662,270','3217 incident']:
  assert text in en,text
 assert 'could not be validated' in en
 assert any('≥ 20 pack-years' in v and '50–80 years' in v for v in xp)
 g=jt('guideline23')
 gg=' '.join(' '.join(g.xpath('/article/body//text()')).split())
 for k in ['0.698','0.673','0.728','0.752','20年','15年','长期职业','筛查']:
  assert k in gg,k
 w=etree.parse(str(path/'wang-ris.xml'))
 wabs=' '.join(w.xpath('//AbstractText//text()'))
 for k in ['425,626','128,952','369,650','107,678','286,327','78,469','841','421','503','127','0.698','0.673','0.728','0.752','0.47%','0.51%','Cox']:
  # Case/training counts rendered in abstracts sometimes suppress the thousands separator.
  assert k.replace(',','') in re.sub(r'\s','',wabs.replace(',','')),k
 sf=P/'sources.json'
 if sf.exists():
  for a in json.loads(sf.read_text())['files']:
   if a['binary_frozen']:
    assert sha256((path/a['file']).read_bytes()).hexdigest()==a['sha256'],a['file']

def interval_py(n,rate):
 lo,hi=D(str(rate))-D('.005'),D(str(rate))+D('.005')
 return [D(100000)*n/hi,D(100000)*n/lo]

def plus_intervals(a,b):return [a[0]+b[0],a[1]+b[1]]

def study():
 d=S['development']
 development={}
 for a in ['training','validation_A','validation_B']:
  x=d[a]
  development[a]={'population':sum(x[:2]),'printed_cases_3y':sum(x[2:]),'simple_case_fraction_never':D(x[2])/x[0],'simple_case_fraction_ever':D(x[3])/x[1]}
 development['domestic_validated_AUC_layout']={'never_A_B':[d['validation_A_AUC_never_ever'][0],d['validation_B_AUC_never_ever'][0]],'ever_A_B':[d['validation_A_AUC_never_ever'][1],d['validation_B_AUC_never_ever'][1]]}
 development['original_validation_A_EO_and_HL']={k:d[k] for k in d if 'table3_' in k}
 development['same_age_term_HR_and_beta_as_Guangzhou']=[[float(re.match(r'[0-9.]+',row[2])[0]),float(row[3])] for row in S['guangzhou']['table_S4'] if row[0]=='Age']
 assert development['same_age_term_HR_and_beta_as_Guangzhou']==d['official_table2_age_HR_beta_never_ever']
 development['combined_NLCS_total']=development['training']['population']+development['validation_A']['population']
 assert development['combined_NLCS_total']==1031906
 g=S['guangzhou']; gu={'main_total':sum(g['printed_body_strata']),'table_S3_total':sum(g['table_S3_strata']),'raw_total':g['raw_S1']}
 gu['population_differences']=[gu['raw_total']-gu['table_S3_total'],gu['table_S3_total']-gu['main_total'],gu['raw_total']-gu['main_total']]
 gu['strata']={}
 for i,k in enumerate(('never','ever')):
  rows=g[k+'_table_S'+str(i+1)+'_threshold_prop_rates']
  n=g['printed_body_strata'][i]; n_alt=g['table_S3_strata'][i]; v=[]
  for cut,f,*rates in rows:
   a=possible(f,n,1);b=possible(f,n,100);c=possible(f,n_alt,1);e=possible(f,n_alt,100)
   assert len(a)==1 and b==[]
   v.append({'threshold':cut,'printed':f,'selected':a[0],'as_pct':D(100)*a[0]/n,'literal_percent_numerator_candidates':b,'S3_alternative_proportion_candidates':c,'S3_alternative_literal_percent_candidates':e})
  assert [len(v),sum(bool(a['S3_alternative_proportion_candidates']) for a in v)]==([27,1] if i==0 else [32,0])
  gu['strata'][k]={'body_N':n,'S3_N':n_alt,'matching_proportions':len(v),'matching_literal_percent':0,'matching_S3_N_as_proportion':sum(bool(a['S3_alternative_proportion_candidates']) for a in v),'rows':v,'source_3y_threshold_cases_scope':'numbers selected, not confirmed cancers'}
 gu['threshold_age_scenarios']=4*sum(len(x['rows']) for x in gu['strata'].values())
 assert gu['threshold_age_scenarios']==236
 gu['conditional_probability_link_examples']=[]
 for p in [.002,.0047,.0051,.0055]:
  x=p/(1-p); v=1-exp(-x)
  gu['conditional_probability_link_examples'].append({'logistic_p':p,'cox_p_same_exp_offset':v,'difference_percentage_points':100*(v-p)})
 gu['economics']={}
 for name,rows in [('ever',g['table2_cost_qalys']),('never',g['table3_cost_qalys'])]:
  W=D(g['WTP_USD_per_QALY']); ref=[(x,D(c),D(q)) for x,c,q in rows]
  sel=next(x for x in ref if x[0] in ['NCC-smoker-45-0.55%','NCC-non-smoker-45-0.20%'])
  own={'chosen':sel[0],'comparisons':{}}
  for k,c,q in ref:
   dc,dq=sel[1]-c,sel[2]-q
   own['comparisons'][k]={'extra_cost_USD':dc,'extra_QALY':dq,'extra_net_money_at_38224_USD':W*dq-dc,'strict_dominance_vs_given':(dc<=0 and dq>=0 and (dc!=0 or dq!=0))}
  gu['economics'][name]=own
 assert gu['economics']['ever']['comparisons']['2023 Guidelines recommended strategy']['strict_dominance_vs_given']
 assert gu['economics']['never']['comparisons']['NCC-non-smoker-45-0.22%']['extra_net_money_at_38224_USD']==D('.45352')
 b=S['yinzhou']; ct=b['published_table2_case_counts']; r=b['published_table2_rates_per_100k']
 yr=D(b['person_years'])
 allcases=possible(str(r[0]),int(yr),100000)
 assert allcases==[3217] and b['body_all_cases']==sum(ct[3:])==allsum(b['appendix_table_S2_counts'][1:])
 from_round={
   'published_smoking_case_counts':plus_intervals(interval_py(ct[1],r[1]),interval_py(ct[2],r[2])),
   'supplement_S2_smoking_counts':plus_intervals(interval_py(b['appendix_table_S2_counts'][1],r[1]),interval_py(b['appendix_table_S2_counts'][2],r[2])),
   'published_sex_case_counts':plus_intervals(interval_py(ct[3],r[3]),interval_py(ct[4],r[4]))
 }
 assert from_round['published_smoking_case_counts'][0]>yr
 assert from_round['supplement_S2_smoking_counts'][0]<=yr<=from_round['supplement_S2_smoking_counts'][1]
 assert from_round['published_sex_case_counts'][0]<=yr<=from_round['published_sex_case_counts'][1]
 yin={'cases_uniquely_implied_by_body_rate_and_personyears':allcases,'all_cases_from_supplement':b['appendix_table_S2_counts'],
 'all_cases_implied_by_smoking_table2':sum(ct[1:3]),'all_cases_implied_by_sex_table2':sum(ct[3:]),
 'person_year_intervals_from_rounded_stratum_rates':from_round,
 'published_total_rates_per_100k_using_3259_vs_3217':[D(x)*100000/yr for x in [3259,3217]],
 'eligible_never_of_total_active_comparator':[b['table2_screen_eligible'][2],b['table2_screen_eligible'][0]]}
 return {'development':development,'guangzhou':gu,'yinzhou':yin}
if __name__=='__main__':
 p=ArgumentParser();p.add_argument('--raw-dir',type=Path);a=p.parse_args()
 if a.raw_dir:force_native(a.raw_dir)
 print(json.dumps(study(),ensure_ascii=False,indent=2,default=J))
