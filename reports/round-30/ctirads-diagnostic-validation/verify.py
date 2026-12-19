#!/usr/bin/env python3
"""Reconcile published C-TIRADS diagnostic counts; --raw-dir checks machine-readable originals."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json,math,re,subprocess
from pathlib import Path
from statistics import NormalDist
F=Path(__file__).resolve().parent
D=json.loads((F/'source-values.json').read_text())
SRC=F/'sources.json'

def check_native(raw):
 from lxml import etree,html
 def rows(table):
  return [[' '.join(''.join(c.itertext()).split()) for c in r.xpath('./td|./th')] for r in table.xpath('.//tr')]
 def lead(s):
  return int(re.match(r'[\d,]+',s)[0].replace(',',''))
 def dump_pdf(name,page,args=()):
  return subprocess.check_output(['pdftotext','-layout','-f',str(page),'-l',str(page),*args,str(raw/name),'-'],text=True)
 def load_html(name): return html.parse(str(raw/name))
 def pref(t,p): return next(v for v in t if v and v[0]==p)
 original_pdf=(raw/'meta.pdf').read_bytes()
 assert original_pdf==(raw/'meta-pmc.pdf').read_bytes()
 assert b'fendo-13-938961-g002.jpg' in (raw/'meta-pmc.xml').read_bytes()
 if SRC.exists():
  files=json.loads(SRC.read_text())['files']
  for rec in files:
   if rec.get('binary_frozen'):
    assert sha256((raw/rec['file']).read_bytes()).hexdigest()==rec['sha256'],rec['file']
 # Independently read archived JATS and publisher HTML table cells.
 j=etree.parse(str(raw/'meta-pmc.xml'))
 h=load_html('meta.html')
 for a,b in [(rows(j.xpath('//*[@id="T3"]/table')[0]),rows(h.xpath('//table')[2])),
             (rows(j.xpath('//*[@id="T4"]/table')[0]),rows(h.xpath('//table')[3]))]:
  for ts in (a,b):
   if ts[0][0]=='First author':
    v=[[lead(x) for x in pref(ts,k)[1:4]] for k in D['meta']['labels']]
    assert v==D['meta']['table3_data_N_M_B']
    assert [lead(x) for x in pref(ts,'Total')[1:4]]==D['meta']['table3_printed_total_N_M_B']
   else:
    assert [[lead(r[2]),lead(r[1])] for r in ts[1:]]==D['meta']['table4_N_M']
 # Closed PDF pages, only the pathology count columns. Source footnotes intentionally retained in report.
 text=dump_pdf('jhyx.pdf',3,('-x','249','-W','259','-y','0','-H','787'))
 fg=re.findall(r'^\s*([1-5][abc]?)\s*类\s+(\d+)\s+(\d+)\s*（[^）]+）\s*(\d+)\s*（',text,re.M)
 assert len(fg)==17 and all(int(n)==int(b)+int(m) for _,n,b,m in fg),fg
 for start,stop,k in [(0,5,'ACR'),(5,11,'C'),(11,17,'Kwak')]:
  assert [[int(b),int(m)] for _,_,b,m in fg[start:stop]]==D['fujian']['counts_B_M'][k]
 assert '0.701' in text and '0.634' in text
 full=dump_pdf('jhyx.pdf',3)
 for k,v in D['fujian']['metrics_AUC_Se_Sp_PPV_NPV_Acc_J'].items():
  assert all(f'{n:.3f}' in full for n in v),(k,v)
 pl=dump_pdf('pla.pdf',4).split('Tab.3',1)[1]
 lg=re.findall(r'^\s*([1-5][abc]?)\s+(\d+)\s+(\d+)\s+(\d+)\s+[\d.]+\s',pl,re.M)
 assert len(lg)==15 and all(int(n)==int(b)+int(m) for _,n,b,m in lg),lg
 for start,stop,k in [(0,6,'C'),(6,11,'ACR'),(11,15,'K2021')]:
  assert [[int(b),int(m)] for _,_,b,m in lg[start:stop]]==D['lanzhou']['counts_B_M'][k]
 pl5=dump_pdf('pla.pdf',5)
 assert '2.397' in pl5 and '0.006' in pl5 and '0.978' in pl5
 for fn in ['zhou-chinese.html']:
  p=load_html(fn)
  s=' '.join(p.getroot().text_content().split())
  for seq in ['131家医院','1 572个结节为良性','565个结节为恶性','4个结节为交界性','0.913','0.893','0.890']:
   assert seq in s,seq
 pub=etree.parse(str(raw/'cohort-pubmed.xml'))
 p=' '.join(pub.xpath('//AbstractText/text()'))
 for seq in ['2141','1572 were benign','565 were malignant','4 were borderline','0.913','0.893','0.890']:assert seq in p,seq
 # Official journal abstract separately records both pathology margins.
 ch=load_html('cqn.html')
 ss=' '.join(ch.getroot().text_content().split())
 nums=re.findall(r'[（(](\d{1,2})/(\d{1,3})[）)]',ss)
 f=[(int(m),int(n)) for m,n in nums][:10]
 assert len(f)==10 and [[n-m,m] for m,n in f[:6]]==D['chongqing']['counts_B_M']['C'] and [[n-m,m] for m,n in f[6:]]==D['chongqing']['counts_B_M']['ACR'],f
 ct=load_html('cma-sizes.html')
 ht=[rows(i) for i in ct.xpath('//table')]
 row_b=[int(x) for x in pref(ht[0],'良性结节')[1:]]
 row_m=[int(x) for x in pref(ht[0],'恶性结节')[1:]]
 assert [list(p) for p in zip(row_b,row_m)]==D['cma_small']['counts_by_size_B_M']
 for k,expected in [('恶性','malignant_quartiles_by_size'),('良性','benign_quartiles_by_size')]:
  row=next(pref(tbl,k) for tbl in ht if any(r and r[0]==k for r in tbl))
  def quartiles(s):
   m,q1,q3=map(int,re.findall(r'\d+',s))
   return [q1,m,q3]
  assert [quartiles(s) for s in row[1:]]==D['cma_small'][expected]
 mt=next(tbl for tbl in ht if tbl and 'Youden指数' in tbl[0])
 assert [[float(x) for x in row[-2:]] for row in mt[2:5]]==D['cma_small']['printed_Se_Sp']
 assert [int(row[1][1:]) for row in mt[2:5]]==D['cma_small']['printed_cutoff_strict_score']
 assert [row[1][1:] for row in mt[6:9]]==D['cma_small']['printed_cutoff_strict_category']
 qit=rows(load_html('qi21-full.html').xpath('//table')[1])
 idx=next(i for i,v in enumerate(qit) if v[0]=='C-TIRADS')
 assert [[int(z) for z in v[1:3]] for v in qit[idx+1:idx+7]]==D['qi_independent_counts_B_M']
 pr=load_html('cma-promotion.html')
 assert ('Hu Y' in pr.getroot().text_content() or 'Hu Y' in ' '.join(pr.getroot().text_content().split())) and '938961' in pr.getroot().text_content()
 return True

def conf_matrix(rankpairs,index):
 pred_neg=rankpairs[:index]
 pred_pos=rankpairs[index:]
 return [sum(m for b,m in pred_pos),sum(b for b,m in pred_pos),sum(b for b,m in pred_neg),sum(m for b,m in pred_neg)]

def metrics(v):
 tp,fp,tn,fn=v
 sens=Fraction(tp,tp+fn); spec=Fraction(tn,tn+fp)
 return dict(Se=sens,Sp=spec,PPV=Fraction(tp,tp+fp) if tp+fp else None,
             NPV=Fraction(tn,tn+fn) if tn+fn else None,Acc=Fraction(tp+tn,sum(v)),
             J=sens+spec-1,AUC_binary=(sens+spec)/2)

def area(rows):
 n0=sum(x for x,_ in rows); n1=sum(y for _,y in rows)
 pairs=sum(y*(2*sum(s for s,_ in rows[:i])+x) for i,(x,y) in enumerate(rows))
 return Fraction(pairs,2*n0*n1)

def metrics_case(z):
 res={}
 for scheme,counts in z['counts_B_M'].items():
  labels=z['ranks'][scheme]
  whole=conf_matrix(counts,0)
  all_counts=[[key,conf_matrix(counts,i)] for i,key in enumerate(labels)]
  best=max(all_counts,key=lambda x:metrics(x[1])['J'])
  select=dict(all_counts)[z['printed_cutoffs'][scheme]]
  res[scheme]={'reference_benign_malignant':[whole[1],whole[0]],'chosen_printed_cutoff':z['printed_cutoffs'][scheme],
  'table_confusion':select,'metrics':metrics(select),'ordinal_AUC':area(counts),'max_J_cutoff':best[0],
  'max_J_metrics':metrics(best[1]),'all_thresholds':{k:{'matrix':v,'J':metrics(v)['J']} for k,v in all_counts}}
 return res

def compatible_num(frac,n,prec):
 # frac is a printed probability; intervals use closed half-cell as conservative (ties included).
 p=Fraction(str(frac)); r=Fraction(1,2*10**prec)
 return [i for i in range(n+1) if abs(Fraction(i,n)-p)<=r]

def pZ(z):
 return math.erfc(z/math.sqrt(2))

def audit():
 f=metrics_case(D['fujian']); assert [f[x]['table_confusion'] for x in f]==[[163,39,268,43],[196,114,193,10],[187,92,215,19]]
 for scheme,q in f.items():
  print_m=D['fujian']['metrics_AUC_Se_Sp_PPV_NPV_Acc_J'][scheme]
  q['printed_metrics_AUC_Se_Sp_PPV_NPV_Acc_J']=print_m
  q['single_fraction_candidates_for_printed_Se_Sp']=[compatible_num(print_m[i],n,3) for i,n in [(1,206),(2,307)]]
  for k,v in zip(['PPV','NPV','Acc'],print_m[3:6]):
   assert round(float(q['metrics'][k]),3)==v
  assert all(round(float(q['metrics'][k]),3)!=v for k,v in zip(['Se','Sp','J'],[print_m[1],print_m[2],print_m[6]]))
  # Category-only AUC. If the order is preserved and only score 3/4 (4C) is split, even the
  # most favorable within-category ordering adds at most one half per formerly tied pair.
  if scheme=='C':
   b,m=D['fujian']['counts_B_M']['C'][4]
   q['max_AUC_if_only_4C_ties_resolved']=q['ordinal_AUC']+Fraction(b*m,2*206*307)
   assert q['max_AUC_if_only_4C_ties_resolved'] < Fraction(str(print_m[0]))-Fraction(1,2000)
 meta=D['meta']; labels=meta['labels']
 ref={tuple(row):l for l,row in zip(labels,meta['table3_data_N_M_B'])}; assert len(ref)==16
 perm={}; totals={}; same_n=[]; perm_refs=[]
 for i,(cut,rows) in enumerate(meta['fig2'].items(),2):
  mapp={name:ref[(sum(v),v[0]+v[3],v[1]+v[2])] for name,v in zip(labels,rows)}
  perm[cut]=mapp
  if i==2: first=mapp
  else: assert mapp==first
  same_n.append(sum(k==v for k,v in mapp.items()))
  assert same_n[-1]==1
  sm=sum_cells(rows)
  cat=conf_matrix([[n-m,m] for n,m in meta['table4_N_M']],i)
  assert sm==cat==meta['fig2_printed_summaries'][cut],(cut,sm,cat)
  totals[cut]={'raw_totals_TP_FP_TN_FN':sm,'raw_metrics':metrics(sm)}
  row=rows[labels.index('Zhu 2021')]
  fc=conf_matrix(D['fujian']['counts_B_M']['C'],i)
  assert row==fc
  raw_qi=conf_matrix(D['qi_independent_counts_B_M'],i)
  assert rows[labels.index('Sui 2021')]==raw_qi
  perm_refs.append({'threshold':cut,'fujian_origin_TP_FP_TN_FN':row,
   'label_Li_2022_TP_FP_TN_FN':rows[labels.index('Li 2022')],
   'actual_origin_Zhou_TP_FP_TN_FN':rows[labels.index('Qi 2021')],'actual_origin_Qi_TP_FP_TN_FN_at_Sui_label':raw_qi})
 q=metrics_case(D['lanzhou'])
 for k,v in q.items():
  a,sens,spec,ppv,npv,j=D['lanzhou']['metrics_AUC_Se_Sp_PPV_NPV_J'][k]
  assert round(float(v['ordinal_AUC']),3)==a
  cmp={jn:[n,round(float(v['metrics'][jn])*100,1)] for jn,n in [('Se',sens),('Sp',spec),('PPV',ppv),('NPV',npv)]}
  v['percent_published_table4_vs_recheck']=cmp
  assert [j for j,(a,b) in cmp.items() if a!=b]==(['NPV'] if k=='K2021' else [])
  assert round(float(v['metrics']['J']),3)==j
 qa=D['lanzhou']['small_comparison']; cm=D['lanzhou']['medium_comparison']
 prz=pZ(qa['C_vs_K2021_Z']); alfa=qa['family_alpha']/qa['tests']
 assert prz>alfa and prz/2>.006
 lanzhou={'whole_cohort':q,'small_C_vs_K2021':{'printed_Z':qa['C_vs_K2021_Z'],'printed_P_relation':qa['printed_p_relation'],'normal_p_two_sided':prz,
      'two_sided_p_from_printed_Z_rounding_interval':[pZ(2.3975),pZ(2.3965)],'normal_p_one_sided':prz/2,
      'family_cutoff':alfa,'abs_Z_required_unadjusted_for_printed_cutoff':NormalDist().inv_cdf(1-.006/2),'abstract_P_label':qa['abstract_p']},
      'positive_normal_p_controls':{'small_C_ACR':pZ(qa['C_vs_ACR_Z']),'medium_ACR_C':pZ(cm['ACR_vs_C_Z']),'medium_ACR_K2021':pZ(cm['ACR_vs_K2021_Z'])}}
 cq=metrics_case(D['chongqing'])
 for k,v in cq.items():
  p=D['chongqing']['printed_Se_Sp_ACC_J'][k]
  b,m=v['reference_benign_malignant']
  v['integer_candidates_Se_Sp_ACC_given_own_margins']=[compatible_num(p[i]/100,n,4) for i,n in [(0,m),(1,b),(2,b+m)]]
  v['printed_Se_Sp_ACC_J']=p
  n=D['chongqing']['n']; integers=[]
  good_numerator=compatible_num(p[2]/100,n,4)
  for m2 in range(1,n):
   for tp in compatible_num(p[0]/100,m2,4):
    for tn in compatible_num(p[1]/100,n-m2,4):
     if tp+tn in good_numerator: integers.append([m2,n-m2,tp,n-m2-tn,tn,m2-tp])
  assert integers==([[121,200,99,32,168,22]] if k=='C' else [[121,200,99,80,120,22]])
  v['all_solutions_at_printed_N_columns_M_B_TP_FP_TN_FN']=integers
  v['youden_of_joint_printed_metrics']=metrics(integers[0][2:])['J']
 sm=D['cma_small']; qs=[]
 for i,(b,m) in enumerate(sm['counts_by_size_B_M']):
  sens,spec=sm['printed_Se_Sp'][i]; a=compatible_num(sens/100,m,4); bb=compatible_num(spec/100,b,4)
  assert len(a)==len(bb)==1
  qs.append({'n':b+m,'implied_TP_FP_TN_FN':[a[0],b-bb[0],bb[0],m-a[0]],'from_counts':metrics([a[0],b-bb[0],bb[0],m-a[0]])})
 assert qs[0]['implied_TP_FP_TN_FN']==[324,163,72,12]
 min_at_or_below=sm['counts_by_size_B_M'][0][1]//4
 assert min_at_or_below==84
 qs[0].update({'min_by_Q1_with_score_le_2':min_at_or_below,'max_strict_TP':336-min_at_or_below,'max_strict_Se':Fraction(336-min_at_or_below,336),'gap_minimum_number':qs[0]['implied_TP_FP_TN_FN'][0]-(336-min_at_or_below),'rounded_Q1_rank_condition':'integer scores; empirical common percentile conventions; a charted median or altered population is a different condition'})
 return {'formation_cohort':D['origin'],'fujian':f,'meta':{'reference_label_join_per_threshold':perm,'changed_label_per_threshold':[16-x for x in same_n],'changed_total':48-sum(same_n),'total_study_rows':48,'total_recomputed_N_M_B':sum_cells(meta['table3_data_N_M_B']),'total_printed_N_M_B':meta['table3_printed_total_N_M_B'],'totals':totals,'dual_controls':perm_refs},'lanzhou':lanzhou,'chongqing':cq,'cma_small':qs}

def sum_cells(a):return [sum(col) for col in zip(*a)]

def main():
 parser=ArgumentParser()
 parser.add_argument('--raw-dir',type=Path)
 opt=parser.parse_args()
 if opt.raw_dir: check_native(opt.raw_dir)
 print(json.dumps(audit(),ensure_ascii=False,indent=2,default=lambda x:float(x) if isinstance(x,Fraction) else str(x)))

if __name__=='__main__': main()
