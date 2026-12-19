#!/usr/bin/env python3
"""Reproduce the clinical audit using public, aggregate data only."""
import argparse,hashlib,json,math,re,subprocess,unicodedata
from html.parser import HTMLParser
from pathlib import Path
from statistics import NormalDist
from fractions import Fraction
HERE=Path(__file__).resolve().parent
V=json.loads((HERE/'source-values.json').read_text())
Z=NormalDist().inv_cdf(.975)

def pct(a,n):return 100*a/n

def pearson(counts,ns):
 total=sum(counts); p=total/sum(ns)
 c=sum((x-n*p)**2/(n*p*(1-p)) for x,n in zip(counts,ns))
 return [c,math.exp(-c/2)]

def exact_2k(counts,ns):
 # Fisher-Freeman–Halton, or Fisher for two arms: two-sided by table probability.
 k=sum(counts)
 den=math.comb(sum(ns),k)
 wt=lambda a:math.prod(math.comb(n,x) for n,x in zip(ns,a))
 ref=wt(counts)
 def enum_distr(rest,m):
  if len(rest)==1:
   if 0<=m<=rest[0]:yield [m]
   return
  for x in range(max(0,m-sum(rest[1:])),min(rest[0],m)+1):
   for tail in enum_distr(rest[1:],m-x):yield [x]+tail
 return float(Fraction(sum(wt(a) for a in enum_distr(ns,k) if wt(a)<=ref),den))

def fixed_mh(rows):
 # RevMan/Robins-Breslow-Greenland variance for the common OR.
 nums=[]; dens=[]; xa=[]; xb=[]; xc=[]
 for a,n,c,m in rows:
  b,d=n-a,m-c
  if 0 in (a,b,c,d):a,b,c,d=(x+.5 for x in (a,b,c,d))
  t=a+b+c+d
  ri,si=a*d/t,b*c/t
  p,q=(a+d)/t,(b+c)/t
  nums.append(ri);dens.append(si);xa.append(p*ri);xb.append(p*si+q*ri);xc.append(q*si)
 r,s=sum(nums),sum(dens)
 est=math.log(r/s)
 se=math.sqrt(sum(xa)/(2*r*r)+sum(xb)/(2*r*s)+sum(xc)/(2*s*s))
 return {'OR_CI':[math.exp(est),math.exp(est-Z*se),math.exp(est+Z*se)],'z':est/se,
         'P':math.erfc(abs(est/se)/math.sqrt(2)),'weight_pct':[100*i/s for i in dens]}

def rounded_denoms(event,value,decimal=1,upper=1000):
 return [n for n in range(max(1,event),upper+1) if abs(pct(event,n)-value)<.5*10**-decimal]

def calc():
 y=V['yang_2017']; v=y['table1_counts']; m=y['abstract_treatment_n']
 ht=[sum(sum(g[j]) for g in v) for j in range(4)]
 st=[sum(row[i] for g in v for row in g) for i in range(7)]
 g=[sum(map(sum,a)) for a in v]
 assert ht==y['histology_print_totals'] and st==y['site_print_totals']
 assert sum(g)==sum(m)==y['table1_printed_total_n']
 assert [sum(a) for a in y['table2_resections']]==y['result_wound_primary']
 assert [a+b for a,b in zip(y['result_wound_primary'],y['result_wound_secondary'])]==m
 bcc=[sum(a[0]) for a in v]; a,b,pr=y['cma_guide_reported_bcc_subgroup']
 assert b==bcc[0] and a==y['table2_recurrence_events'][0]
 possible_bcc_event_counts=list(range(max(0,a-(m[0]-b)),min(a,b)+1))
 assert not any(abs(pct(k,b)-pr)<.05 for k in possible_bcc_event_counts)
 yang={'table1_groups_print_rows_summed':g,'table1_groups_BCC_only':bcc,'table1_all_site_and_diagnosis_margins':[st,ht],
       'whole_group_recurrence_percent':[pct(a,n) for a,n in zip(y['table2_recurrence_events'],m)],
       'whole_group_residual_tumor_percent':[pct(a,n) for a,n in zip(y['table2_residual_tumor_events'],m)],
       'table2_resections_total':[sum(a) for a in y['table2_resections']],
       'CMA_BCC_possible_events_from_two_total':possible_bcc_event_counts,
       'CMA_BCC_possible_crude_recurrence_percent':[pct(k,b) for k in possible_bcc_event_counts],
       'two_events_denominators_that_round_to_0_8_percent':rounded_denoms(a,pr),
       'nine_events_denominators_that_round_to_5_6_percent':rounded_denoms(9,5.6),
       'nine_events_residual_percent_under_different_group_N':{str(n):pct(9,n) for n in [130,140,148]},
       'analysis_population_sensitivity':{}}
 for label,ns in {'abstract':m,'methods':y['methods_treatment_n'],'table_1_sum':g}.items():
  yang['analysis_population_sensitivity'][label]={}
  for e in ['recurrence','residual_tumor']:
   x=y[f'table2_{e}_events']
   yang['analysis_population_sensitivity'][label][e]={'chi2_df2_and_p':pearson(x,ns),'fisher_freeman_halton_p':exact_2k(x,ns)}
 al=V['alsaif_2021'];p=list(al['fig1'].values());r=list(al['fig2'].values())
 p0,p1=fixed_mh(p),fixed_mh(r)
 r_full=fixed_mh([r[0],al['fig2_vanloo_baseline_treated']])
 assert [round(x,2) for x in p0['OR_CI']]==al['main_figs']['primary']
 assert [round(x,2) for x in p1['OR_CI']]==al['main_figs']['recurrent']
 assert [round(x,2) for x in r_full['OR_CI']+[r_full['P']]]==al['abstract']['recurrent']
 Abstract=al['abstract']['primary']
 geom=[math.sqrt((Abstract[1]+s*.005)*(Abstract[2]+s*.005)) for s in [-1,1]]
 aout={'Fig1':p0,'Fig2':p1,'Fig2_only_10y_terminal_numbers_replaced_with_time_zero':r_full,
        'Fig2_randomized_sizes_sensitivity':fixed_mh([r[0],al['fig2_vanloo_randomized_only_n']]),
        'Fig1_without_Dika_sensitivity':fixed_mh(p[:-1]),'Fig1_forest_total_n':sum(a[1]+a[3] for a in p),
        'Fig1_counts_n_and_events':[sum(a[1] for a in p),sum(a[3] for a in p),sum(a[0] for a in p),sum(a[2] for a in p)],
        'Fig2_counts_n_and_events':[sum(a[1] for a in r),sum(a[3] for a in r),sum(a[0] for a in r),sum(a[2] for a in r)],
        'Fig1_abstract_interval_log_symmetric_center_bound':geom,'Fig1_abstract_print_point_rounding_range':[Abstract[0]-.005,Abstract[0]+.005],
        'VanLoo_Fig2_rBCC_binary_OR_end_versus_start':[fixed_mh([r[1]])['OR_CI'],fixed_mh([al['fig2_vanloo_baseline_treated']])['OR_CI']]}
 assert geom[1]<Abstract[0]-.005
 t=V['dutch_trial']
 for name,time in [('Fig1','fig2'),('Fig2','fig4')]:
  source=t[f'vanloo_{time}_risk']
  row=al[name.lower()]['van Loo 2014']
  idx=0 if time=='fig2' else -1
  assert row[1::2]==[source['MMS'][idx],source['SE'][idx]]
 for pop in ['primary','recurrent']:
  for scope in ['mosterd_5y','vanloo_10y']:
   chi,pp=t[f'{scope}_tests'][pop]
   assert round(math.erfc(math.sqrt(chi/2)),3)==pp
 adj=V['adjacent_guide_citations']
 sums={}
 for name in ['lawrence','wetzig','morris']:
  people,total,observed,events=next(x for k,x in adj.items() if k.startswith(name+'_cases_'))
  sums[name]={'observed_5y_as_pct_of_baseline_lesions':pct(observed,total),
    'crude_event_pct_at_5y_documented':pct(events,observed),'known_events_pct_using_baseline_lesions_descriptively_only':pct(events,total)}
 a,na,b,nb=adj['ma_2018_source_recurrence_MMS_SE']
 sums['ma_2018_sources']={'crude_event_pct':[pct(a,na),pct(b,nb)],'fisher_independent_descriptive_p':exact_2k([a,b],[na,nb])}
 return {'yang':yang,'alsaif':aout,'dutch_trial':t,'adjacent_sources':sums}

class Plain(HTMLParser):
 def __init__(self):super().__init__(convert_charrefs=True);self.d=[]
 def handle_data(self,t):self.d.append(t)

def clean(s):
 s=unicodedata.normalize('NFKC',s).replace('–','-').replace('−','-').replace('—','-').replace('‐','-')
 s=s.replace('ﬁ','fi').replace('ﬀ','ff').replace('ﬃ','ffi')
 return re.sub(r'\s+',' ',s).strip().casefold()

def raw_text(p):
 if p.suffix=='.pdf':
  return subprocess.check_output(['pdftotext','-layout',str(p),'-'],stderr=subprocess.DEVNULL).decode()
 s=p.read_text(errors='replace')
 if p.suffix in ('.html','.xml'):
  h=Plain();h.feed(s);s=' '.join(h.d)
 return s

def raw_checks(folder):
 doc=json.loads((HERE/'sources.json').read_text());out={}
 for src in doc['local']:
  path=folder/src['file']
  sha=hashlib.sha256(path.read_bytes()).hexdigest()
  if src['stable_binary']:assert sha==src['sha256'],(src['file'],sha)
  anc=src['anchors']
  if anc:
   normalized=clean(raw_text(path))
   missing=[k for k in anc if clean(k) not in normalized]
   assert not missing,(src['file'],missing)
  out[src['file']]={'sha256':sha,'anchors':len(anc)}
 pages=raw_text(folder/'yang.pdf').split('\f')
 p1=pages[1][pages[1].rfind('表 1'):]
 rows=[]
 for l in p1.splitlines():
  w=l.split()
  if len(w)==9 and w[0] in {'BCC','SCC','BD','AK'}:
   num=[0 if n=='-' else int(n) for n in w[1:]]
   assert sum(num[:-1])==num[-1]
   rows.append(num[:-1])
 assert rows==[r for arm in V['yang_2017']['table1_counts'] for r in arm],rows
 out['yang.pdf']['table1_cells_recovered']=len(rows)*7
 return out
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--raw-dir',type=Path);args=a.parse_args()
 out=calc()
 if args.raw_dir:out['raw_checks']=raw_checks(args.raw_dir)
 print(json.dumps(out,ensure_ascii=False,indent=2))
