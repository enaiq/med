#!/usr/bin/env python3
"""Recompute quantitative links among the independently archived cancer reports."""
import argparse, hashlib, json, math, re
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path

p=argparse.ArgumentParser()
p.add_argument('--source-dir',type=Path)
args=p.parse_args()
a=json.loads(Path(__file__).with_name('fields.json').read_text())

if args.source_dir:
    for f, s in a['sources'].items():
        assert hashlib.sha256((args.source_dir/f).read_bytes()).hexdigest()==s['sha256'], f

g=a['iarc_2022']; w=a['diao_s3']; co=w['aggregate_total_cells']; x=w['eye_cells']
denom=lambda n,r:D(n)*100000/D(r)
ps=[denom(n,r) for site,n,r in w['china_all_33_rows']]
ref=ps[0]; spread=max(ps)-min(ps)
counter=denom(co['I6'],g['population_male_female_all'][2])
assert len(ps)==33 and spread<2
def hu(x):return str(D(x).quantize(D('0.01'),rounding=ROUND_HALF_UP))
d={
 'GBD_S3_DALY_2021_title':w['title_A1'],'China_DALY_S3_I6':co['I6'],'China_crude_rate_S3_J6':co['J6'],
 'row_count':len(ps),'implied_population_range':[str(min(ps)),str(max(ps))],
 'IARC_2022_population':g['population_male_female_all'][2], 'population_difference':str(ref-g['population_male_female_all'][2]),
 'computed_crude_DALY_if_IARC_population_for_reference_only': hu(counter),
 'rate_difference_if_IARC_population_for_reference_only':hu(counter-D(co['J6'])),
 'IARC_2022_case_count_S1_H6':g['all_cases'],'IARC_2022_death_count_S2_H6':g['all_deaths'],
 'China_S1_S2_sex_site_identical_pairs':{},
 'two_male_eye_rows':{}
}
for k,v in w['china_asr_table_pairs'].items():
    assert len(v)==6 and all(m['all']==m['sex_specific'] for m in v)
    d['China_S1_S2_sex_site_identical_pairs'][k]=v
for key,title,cn,fm,mr,rate,spop in (
    ('China','AB35','I38','AW36','AC35','AD35',denom(co['AC6'],co['AD6'])),
    ('US','AG35','N38','BB36','AH35','AI35',None)):
    inferred=D(x[cn])-D(x[fm])
    assert x[title]=='-' and abs(inferred-D(x[mr]))<D('0.01')
    if spop:assert abs(denom(x[mr],x[rate])-spop)<2
    d['two_male_eye_rows'][key]={'label_cell':title,'published_label':x[title],
      'inferred_male_eye_DALY':str(inferred),'unlabeled_count_cell':mr,'unlabeled_value':x[mr]}

sr=g['site_cases_rank_prevalence']; assert [r[2] for r in sr]==list(range(1,33))
inc=sorted(sr,key=lambda x:-x[1]); prev=sorted(sr,key=lambda x:-x[3])
rank={r[0]:i for i,r in enumerate(prev,1)}
ranking={'incidence_top10':[r[0] for r in inc[:10]],'prevalence_top10':[r[0] for r in prev[:10]],
 'incidence_top10_with_5y_prevalence_rank':{r[0]:rank[r[0]] for r in inc[:10]},
 'prevalence_top10_with_counts':{r[0]:r[3] for r in prev[:10]}}
assert len(set(ranking['incidence_top10'])&set(ranking['prevalence_top10']))==9
assert rank['Pancreas']==18 and rank['Lung']==3

b=a['wjco10']; src=sum(D(r['prose_pct']) for r in b); ok=sum(D(r['table_pct']) for r in b)
copied=[r['site'] for r in b if D(r['prose_pct'])==D(r['ncc_10k'])]
assert len(copied)==8 and src==D('250.43')
assert all(r['10k']==r['ncc_10k'] for r in b)
for r in b:
    assert hu(D(r['10k'])*100/D('482.47'))==r['table_pct'],r

problems=[];nt=0; alternatives=[]
for tab,sex,site,segments,pubs in a['han_trends']:
    for (lo,hi),v in zip(((2000,2018),(2009,2018),(2014,2018)),pubs):
        nt+=1
        def calc(d):
            return 100*math.expm1(sum(max(0,min(hi,b)-max(lo,a))*math.log1p((float(k)+d)/100)
                                      for a,b,k in segments)/(hi-lo))
        low,high=calc(-.05),calc(.05)
        if float(v)+.05<low-1e-9 or float(v)-.05>high+1e-9:
            problems.append([tab,sex,site,lo,hi,v,low,high])
        if abs(float(v)-calc(0))>0.0500000001:alternatives.append([tab,sex,site,lo,hi,v,calc(0)])
assert nt==138 and not problems
surv=a['relative_survival_17_registries']
equal=[n for n,x,y in surv if x==y]; diff=[n for n,x,y in surv if x!=y]
assert len(equal)==20 and len(diff)==7
out={'diao':d,'iarc_count_rank_comparison':ranking,
     'wjco':{'text_pct_sum':str(src),'table_pct_sum':str(ok),'rows_exactly_reusing_case_10k_as_pct':copied},
     'han_joinpoint':{'n':nt,'incompatible_with_rounding':problems,'central_approximation_rounding_changed':len(alternatives)},
     'zeng_declared_change':{'same_categories_all_4_period_triples':equal,'updated_categories':diff,
       'n_exact_displayed_values_in_unchanged_categories':len(equal)*4*3}}
print(json.dumps(out,ensure_ascii=False,indent=2))
