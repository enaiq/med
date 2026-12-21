#!/usr/bin/env python3
"""Reproduce tests on published aggregate contingency tables only."""
import json
import math
from fractions import Fraction

def calculate(table):
    (a,b),(c,d)=table
    n=a+b+c+d
    rows=[a+b,c+d]
    cols=[a+c,b+d]
    observed=[a,b,c,d]
    expected=[Fraction(row*col,n) for row in rows for col in cols]
    pearson=sum((Fraction(o)-e)**2/e for o,e in zip(observed,expected))
    yates=sum(max(Fraction(0),abs(Fraction(o)-e)-Fraction(1,2))**2/e for o,e in zip(observed,expected))
    denominator=math.comb(n,rows[1])
    obs=math.comb(cols[0],c)*math.comb(cols[1],d)
    weights={x:math.comb(cols[0],x)*math.comb(cols[1],rows[1]-x)
             for x in range(max(0,rows[1]-cols[1]),min(cols[0],rows[1])+1)}
    assert sum(weights.values())==denominator
    p_order=Fraction(sum(w for w in weights.values() if w <= obs),denominator)
    lower=sum(w for x,w in weights.items() if x<=c)
    upper=sum(w for x,w in weights.items() if x>=c)
    p_double=Fraction(min(denominator,2*min(lower,upper)),denominator)
    result={
      'pearson_two_sided':math.erfc(math.sqrt(float(pearson)/2)),
      'yates_two_sided':math.erfc(math.sqrt(float(yates)/2)),
      'fisher_probability_order_two_sided':float(p_order),
      'fisher_twice_smaller_tail_two_sided':float(p_double)}
    return dict(table=table,row_totals=rows,column_totals=cols,probabilities=result,
                nearest_3_decimals={k:format(v,'.3f') for k,v in result.items()})

base={
 'T_category':dict(table=[[331,552],[27,84]],printed='.008'),
 'age_category':dict(table=[[372,511],[63,48]],printed='.004'),
 'N_stage':dict(table=[[450,433],[46,65]],printed='.070'),
 'M_stage':dict(table=[[837,46],[96,15]],printed='.002'),
 'overall_stage':dict(table=[[189,694],[13,98]],printed='.017'),
 'grade':dict(table=[[384,499],[43,68]],printed='.361')}
output={k:dict(printed=v['printed'],**calculate(v['table'])) for k,v in base.items()}
t=output['T_category']
assert [360-t['column_totals'][0],638-t['column_totals'][1]]==[2,2]
assert all(float(p)!=.008 for p in t['nearest_3_decimals'].values())
for label in ['age_category','N_stage','M_stage','overall_stage','grade']:
    info=output[label]
    assert float(info['nearest_3_decimals']['fisher_probability_order_two_sided'])==float(info['printed'])
cox={'late_T_univariate': [1.96,1.06,3.62,.032],
     'late_T_adjusted': [1.84,.99,3.41,.053],
     'M1_adjusted': [2.37,1.28,4.41,.006]}
print(json.dumps({
 'published_count_checks': {'sites':{'parotid':883,'submandibular':111,'sublingual':4,'sum':883+111+4},
    'late_T_percent': {'parotid':100*552/883,'submandibular':100*84/111},'sublingual_T_pair':[2,2]},
 'baseline_exact_checks':output,
 'submandibular_Cox':{k:dict(hr=v[0],ci95=v[1:3],p=v[3],p_strictly_below_0p05=v[3]<.05) for k,v in cox.items()},
 'clinical_definition_control':{'primary_n':8,'secondary_n':8,'primary_submandibular_n':3,'primary_parotid_n':5,
     'secondary_parotid_n':8,'primary_age_range_years':[58,77],'primary_site_fractions_percent':[62.5,37.5]}
},ensure_ascii=False,sort_keys=True,indent=2))
