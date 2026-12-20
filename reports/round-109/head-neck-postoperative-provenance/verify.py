#!/usr/bin/env python3
"""Exact reconstruction using only cited aggregate publication fields."""
import argparse
from decimal import Decimal, ROUND_HALF_UP
from functools import lru_cache
from itertools import product
from math import comb, prod
import hashlib
import json
from pathlib import Path

here=Path(__file__).resolve().parent
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--raw-dir',type=Path,help='Verify fingerprints of the named official cached originals when supplied')
arg=p.parse_args()
v=json.loads((here/'source-values.json').read_text())
if arg.raw_dir:
    for src in json.loads((here/'sources.json').read_text())['fingerprints']:
        b=(arg.raw_dir/src['file']).read_bytes()
        assert len(b)==src['bytes'] and hashlib.sha256(b).hexdigest()==src['sha256'],src['file']

def pct(n,d,p=1):
    return float((Decimal(n)*100/d).quantize(Decimal(1).scaleb(-p),rounding=ROUND_HALF_UP))

def totals(a):
    return [sum(row) for row in a]

@lru_cache(maxsize=None)
def C(n,k):
    return comb(n,k)

def fexact(a):
    """Fisher probability ordering for 2 by k, fixed table margins; integer weights."""
    n1,n2=totals(a)
    cols=list(map(sum,zip(*a)))
    w=lambda s:prod(C(n,k) for n,k in zip(cols,s))
    p0=w(a[0])
    lo=[max(0,n-n2) for n in cols]
    hi=[min(n,n1) for n in cols]
    denom=C(n1+n2,n1)
    w0=0
    inspected=0
    for x in product(*(range(a,b+1) for a,b in zip(lo[:-1],hi[:-1]))):
        other=n1-sum(x)
        if lo[-1]<=other<=hi[-1]:
            inspected+=1
            wi=w(x+(other,))
            w0+=wi if wi<=p0 else 0
    return (w0/denom,inspected)

c=v['registries'];rt=v['rtog_0234'];du=v['liu_2022']
total=sum(du['entire_n'])
assert total==337
full={}
for name,row in du['text_and_table1'].items():
    n=sum(row['table1'])
    val=pct(n,total)
    assert val==row['text_pct'],name
    full[name]={'printed_n':row['text_n'],'printed_denominator':row['text_denominator'],
        'printed_percent':row['text_pct'],'implied_table_count':n,'table_denominator':total,
        'if_read_as_printed_fraction_percent':pct(row['text_n'],row['text_denominator']),
        'table1_recalculated_percent':val}

bad=du['matched_grade']['table1']
n=du['matched_n'][0]
x=n-sum(bad[0][:2])
ok=[bad[0][:2]+[x],bad[1]]
f_bad,k_bad=fexact(bad);f_ok,k_ok=fexact(ok)
assert pct(x,n)==du['matched_grade']['printed_pct_of_poor_for_port']
assert totals(ok)==du['matched_n'] and totals(bad)==[232,132]
assert f'{f_ok:.3f}'==du['matched_grade']['exact_p_printed']
extra=du['entire_grade'];p_entire,k_entire=fexact(extra['table1'])
assert totals(extra['table1'])==du['entire_n'] and f'{p_entire:.3f}'==extra['exact_p_printed']
matched_ctrl={}
for name,row in du['matched_binary_controls'].items():
    f,k=fexact(row['table1'])
    assert totals(row['table1'])==du['matched_n']
    assert f'{f:.3f}'==row['p_printed'],name
    matched_ctrl[name]={'unrounded_p':f,'printed_p':row['p_printed'],'tested_tables':k}

early=rt['meeting_2007'];later=rt['jco_2014']
possible=[[i for i in range(d+1) if pct(i,d)==p] for d,p in zip(early['denominators'],early['acute_90_day_nonhematologic_grade_4_5_percent'])]
assert possible==[[7],[5]]
assert [pct(n,d) for n,d in zip(later['design_unacceptable_toxicity_counts'],later['denominators'])]==later['design_unacceptable_toxicity_percent']
us=c['usa_2017']
assert pct(us['oral_cavity_pharynx'],us['all_sites'],2)==us['text_percent_of_all']
out={
    'registries':{
        'china_2015_forecast_cases':{k:round(1000*d) for k,d in c['china_2015_forecast_thousands'].items()},
        'china_2009_2011_registry_count':c['china_registry_input']['number_of_registries'],
        'us_oral_cavity_pharynx_percent_all':pct(us['oral_cavity_pharynx'],us['all_sites'],5),
        'us_oral_pharynx_plus_separate_larynx_cases':us['oral_cavity_pharynx']+us['larynx_separate'],
        'us_those_two_groups_percent_all':pct(us['oral_cavity_pharynx']+us['larynx_separate'],us['all_sites'],5)},
    'rtog_0234_early_90day_printed_percent_integer_matches':possible,
    'rtog_0234_later_design_percent':[
        pct(n,d,4) for n,d in zip(later['design_unacceptable_toxicity_counts'],later['denominators'])],
    'liu_text_table_percentage_reconstruction':full,
    'liu_reported_primary_site_labels_sum':sum(du['primary_site_text']),
    'matched_grade':{'as_printed_col_totals':totals(bad),'single_cell_completion':x,
        'completed_totals':totals(ok),'exact_p_printed_cells':f_bad,'tested_printed_cells':k_bad,
        'exact_p_single_cell_completion':f_ok,'tested_completed_cells':k_ok,
        'printed_p':du['matched_grade']['exact_p_printed']},
    'entire_grade_positive_control':{'exact_p':p_entire,'n_fixed_margins_tables':k_entire,'printed_p':extra['exact_p_printed']},
    'matched_exact_p_positive_controls':matched_ctrl}
print(json.dumps(out,ensure_ascii=False,indent=2))
