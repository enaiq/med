#!/usr/bin/env python3
"""Reconstruct the six serum-rule strata and the published aggregate checks."""
import argparse
import hashlib
import itertools
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

here = Path(__file__).resolve().parent
f = json.loads((here / 'fields.json').read_text(encoding='utf-8'))
p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--source-dir', type=Path, help='Directory for optional checks of original downloaded bytes.')
args = p.parse_args()

def pg(a, r):
    return (a and r <= 3, a and r <= 7, a or r <= 3, a or r <= 7)

strata = [{'PGI_at_most_70': a, 'PGR_interval': name, 'positive': pg(a, r)}
          for a, (name, r) in itertools.product((True, False), [('≤3',3),('>3 and ≤7',7),('>7',8)])]
assert all(list(row['positive']) == sorted(row['positive']) for row in strata)
assert all(any(row['positive'][k+1] and not row['positive'][k] for row in strata) for k in range(3))
changed = [r for r in strata if r['positive'][0] != r['positive'][2]]
assert len(changed) == 3
changed_fixed_comparator = [r for r in strata if (r['positive'][0] != r['positive'][1], r['positive'][2] != r['positive'][3]) != (False, False)]
assert len(changed_fixed_comparator) == 2

q = Decimal('0.01')
def pct(n,d):
    return (Decimal(n)*100/Decimal(d)).quantize(q, rounding=ROUND_HALF_UP)

def recover(n,published):
    possible = [k for k in range(n + 1) if pct(k,n)==Decimal(published)]
    assert len(possible) == 1, (n,published,possible)
    return possible[0]

regions=[]
for r in f['huang_2026_supp1']['rows']:
    n, reported = r['n'], r['published_pct']
    counts = [recover(n,v) for v in reported]
    assert counts[1] >= counts[0]
    regions.append({'region':r['region'],'n':n,'positive_counts':counts,
                    'published_95_pct':r['reported_intervals'],
                    'positive_only_in_PGR_le4_7':counts[1]-counts[0]})
n=sum(r['n'] for r in regions)
counts=[sum(r['positive_counts'][k] for r in regions) for k in range(2)]
assert (n,counts)==(2382,[38,208])
h={'rows':regions,'n':n,'condition_order':f['huang_2026_supp1']['condition_order'],
   'positive_counts':counts,'pooled_rates_pct':[str(pct(k,n)) for k in counts],
   'positive_only_in_PGR_le4_7':counts[1]-counts[0],
   'percentage_point_difference':str(pct(counts[1]-counts[0],n))}

# Single continuing measurable lesion, initial product 100; remaining preconditions
# held at their favorable setting. WHO 'NC' marks the usual stable counterpart.
def response(follow):
    shrink, grow = 100-follow, follow-100
    a = [k for k,v in [('PR',0<shrink<=50),('SD',0<=shrink<50 or 0<grow<25),('PD',grow>25)] if v]
    b = [k for k,v in [('PR',shrink>=50),('SD',0<=shrink<=50 or 0<grow<=25),('PD',grow>25)] if v]
    c = ['PR' if shrink>=50 else 'PD' if grow>=25 else 'NC']
    return {'follow_up_product':follow,'EN_annex_literal':a,'CN_annex_literal':b,'WHO_1979':c}

re=[response(n) for n in (60,50,40,125,130)]
assert re[0]['EN_annex_literal']==['PR','SD'] and re[0]['WHO_1979']==['NC']
assert re[2]['EN_annex_literal']==[] and re[2]['WHO_1979']==['PR']
assert re[3]['EN_annex_literal']==[] and re[3]['WHO_1979']==['PD']
assert re[-1]['EN_annex_literal'] == re[-1]['CN_annex_literal'] == re[-1]['WHO_1979']

def sm(mm):
    def flags(a,b):return [i for i,k in [('SM1',a),('SM2',b)] if k]
    return {'depth_um':mm,'CNp23_ENp218':flags(mm<500,mm>500),
            'CNp24':flags(mm<=500,mm>500),
            'ENp219_within_strict':flags(mm<500,mm>=500),
            'ENp219_within_inclusive':flags(mm<=500,mm>=500),
            'JGCA_2021_eCuraB_depth_component':mm<500}
sms=[sm(i) for i in (499,500,501)]
assert sms[1]['CNp23_ENp218']==[] and sms[1]['CNp24']==['SM1']
assert sms[1]['ENp219_within_inclusive']==['SM1','SM2']

out={'serum_rule_order':['2022 CN','2018 CN','2022 EN','2018 EN'],
     'serum_truth_table':strata,'2022_translation_changed_strata':len(changed),
     'threshold_alone_changes_two_language_specific_strata':len(changed_fixed_comparator),
     'published_aggregate_control':h,'single_lesion_synthetic_WHO':re,'synthetic_SM_threshold':sms}
if args.source_dir:
    for source in f['sources'].values():
        if source.get('sha256'):
            match=hashlib.sha256((args.source_dir/source['file']).read_bytes()).hexdigest()
            assert match==source['sha256'], (source['file'],match)
print(json.dumps(out,ensure_ascii=False,indent=2))
