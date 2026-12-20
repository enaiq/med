#!/usr/bin/env python3
"""Recompute aggregate analytical labels, approximate Wald P, and subgroup partitions."""
import argparse
import hashlib
import json
from math import erfc, hypot, log, sqrt
from pathlib import Path
from statistics import NormalDist
from urllib.request import Request, urlopen

here=Path(__file__).resolve().parent
a=argparse.ArgumentParser(description=__doc__)
a.add_argument('--raw-dir',type=Path,help='Directory containing the filename-mapped source PDFs')
a.add_argument('--online',action='store_true',help='Read hash-pinned direct-source PDFs from the listed public URLs')
opt=a.parse_args()
data=json.loads((here/'source-values.json').read_text())
z=NormalDist().inv_cdf(0.975)

def se(x):
    return (log(x['ci'][1])-log(x['ci'][0]))/(2*z)

def p2(zvalue):
    return erfc(abs(zvalue)/sqrt(2.0))

def row(x):
    out=dict(x)
    out['ordinary_two_sided_log_wald_approx']=round(p2(log(x['hr'])/se(x)),6)
    out['printed_95ci_includes_1']=x['ci'][0] <= 1.0 <= x['ci'][1]
    return out

if opt.raw_dir or opt.online:
    for src in json.loads((here/'sources.json').read_text())['byte_checked_sources']:
        if opt.raw_dir:
            b=(opt.raw_dir/src['file']).read_bytes()
        else:
            with urlopen(Request(src['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=40) as r:
                b=r.read()
        assert len(b)==src['byte_count'] and hashlib.sha256(b).hexdigest()==src['sha256'],src['file']

b=data['bilcap_2019']
long=data['bilcap_2022']
fr=data['french_324_iptw']
asc=data['ascot']
assert sum(b['randomized_capecitabine_observation'])==447
assert sum(b['per_protocol_capecitabine_observation'])==430
assert sum(b['recurrence_n'])==280
assert fr['capecitabine']+fr['surveillance']==324
ascot_counts=[]
for endpoint, lines in asc['forest_figure3'].items():
    acts=[]
    for comparison, r in lines.items():
        x,y=r['low'],r['favoured']
        nn=[a+b for a,b in zip(x['counts'],y['counts'])]
        ee=[a+b for a,b in zip(x['events'],y['events'])]
        assert nn==asc['groups_observation_s1']
        acts.append(ee)
        se_inter=hypot(se(x),se(y))
        z_inter=(log(y['hr'])-log(x['hr']))/se_inter
        assert y['ci'][1] < 1.0 and x['ci'][0] < 1.0 < x['ci'][1]
        ascot_counts.append(dict(endpoint=endpoint,comparison=comparison,groups_observation_s1=nn,
            events_observation_s1=ee, favoured_group=y['label'],
            favoured_group_ordinary_two_sided_log_wald_approx=round(p2(log(y['hr'])/se(y)),6),
            published_p_interaction=r['p_interaction'],
            independent_disjoint_log_wald_interaction_approx=round(p2(z_inter),6)))
    assert len({tuple(c) for c in acts})==1

out={
    'initial_bilcap_os': {k:row(b[k]) for k in ('os_itt','os_itt_sensitivity','os_pp')},
    'initial_bilcap_itt_minus_pp_people':[
       a-b for a,b in zip(b['randomized_capecitabine_observation'],b['per_protocol_capecitabine_observation'])
    ],
    'initial_bilcap_rfs_two_time_segments': {k:[row(x) for x in b[k]] for k in ('rfs_itt','rfs_pp')},
    'mature_bilcap': {k:row(long[k]) for k in ('os_itt','os_itt_sensitivity','rfs_itt')},
    'mature_bilcap_itt_rfs_piecewise': [row(x) for x in long['rfs_itt_piecewise']],
    'french_separate_iptw_contrasts': {'subjects':324, 'dfs':row(fr['dfs']),'os':row(fr['os'])},
    'ascot_primary_three_year_absolute_effect_pp':{
       k:round(asc[k+'_3y_percent'][1]-asc[k+'_3y_percent'][0],1) for k in ('os','rfs')
    },
    'ascot_forest_same_events_partitioned_by_three_traits':ascot_counts,
    'number_of_printed_ascot_interactions_below_0_05':sum(r['published_p_interaction']<0.05 for r in ascot_counts)
}
print(json.dumps(out,ensure_ascii=False,indent=2))
