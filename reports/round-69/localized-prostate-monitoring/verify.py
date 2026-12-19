#!/usr/bin/env python3
"""Reproduce the aggregate Table 1/3 findings; --raw-dir checks public source anchors."""
import argparse
import hashlib
import itertools
import json
import math
import re
import subprocess
import unicodedata
from html.parser import HTMLParser
from pathlib import Path
from statistics import NormalDist

HERE = Path(__file__).resolve().parent
Z = NormalDist().inv_cdf(.975)
V = json.loads((HERE / 'source-values.json').read_text())
T = V['table1']

def trip(n, t):
    r = 1000*n/t
    return [r, r*math.exp(-Z / math.sqrt(n)), r*math.exp(Z / math.sqrt(n))]

def tab(key, py):
    ref = T[key]['print']
    x = [trip(n, t) for n, t in zip(T[key]['n'],py)]
    z = [[round(s,1) for s in arm] for arm in x]
    return {'person_years': list(py), 'numbers_unrounded_6dp': [[round(s,6) for s in arm] for arm in x],
            'printed_1dp': ref, 'computed_1dp': z,
            'matched_fields': sum(left==right for out, pub in zip(z, ref) for left,right in zip(out,pub)),
            'matched_rates': sum(out[0]==pub[0] for out,pub in zip(z,ref))}

def interval(row):
    h, lo, hi = row['hr_ci']
    optlo, opthi = lo-.005, hi+.005
    se_upper = math.log(opthi/optlo)/(2*Z)
    d = sum(g[0] for g in row['counts'])
    center_hi = math.sqrt((lo+.005)*(hi+.005))
    center_lo = math.sqrt(optlo*(hi-.005))
    return {'events_in_two_arms':d, 'hr_ci_printed':row['hr_ci'],
            'ci_geometric_center':math.sqrt(lo*hi),'possible_rounded_centers':[center_lo,center_hi],
            'center_compatible_with_hr_rounding':(center_hi >= h-.005 and center_lo <= h+.005),
            'most_permissive_log_wald_se':se_upper,'minimum_ordinary_log_wald_se_using_events':2/math.sqrt(d),
            'minimum_events_from_printed_ci_and_rounding':math.ceil(4/se_upper**2)}

def percent(n,d):
    return round(100*n/d,6)

def calculations():
    control = {k:tab(k,d['py']) for k,d in T.items()}
    keys = ('metastasis','long_adt')
    alt = {k:tab(k,T[keys[1-i]]['py']) for i,k in enumerate(keys)}
    py = sum((T[k]['py'] for k in keys),[])
    best = 0
    assignments = []
    for p in itertools.permutations(py):
        score = sum(tab(k,p[i*3:(i+1)*3])['matched_fields'] for i,k in enumerate(keys))
        if score > best:
            best,assignments = score,[p]
        elif score == best:
            assignments.append(p)
    n = V['randomized']
    x = V['transfer']
    D = {
        'table1_direct':control,'table1_reverse_rows':alt,
        'table1_permutations_of_six_printed_person_years':{'tested':math.factorial(6),'best_fields':best,'best_assignments':assignments},
        'table3_ci_checks':{k:interval(d) for k,d in V['table3'].items()},
        'T1c_surgery_wider_event_pool_se_lower_bounds':{
            'all_T1c_arms':2/math.sqrt(V['table3']['T1c_surgery']['counts'][0][0]+V['table3']['T1c_surgery']['counts'][1][0]+V['table3']['T1c_radiotherapy']['counts'][1][0]),
            'all_trial_prostate_cancer_deaths':2/math.sqrt(sum(T['pc_death']['n']))},
        'transfer':{
            'paradigm_2024_primary_surgery_events_printed_vs_original':[x['paradigm_2024']['pc_death_surgery'],T['pc_death']['n'][1]],
            'paradigm_2024_progression_rt_hr_ci_printed_vs_original':[x['paradigm_2024']['progression_rt_hr_ci'],[.35,.26,.48]],
            'puliyath_2023_printed_surgery_and_rt':[x['puliyath_2023']['labelled_surgery'],x['puliyath_2023']['labelled_radiotherapy']],
            'original_surgery_and_rt_radically_treated_n_percent':[[a,percent(a,b)] for a,b in x['original_radical_treatment'][1:]],
            'metastatic_disease_percent_in_randomized_arms':[percent(a,b) for a,b in zip(T['metastasis']['n'],n)],
            'regional_node_metastasis_n':x['original_regional_node_events'],
            'active_monitoring_alive_without_radical_or_adt_n_percent':[133,percent(133,n[0])],
            'active_monitoring_never_radically_treated_n_percent':[n[0]-333,percent(n[0]-333,n[0])],
        }
    }
    assert control['pc_death']['matched_fields']==control['progression']['matched_fields']==9
    assert all(alt[k]['matched_fields']==9 and control[k]['matched_rates']==0 for k in keys)
    assert best==18 and (7197,7452,7328,7324,7594,7467) in assignments
    assert D['table3_ci_checks']['T1c_surgery']['minimum_events_from_printed_ci_and_rounding']==51
    assert D['table3_ci_checks']['T1c_radiotherapy']['center_compatible_with_hr_rounding']
    return D

class HTML(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.pieces = []
    def handle_data(self,s):
        self.pieces.append(s)
def clean(s):
    s = unicodedata.normalize('NFKC',s).replace('–','-').replace('−','-').replace('—','-')
    return re.sub(r'\s+',' ',s).strip().casefold()

def read_raw(path):
    if path.suffix=='.pdf':
        return subprocess.check_output(['pdftotext','-layout',str(path),'-']).decode()
    if path.suffix in {'.html','.xml'}:
        p=HTML(); p.feed(path.read_text(errors='replace')); return ' '.join(p.pieces)
    return path.read_text()

def verify_raw(folder):
    rows = json.loads((HERE/'sources.json').read_text())['local']
    out = {}
    for row in rows:
        path = folder / row['file']
        h = hashlib.sha256(path.read_bytes()).hexdigest()
        # XML and HTML can be redelivered with updated formatting/headers.
        if row.get('sha256') and path.suffix=='.pdf':
            assert h==row['sha256'], (row['file'],'original PDF fingerprint',h)
        txt=clean(read_raw(path))
        missing=[a for a in row['anchors'] if clean(a) not in txt]
        assert not missing,(row['file'],missing)
        out[row['file']]={'anchors':len(row['anchors']),'retrieved_sha256':h}
    return out

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--raw-dir',type=Path)
    a=p.parse_args()
    d=calculations()
    if a.raw_dir: d['raw_checks']=verify_raw(a.raw_dir)
    print(json.dumps(d,ensure_ascii=False,indent=2))
