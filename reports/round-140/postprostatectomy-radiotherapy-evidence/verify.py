#!/usr/bin/env python3
"""Recompute trial totals, category-specific tests and printed statistics from aggregates."""
import json
from argparse import ArgumentParser
from math import comb, erfc, exp, pi, sqrt
from pathlib import Path

def pct(n,d):
    return 100*n/d

def compare(chi,df):
    assert df in (1,3)
    return erfc(sqrt(chi/2))+(sqrt(2*chi/pi)*exp(-chi/2) if df==3 else 0)

def pearson(t):
    n=list(map(sum,t))
    m=list(map(sum,zip(*t)))
    k=sum(n)
    x=sum((o-r*c/k)**2/(r*c/k)
          for row,r in zip(t,n) for o,c in zip(row,m) if c)
    df=len([i for i in m if i])-1
    return {'chi2':x,'df':df,'p':compare(x,df)}

def exact2(table):
    a,b=table[0]; c,d=table[1]
    r=a+b; m=a+c; n=a+b+c+d
    mass=lambda x:comb(m,x)*comb(n-m,r-x)
    w=mass(a)
    return sum(mass(x) for x in range(max(0,r-(n-m)),min(r,m)+1) if mass(x)<=w)/comb(n,r)

def test_row(z):
    def row(u):
        t=[u['grades1_2'],u['grade3'],u['grade4']]
        return [u['n']-sum(t)]+t
    four=[row(z[k]) for k in ['A','S']]
    high=[[sum(g[2:]),sum(g[:2])] for g in four]
    whole=pearson(four)
    sev=pearson(high)
    assert round(whole['p'],z['p_print_places'])==z['p_reported']
    assert sev['p']>z['p_reported']
    return {'published_p':z['p_reported'],'full_categories_A_S':four,
            'all_categories_pearson':whole,'severe_2x2_A_S':high,
            'severe_pearson':sev,'severe_fisher_two_sided':exact2(high),
            'severe_percent_A_S':[pct(x,sum(y)) for y in high for x in y[:1]]}

def run(d):
    r=d['rad']; g=d['getug']; v=d['raves']; m=d['artistic']
    out={}
    for timeline in ['early','mature']:
        x=r[timeline]
        actual={a:b for a,b in zip(['A','S'],x['treated_total_A_then_S'])}
        cand=[{'as_printed':z['printed_arm'],'denominator_arm':[a for a,n in actual.items() if n==z['N']][0],
               'n':z['n'],'N':z['N'],'percent':pct(z['n'],z['N'])} for z in x['pelvis_print_rows']]
        assert all(c['as_printed']!=c['denominator_arm'] for c in cand)
        assert len(set(z['N'] for z in cand))==2
        out[timeline]={'actual_started_A_S':actual,'denominator_correspondence':cand,
              'abstract_A_within_6m':x['abstract_A_within_6m'],'body_A_within_6m':x['body_A_within_6m'],
              'same_segment_adt_percent_A_S':[pct(n,N) for n,N in zip(x['treatment_same_segment_ADT_reported'],actual.values())]}
    near=r['mature']; nd=near['A_and_S_distant_without_PC_death']; cd=near['A_and_S_distant_and_PC_death']
    assert [a+b for a,b in zip(nd,cd)]==near['A_and_S_FFDM_events']
    assert sum(near['A_and_S_all_death'])==109
    overall=[sum(w) for w in zip(r['random_A_then_S'],g['random_A_then_S'],v['random_A_then_S'])]
    assert overall==m['A_then_S'] and sum(overall)==m['N']
    assert v['CI'][0]<v['HR_margin']<v['CI'][1]
    f=lambda a,b:[pct(ev,n) for ev,n in zip(a,b)]
    till=d['query8_tilki']; q=d['query11']
    return {'radicals_random_A_S':r['random_A_then_S'],
            'numbering_by_version':out,
            'stricture_early':test_row(r['stricture2020']['early']),
            'stricture_late':test_row(r['stricture2020']['late']),
            'mature_ffdm_event_recomposition':[a+b for a,b in zip(nd,cd)],
            'mature_all_death_total':sum(near['A_and_S_all_death']),
            'subtrial_controls':{
                'artistic_A_S':overall,
                'artistic_salvage_started_pct':pct(m['started_salvage_by_meta_cutoff'],overall[1]),
                'raves_grade2plus_GU_pct_A_S':f(v['grade2plus_GU_A_then_S'],v['random_A_then_S']),
                'raves_started_salvage_pct':pct(v['salvage_ever_starts'],v['random_A_then_S'][1]),
                'getug_pct_started_A_S':f(g['started_treatment_A_then_S'],g['random_A_then_S']),
                'getug_27_7_GU_pct_A_S':f(g['late_GU_27_7_A_then_S'],g['random_A_then_S']),
                'getug_59_22_GU_pct_A_S':f(g['late_GU_59_22_A_then_S'],g['random_A_then_S'])},
            'tilki_labels':{
                'published_main_excl_incl_pN1':[till['main_excl_pN1'],till['main_incl_pN1']],
                'published_sensitivity_excl_persistent_PSA_from_SRT_excl_incl_pN1':[till['exclude_persistent_SRT_excl_pN1'],till['exclude_persistent_SRT_incl_pN1']],
                'per_additional_positive_node':till['per_additional_positive_node_2022']},
            'primary_rad_controls':{'SPCG7_N':sum(q['SPCG7']['random_ET_then_ET_plus_RT']),
                                 'PR07_N':sum(q['PR07']['random_ADT_then_ADTplusRT']),
                                 'SPCG7_15yr_cancer_death_abs_pp_combination_minus_ET':
                                   q['SPCG7']['cancer_death_15_year_ET_then_ET_plus_RT'][1]-q['SPCG7']['cancer_death_15_year_ET_then_ET_plus_RT'][0]}}
if __name__=='__main__':
    a=ArgumentParser()
    a.add_argument('--values',type=Path,default=Path(__file__).parent/'source-values.json')
    f=a.parse_args().values
    print(json.dumps(run(json.loads(f.read_text(encoding='utf-8'))),indent=2,sort_keys=True,allow_nan=False))
