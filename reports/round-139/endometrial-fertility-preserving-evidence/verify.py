#!/usr/bin/env python3
"""Offline arithmetic on published aggregates; no third-party packages."""
import json
from argparse import ArgumentParser
from csv import DictReader
from fractions import Fraction
from itertools import product
from math import comb, erfc, exp, log, pi, prod, sqrt, isclose
from pathlib import Path

def pct(a, n):
    return 100 * a / n

def round_print(x, printed, places):
    eps = 0.5 * 10**(-places)
    return printed - eps <= x < printed + eps

def stat_and_p(table, g=False):
    row=list(map(sum,table))
    cols=list(map(sum,zip(*table)))
    nn=sum(row)
    x=0.
    for n, v in zip(row,table):
        for m, o in zip(cols,v):
            e=n*m/nn
            if not e: continue
            if g:
                if o: x+=2*o*log(o/e)
            else:
                x+=(o-e)**2/e
    nc=sum(c>0 for c in cols)
    if nc==2:
        p=erfc(sqrt(x/2))
    elif nc==3:
        p=exp(-x/2)
    elif nc==4:
        p=erfc(sqrt(x/2))+sqrt(2*x/pi)*exp(-x/2)
    else:
        raise ValueError('Only 2x2 and 2x4 tables used')
    return {'statistic':x,'p':p}

def fixed_margin_exact(table):
    row=list(map(sum,table))
    cols=list(map(sum,zip(*table)))
    obs=prod(comb(m,o) for m,o in zip(cols,table[0]))
    exact=0
    for rec in product(*(range(m+1) for m in cols)):
        if sum(rec)==row[0]:
            cand=prod(comb(m,o) for m,o in zip(cols,rec))
            if cand<=obs: exact+=cand
    return float(Fraction(exact,comb(sum(row),row[0])))

def table_binom(comp):
    return [[k,n-k] for k,n in comp]

def or_wald(comp):
    (a,b),(c,d)=table_binom(comp)
    odds=a*d/(b*c)
    se=sqrt(1/a+1/b+1/c+1/d)
    z=1.96  # conventional two-sided 95% normal critical value
    return {'or':odds,'ci':[exp(log(odds)-z*se),exp(log(odds)+z*se)],
       'p':erfc(abs(log(odds)/se)/sqrt(2)),
       'pearson_p':stat_and_p(table_binom(comp))['p'],
       'exact_p':fixed_margin_exact(table_binom(comp))}

def missing_bounds(ceff, actual):
    l=[k/n for (k,_),n in zip(ceff,actual)]
    h=[(k+n-m)/n for (k,m),n in zip(ceff,actual)]
    return {'each_pct':[[p*100,q*100] for p,q in zip(l,h)],
            'combo_minus_only_pp':[100*(l[0]-h[1]),100*(h[0]-l[1])]}

def run(d):
    w,y,x=[d[k] for k in ('wang','yang','xu')]
    six=w['months6']['counts_combination_oral_order_CR_PR_SD_PD']
    nine=w['months9']['counts_combination_oral_order_CR_PR_SD_PD']
    cross=w['months9']['footnote_crossovers_achieved_CR']
    n,m=map(sum,nine)
    both_tests={'pearson':stat_and_p(nine),'likelihood_ratio':stat_and_p(nine,True),
                'fixed_margin_exact_p':fixed_margin_exact(nine)}
    assert n==32 and m==26 and sum(map(sum,six))==58
    assert round_print(fixed_margin_exact(six),w['months6']['reported_p'],3)
    assert not round_print(pct(nine[0][2],n),w['months9']['reported_combination_SD_percent'],1)
    assert not any(round_print(v['statistic'],w['months9']['reported_2x4_stat'],3) 
                   and round_print(v['p'],w['months9']['reported_p'],3) for v in both_tests.values() if isinstance(v,dict))
    alt=[]
    s=n-sum(nine[0][:2]); t=m-sum(nine[1][:2])
    for a,b in product(range(s+1),range(t+1)):
        tab=[nine[0][:2]+[a,s-a],nine[1][:2]+[b,t-b]]
        v=stat_and_p(tab,True)
        if round_print(v['statistic'],w['months9']['reported_2x4_stat'],3) and round_print(v['p'],w['months9']['reported_p'],3):
            alt.append({'sd_pd_each':[tab[0][2:],tab[1][2:]],'likelihood_ratio':v})
    assert len(alt)==2
    rec=w['recurrence']
    rec_round=[k for k in range(1,n+1) if round_print(pct(rec['recurrent_combination'],k),rec['abstract_and_discussion_combination_pct'],1)]
    assert rec_round==[22]
    response_from_counts=[pct(sum(r[:2]),sum(r)) for r in nine]
    marker_rows={}
    for u in w['t4_positive_outcomes']:
        t=table_binom(list(zip(u['positive'],u['n'])))
        a,b=(stat_and_p(t,False),stat_and_p(t,True))
        marker_rows[u['name']]={'pearson':a,'likelihood_ratio':b,
                'reported_stat_reproduced_by':[k for k,v in [('pearson',a),('likelihood_ratio',b)]
                 if round_print(v['statistic'],u['reported_chi2'],3)]}
    assert tuple(x['reported_stat_reproduced_by'][0] for x in marker_rows.values())==('likelihood_ratio','pearson','pearson')
    yw={k:or_wald(y[k]['groups']) for k in ('AEH_nonhypertension','AEH_insulin_sensitive','AEH_nonobese','AEH_nondiabetes')}
    assert round_print(yw['AEH_nonhypertension']['or'],2.88,2)
    assert round_print(yw['AEH_nonhypertension']['ci'][0],1.15,2)
    assert not round_print(yw['AEH_nonhypertension']['ci'][1],8.97,2)
    assert round_print(yw['AEH_insulin_sensitive']['ci'][1],8.97,2)
    for key, published in [('AEH_nonobese',8.84),('AEH_nondiabetes',6.84)]:
        assert round_print(yw[key]['ci'][1],published,2)
    windows={}
    for name in ['week16','week32','safety_bleeding']:
        comp=x[name+'_oral_only_then_combo'] if name!='safety_bleeding' else x['safety_bleeding_oral_only_then_combination']
        v=or_wald(comp[::-1])
        assert round_print(v['pearson_p'],x[{'week16':'printed_p_week16','week32':'printed_p_week32','safety_bleeding':'printed_p_bleeding'}[name]],3)
        windows[name]={'analyzed':sum(n for _,n in comp),
            'arm_pct':[pct(k,n) for k,n in comp], 'observed':v}
    assert windows['week16']['analyzed']==54
    assert x['abstract_included_primary_N']==x['caca_included_primary_N']==56
    assert sum(x['random_oral_only_then_combination'])-sum(x['final_not_achieving_CR_categories_with_counts'].values())==x['achieved_CR_through_final_followup_N']==56
    for name in ['week16','week32']:
        excluded=x['not_eval_'+name[-2:]+'w_oral_only_then_combination']
        assert [N-e for N,e in zip(x['random_oral_only_then_combination'],excluded)]==[n for _,n in x[name+'_oral_only_then_combo']]
    out={'wang':{'chinese_dose_implied_total_mg_per_day':w['oral_only_MA']['chinese_per_dose_mg']*w['oral_only_MA']['chinese_doses_per_day'],
            'english_method_total_mg_per_day':w['oral_only_MA']['english_mg_per_day'],
            'first_9month_abstract_response_sum_including_crossovers':w['months9']['abstract_initial_combination_CR']+w['months9']['abstract_initial_oral_CR']+cross,
            'nine_month_table_total_CR':sum(row[0] for row in nine),
            'nine_month_implied_original_combo_CR_if_two_crossovers':nine[0][0]-cross,
            'nine_month_arm_CR_pct_combo_then_only':[pct(row[0],sum(row)) for row in nine],
            'nine_month_sd_pct_combo':pct(nine[0][2],n),
            'nine_month_arm_CR_PR_summed_counts_pct':response_from_counts,
            'nine_month_all_printed_2x4':both_tests,
            'nine_month_2x4_alternatives_holding_cr_pr_totals_fixed':alt,
            'six_month_fixed_margin_exact_p':fixed_margin_exact(six),
            'recurrence_combo_pct':pct(rec['recurrent_combination'],rec['responded_combination']),
            'recurrence_oral_only_pct':pct(rec['recurrent_oral_only'],rec['responded_oral_only']),
            'recurrence_denominators_reproducing_22_7_pct_if_numerator_5':rec_round,
            'three_separate_marker_table_controls':marker_rows},
         'yang':{'week16_all':or_wald(y['full_week16_success_combination_then_oral_only']),
                 'week16_AEH':or_wald(y['AEH_week16']),
                 'week16_EEC':or_wald(y['EEC_week16']),
                 'week16_subgroups':yw,
                 'all_randomized_bounding_sensitivity':{'all':missing_bounds(y['full_week16_success_combination_then_oral_only'],y['random_combination_then_oral_only']),
                 'AEH':missing_bounds(y['AEH_week16'],y['random_AEH_by_group']), 'EEC':missing_bounds(y['EEC_week16'],y['random_EEC_by_group'])},
                 'dong_final_nonobese_combo_minus_only_RFS_pp':y['dong']['nonobese_AEH_cumulative_RFS_combo_oral'][0]-y['dong']['nonobese_AEH_cumulative_RFS_combo_oral'][1]},
         'xu':windows}
    return out

if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--values',type=Path,default=Path(__file__).parent/'source-values.json')
    a=p.parse_args()
    print(json.dumps(run(json.loads(a.values.read_text(encoding='utf-8'))),indent=2,sort_keys=True,allow_nan=False))
