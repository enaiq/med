#!/usr/bin/env python3
"""Reconstruct the published counts and effect contrasts using only Python stdlib."""
import argparse,json
from decimal import Decimal as D, ROUND_HALF_UP
from math import erfc, exp, log, sqrt
from pathlib import Path
from statistics import NormalDist

HERE=Path(__file__).parent
Z=NormalDist().inv_cdf(.975)

def rd(x,places=2):
    return str(D(str(x)).quantize(D(1).scaleb(-places),rounding=ROUND_HALF_UP))

def percent(n,d,places=1): return rd(100*D(n)/d,places)

def Wald_or(n,c,n0,c0):
    a,b,k,d=c,n-c,c0,n0-c0
    est=a*d/(b*k)
    se=sqrt(1/a+1/b+1/k+1/d)
    return [rd(y) for y in (est,exp(log(est)-Z*se),exp(log(est)+Z*se))],erfc(abs(log(est)/se)/sqrt(2))

def p_display_compatible(exact,published):
    return exact<float(published[1:]) if published.startswith('<') else rd(exact,len(published.split('.')[-1]))==published

def contains_zero(triplet): return D(triplet[1])<=0<=D(triplet[2])

def compute(d):
    R=d['Barnes_RCT']; visits=[]
    assert sum(R['n_by_arm'])==R['n']
    assert [x-y for x,y in zip(R['n_by_arm'],R['lost_by_arm'])]==R['end_n_by_arm']
    retained=sum(R['end_n_by_arm'])
    assert percent(retained,R['n'])==R['retention_percent_printed']
    assert all(0<=b<=a for a,b in zip(R['n_by_arm'],R['T2D_baseline_n']))
    for v in R['table2']:
        diff=D(v['MIND'])-D(v['control'])
        assert diff==D(v['contrast_CI'][0])
        visits.append({'year':v['year'],'contrast':rd(diff,3),'CI_contains_zero':contains_zero(v['contrast_CI'])})
    last=R['table2'][-1]['contrast_CI']
    se=(float(last[2])-float(last[1]))/(2*Z)
    p=erfc(abs(float(last[0])/se)/sqrt(2))
    assert rd(p)==R['primary_p_printed']
    r={'n_randomized':sum(R['n_by_arm']),'n_remaining_3y':retained,'type2_diabetes_baseline_by_arm':R['T2D_baseline_n'],'retention_percent':percent(retained,R['n']),'visit_contrasts':visits,'year3_p_from_rounded_interval_Wald_approximation':rd(p,6),'year3_se_from_rounded_interval_Wald_approximation':rd(se,6)}
    M=d['Morris_MAP']; B=d['Bhuiyan_review']
    frac=lambda s:rd(100*(1-D(s)),0)
    h=[frac(M['table3_basic_MIND_middle'][0]),frac(M['table3_basic_MIND_high'][0])]
    composition=[frac(M[x][0]) for x in ('table3_basic_Med_high','table3_basic_DASH_high')]
    assert list(map(int,composition))==B['claimed_composition_pct']
    cynthia={'MIND_middle_high_relative_hazard_reductions_pct':h,'MIND_abstract_vs_table3_CI_lower':[M['abstract_basic_MIND_high'][1],M['table3_basic_MIND_high'][1]],'MedDiet_abstract_vs_table3_CI_lower':[M['abstract_basic_Med_high'][1],M['table3_basic_Med_high'][1]],'diagnostic_base_model_removed_n':M['diagnostic_n']-M['basic_model_n'],'diagnostic_base_model_removed_events':M['diagnostic_cases']-M['basic_model_cases'],'Morris_Med_and_DASH_hazard_reduction_matches_Bhuiyan_composition_numbers':composition,'review_printed_total_less_than_largest_included':D(B['total_people_printed']) < B['population_range_printed'][1],'review_total_deficit_below_largest':rd(B['population_range_printed'][1]-D(B['total_people_printed']))}
    H=d['Huang_CHNS']
    assert sum(H['tertile_counts'])==sum(H['enrollment_waves'])==H['N']
    hh={'N_from_tertiles':sum(H['tertile_counts']),'N_from_enrollment':sum(H['enrollment_waves']),'printed_intervals_containing_zero':{i:contains_zero(H[i]) for i in H if i.endswith('_CI')}}
    L=d['Lin_cMIND_CLHLS']; q=L['quartiles']; n=L['N']; cs=L['cases']
    sums=[sum(z['n_cases_pct'][i] for z in q) for i in (0,1)]
    assert sums==[n,cs]
    q0=q[0]['n_cases_pct']; contrasts=[]; percentages=[]
    def trial(name,active,control,print_):
        re,p=Wald_or(active[0],active[1],control[0],control[1])
        assert re==print_[:3],(name,re,print_)
        return {'label':name,'OR_CI':re,'rounded_independent_Wald_p':rd(p,6),'p_matches_printed':p_display_compatible(p,print_[3])}
    for x in q:
        n_q,c_q,pct=x['n_cases_pct']
        assert percent(c_q,n_q)==rd(pct,1)
        percentages.append({'label':x['label'],'percent':percent(c_q,n_q),'N':n_q,'events':c_q})
        if x['crude_effect']:
            contrasts.append(trial(x['label']+' / '+q[0]['label'],x['n_cases_pct'],q0,x['crude_effect']))
    for x in L['table2_food']:
        assert [x['reference'][i]+x['target'][i] for i in (0,1)]==[n,cs]
        for gr in ('reference','target'):
            assert percent(x[gr][1],x[gr][0])==rd(x[gr][2],1)
        contrasts.append(trial(x['name']+': '+x['target_label']+' / '+x['reference_label'],x['target'],x['reference'],x['effect']))
    assert len(contrasts)==15
    assert all(row['p_matches_printed'] for row in contrasts)
    pct=percent(cs,n); assert L['body_printed_percentage']==pct
    ap=L['abstract_printed_percentage']
    candidate_N=[x for x in range(cs,n+1) if percent(cs,x)==ap]
    candidate_cases=[x for x in range(n+1) if percent(x,n)==ap]
    reverse=[L['table3_q4_vs_q1_adjusted'][i] for i in (0,2,1)]
    reciprocal=[rd(1/D(x)) for x in reverse]
    # At odd N, a conventional median of integer-half scores is a grid point, even after display rounding.
    odd=[]
    for label,n0,v in [('all',L['baseline_score_n'],L['baseline_score_total_center'])]+[(f'Q{i}',n0,v) for i,(n0,v) in enumerate(zip(L['baseline_n_by_quartile'],L['baseline_score_centers_by_quartile']),1)]:
        if n0%2==1 and all(rd(D(j)/2,1)!=v for j in range(25)):
            odd.append({'group':label,'N':n0,'printed_center':v})
    ll={'n_cases_counts_sum':sums,'recomputed_overall_pct':pct,'overall_pct_exact':rd(100*D(cs)/n,6),
        'denominators_that_would_round_to_abstract_pct_fixed_events':[min(candidate_N),max(candidate_N)],
        'cases_that_would_round_to_abstract_pct_fixed_N':[min(candidate_cases),max(candidate_cases)],
        'quartiles':percentages,'exact_crude_rechecks':contrasts,
        'Q1_vs_Q4_reciprocal_from_rounded_Q4_vs_Q1_estimate':reciprocal,
        'median_label_incompatible_on_half_step_grid_given_odd_group_size':odd}
    return {'Barnes_RCT':r,'Morris_and_Bhuiyan':cynthia,'Huang_CHNS':hh,'Lin_cMIND_CLHLS':ll}
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--check',action='store_true');args=ap.parse_args()
    s=json.dumps(compute(json.loads((HERE/'inputs.json').read_text())),sort_keys=True,indent=2,ensure_ascii=False)+'\n'
    if args.check:
        assert s==(HERE/'results.json').read_text()
        print('PASS: stored computational results match.')
    else:
        print(s,end='')
