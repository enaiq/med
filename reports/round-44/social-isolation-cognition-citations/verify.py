#!/usr/bin/env python3
"""Check printed count partitions, displayed rounding, contrast intervals and reported risk arithmetic."""
import argparse,json
from decimal import Decimal as D,ROUND_HALF_UP,ROUND_FLOOR
from pathlib import Path
HERE=Path(__file__).resolve().parent

def rnd(x,p=1):
    return str(D(x).quantize(D(1).scaleb(-p),rounding=ROUND_HALF_UP))

def pct(c,n,p=1): return rnd(100*D(c)/n,p)
def center_interval(n,p,ceiling):
    """Inclusive bounds on possible integer denominator when a printed percent uses HALF_UP to one decimal."""
    p=D(p); lo,hi=p-D('.05'),p+D('.05')
    f=lambda x:int(x.to_integral_value(rounding=ROUND_FLOOR))
    minimum=max(n,f(D(n)*100/hi)+1)
    maximum=min(ceiling,f(D(n)*100/lo)) if lo>0 else ceiling
    return [minimum,maximum] if minimum <= maximum else []

def check_table(data,pairkey):
    ns=data['table1_column_n']; names=data['table1_columns']
    partitions=data[pairkey]
    assert all(sum(ns[a:b])==ns[0] for a,b in partitions)
    all_sums=[]; error=[]; n_cell_match=0
    for row in data['table1']:
        assert len(row['cells'])==len(ns)
        allrow=row['cells'][0][0]
        parts=[]
        for a,b in partitions:
            s=sum(v[0] for v in row['cells'][a:b]); parts.append(s)
        if parts!=[allrow]*len(partitions):
            all_sums.append({'row':row['row'],'printed_all':allrow,'reconstructed_by_partitions':parts})
        for cell,n,g in zip(row['cells'],ns,names):
            calc=pct(cell[0],n)
            if D(calc)==D(cell[1]):
                n_cell_match+=1; continue
            error.append({'row':row['row'],'column':g,'printed_n':cell[0],'column_N':n,'printed_pct':cell[1],'unweighted_pct':calc,'candidate_valid_N_range_capped_at_column_N':center_interval(*cell,n)})
    return {'row_count':len(data['table1']),'cell_count':sum(len(x['cells']) for x in data['table1']),
            'cells_matching_rounded_percentage':n_cell_match,'count_partition_rows_not_equal_to_printed_total':all_sums,
            'percentages_different_to_printed_N_base':error}

def main(data):
    h=data['Huang_CLHLS'];s=data['Shen_UKB'];k=data['Kuiper'];a=data['Donovan_HABS']
    p=check_table(h,'categorical_exposure_pairs'); q=check_table(s,'partition_pairs')
    assert h['n_recruited']-sum(h['exclusions'].values())==h['n_retained']==h['table1_column_n'][0]
    p['screened_cohort_retained_pct']=pct(h['n_retained'],h['n_recruited'],2)
    p['event_rate_per_1000_person_years']=rnd(D(1000)*h['events']/h['person_years'],3)
    ci=[]
    for t in h['table2']:
        for model,vals in enumerate(t['models'],1):
            b,l,u=map(D,vals); gap=u+l-2*b
            ci.append({'row':t['row'],'model':model,'CI_crosses_zero':l<=0<=u,
                       'center_discrepancy':str(gap/2),'symmetric_CI_compatible_with_3_decimals':abs(gap)<=D('.002')})
    target=[r for r in h['table2'] if r['row']=='Incident social isolation'][0]['models'][0]
    b,l,u=map(D,target); p['incident_isolation_model1_sign_trial']={
        'as_printed':[str(l),str(u)],'mirrored_upper_if_lower_and_estimate_exact':str(2*b-l),
        'sign_only_upper':str(-u),'center_discrepancy_after_changing_reported_upper_sign':str((l-u)/2-b)}
    p['CI_symmetry']=ci
    p['table3_positive_controls']={}
    for theme,rows in h['table3'].items():
        totals=[sum(m['events_N'][i] for m in rows) for i in (0,1)]
        assert totals==[h['events'],h['n_retained']]
        poss=[]
        for j,t in enumerate(rows):
            n,d=t['events_N'];rd=[];hazard=[]
            if j:
                rd=rnd(D(t['risk_10y'][0])-D(rows[0]['risk_10y'][0]),2)
                assert rd==t['risk_difference_10y'][0]
                hazard=D(t['model3_CI'][1])<=1<=D(t['model3_CI'][2])
            poss.append({'row':t['row'],'observed_unweighted_percent':pct(n,d,2),'published_10y':t['risk_10y'][0],
                         '10y_risk_difference_from_two_displayed_estimates':rd,'model3_CI_includes_one':hazard})
        p['table3_positive_controls'][theme]={'margins':totals,'groups':poss}
    c=next(r for r in s['table1'] if r['row']=='Cardiovascular disease')
    denb=[center_interval(*x,n) for x,n in zip(c['cells'],s['table1_column_n'])]
    q['CVD_integer_denominator_feasibility']={
        'feasible_N_range_full':[int(x) for x in denb[0]],
        'feasible_N_range_nonisolated':[int(x) for x in denb[1]],
        'feasible_N_range_isolated':[int(x) for x in denb[2]],
        'max_combined_available_N_isolation_pair':denb[1][1]+denb[2][1]}
    q['CVD_integer_denominator_feasibility']['min_total_minus_max_pair']=denb[0][0]-denb[1][1]-denb[2][1]
    q['ascertainment_sources_reconstructed_cases']=sum(s['eTable_1_ascertainment_sources_n'])
    q['age_strata_reconstructed_N_and_cases']=[sum(row[i] for row in s['eFigure_3_age_n_cases']) for i in (0,1)]
    assert q['age_strata_reconstructed_N_and_cases']==[s['table1_column_n'][0],q['ascertainment_sources_reconstructed_cases']]==[462619,4998]
    q['attenuation_of_excess_HR_pct']={'loneliness_plus_psychological_factors':rnd(100*(D(s['HR_loneliness_min'][0])-D(s['HR_loneliness_plus_psychological_factors'][0]))/(D(s['HR_loneliness_min'][0])-1),3)}
    for key in ('isolation','loneliness'):
        lo,hi=D(s[f'HR_{key}_min'][0]),D(s[f'HR_{key}_full'][0])
        q['attenuation_of_excess_HR_pct'][key]=rnd(100*(lo-hi)/(lo-1),3)
    z=data['CN2025_frequency_rows']; f=z['once_per_week_has_social_support']
    risk_labels_for_once_weekly_with_social_support=[name for name,in_category in
        [('low',f>=z['published_low_min_inclusive_weekly']),('middle_frequency',f<z['published_middle_max_exclusive_weekly']),('high',False)] if in_category]
    H=data['Hakansson_BMJ']
    h_out={key:{'relative_odds_increase_pct':rnd(100*(D(v[0])-1),0),'CI_includes_one':D(v[1])<=1<=D(v[2])} for key,v in H.items()}
    return {'Huang_CLHLS':p,'Shen_UKB':q,'literal_2025_frequency_labels_for_one_contact_weekly_and_social_support':risk_labels_for_once_weekly_with_social_support,'Hakansson_relative_odds':h_out,'Kuiper_RR_relative_increase_pct':{k0:rnd(100*(D(v[0])-1),0) for k0,v in k.items()},
            'Donovan_HABS_marginal_percents':{k0:pct(a[k0],a['n'],2) for k0 in ['amyloid_positive','lonely']}}
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--check',action='store_true');args=ap.parse_args()
    j=json.dumps(main(json.loads((HERE/'inputs.json').read_text())),ensure_ascii=False,indent=2,sort_keys=True)+'\n'
    if args.check:
        assert j==(HERE/'results.json').read_text()
        print('PASS: checked source transcriptions, marginal arithmetic and threshold definitions.')
    else:print(j,end='')
