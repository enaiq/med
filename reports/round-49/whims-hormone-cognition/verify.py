#!/usr/bin/env python3
"""Recompute published aggregate checks. No individual records needed."""
from math import erfc, exp, log, sqrt
from json import loads, dumps
from pathlib import Path
from statistics import NormalDist

Z = NormalDist().inv_cdf(.975)

def fold(a):
    return [a[0] + a[1], a[2] + a[3]]

def pooling(xs, random=False):
    def calc(tau):
        w = [1/(s*s+tau) for _,s in xs]
        total = sum(w)
        m = sum(weight*y for weight,(y,_) in zip(w,xs))/total
        q = sum(weight*(y-m)**2 for weight,(y,_) in zip(w,xs))
        se = sqrt(1/total)
        return [exp(m), exp(m-Z*se), exp(m+Z*se)], w, q
    _, w0, q = calc(0)
    df = len(xs)-1
    tau = max(0, (q-df)/(sum(w0)-sum(w*w for w in w0)/sum(w0))) if random else 0
    triplet, w, _ = calc(tau)
    return {'effect_lo_hi':triplet, 'weight_pct':[100*i/sum(w) for i in w],
            'Q_fixed':q, 'I2_fixed':max(0,1-df/q) if q else 0,'tau2_used':tau}

def logci(x):
    e,l,h=x
    return log(e),log(h/l)/(2*Z)

def two_group(n, vals, jitter=.005):
    a,b=n
    (x,s),(y,t)=vals
    m = (a*x+b*y)/(a+b)
    v = ((a-1)*s*s + (b-1)*t*t + a*(x-m)**2+b*(y-m)**2)/(a+b-1)
    p = sqrt(((a-1)*s*s + (b-1)*t*t)/(a+b-2))
    return {'overall': [m,sqrt(v)],
            'mean_interval': [m-jitter,m+jitter],
            'Welch_t': (x-y)/sqrt(s*s/a+t*t/b),
            'pooled_t': (x-y)/(p*sqrt(1/a+1/b)),
            'absolute_t_upper_Welch_all_effective_group_sizes': (abs(x-y)+2*jitter)/sqrt((s-jitter)**2/a+(t-jitter)**2/b),
            'absolute_t_upper_pooled_all_effective_group_sizes': (abs(x-y)+2*jitter)/((min(s,t)-jitter)*sqrt(1/a+1/b))}

def logistic(p):
    b,s=p['B'],p['SE']
    w=(b/s)**2
    return {'expB':exp(b),'wald':w,'wald_p':erfc(sqrt(w/2)),
            'OR_CI':[exp(b-Z*s),exp(b+Z*s)],
            'wald_printed_implies_P':erfc(sqrt(p['wald']/2)),
            'possible_exp_B_interval':[exp(b-.0005),exp(b+.0005)],
            'possible_Wald_interval':[(abs(b)-.0005)**2/(s+.0005)**2,(abs(b)+.0005)**2/(s-.0005)**2]}

def run(p):
    h=p['mongol_han_2015']
    ind={et:{v:two_group(h[et]['n'],h[et][v]) for v in ('BMI','waist')} for et in ('mongol','han')}
    eq=len([a for v,w in zip(h['mongol']['BMI'],h['han']['BMI']) for a,b in zip(v,w) if a==b])
    assert eq==4
    assert ind['han']['BMI']['mean_interval'][0]>h['han']['BMI_table1'][0]+.005
    assert ind['han']['BMI']['absolute_t_upper_pooled_all_effective_group_sizes']<h['han']['BMI_reported_t']-.0005
    assert round(ind['mongol']['BMI']['overall'][0],2)==h['mongol']['BMI_table1'][0]
    assert round(ind['han']['waist']['overall'][0],2)==h['han']['waist_table1'][0]
    wald={name:logistic(x) for name,x in h['table6_han'].items()}
    assert h['table6_han']['age']['OR']==h['table6_han']['births']['OR']
    assert h['table6_han']['age']['CI']==h['table6_han']['births']['CI']
    assert wald['age']['possible_exp_B_interval'][0]>h['table6_han']['age']['OR']+.0005
    assert wald['age']['possible_Wald_interval'][0]>h['table6_han']['age']['wald']+.0005
    s=p['shumaker_trials']
    rates={}
    for k in ('EPT_2003','ET_2004'):
        t=s[k]; a,b=[c/n for c,n in (t['active'],t['placebo'])]
        r1,r0=t['incidence_per_10000_person_years']
        rates[k]={'N': sum(t['active'][1:]+t['placebo'][1:]),
                  'event_pct_active_placebo':[100*a,100*b],
                  'crude_risk_difference_percentage_points':100*(a-b),'crude_risk_ratio':a/b,
                  'reported_HR_relative_hazard_increase_pct':100*(t['HR'][0]-1),
                  'rate_difference_per_10000_person_years':r1-r0,'incidence_rate_ratio_from_rounded_rates':r1/r0}
    assert sum(x['N'] for x in rates.values())==7479
    sh_counts=[sum(s[k][arm][0] for k in ('EPT_2003','ET_2004')) for arm in ('active','placebo')]
    assert sh_counts==[68,40]
    th=p['thai_2021_abstract']; n=th['analyzed']
    th_cells=[[j for j in range(n+1) if round(100*j/n,1)==r] for r in th['mci_printed_percent']]
    assert th_cells==[[71],[16],[55]]
    e=p['espeland_2015']
    fen={}; comparisons=[]
    for window, regimens in p['nerattini_2023']['table1_espeland'].items():
        fen[window]={}
        for treatment, (printed_counts, published_hr) in regimens.items():
            d, hd=e['table2_probable_dementia'][window][treatment]
            c, hc=e['table3_mci_or_probable_dementia'][window][treatment]
            phen={'count_table2_dementia': fold(d), 'count_table3_composite':fold(c),
                  'nerattini_count':printed_counts, 'table2_HR':hd, 'table3_HR':hc,
                  'nerattini_printed_HR':published_hr}
            fen[window][treatment]=phen
            comparisons += [a==b for a,b in zip(fold(c),printed_counts)]
            assert fold(d)!=printed_counts and fold(c)==printed_counts,(window,treatment)
            assert published_hr[0]==(hd[0] if window=='12' else hc[0])
    distinct_n=sum(e['table1_active_placebo'])
    assert distinct_n==e['analysis_n']
    src_counts=e['table1_placebo_no_diabetes_income_counts']
    income_subtotals=[sum(r) for r in e['table1_other_income_rows']]
    known_remaining=sum(src_counts[1:])
    inferred_denom=distinct_n-e['table1_income_missing_all']-sum(income_subtotals)
    income_counts_from_missing=inferred_denom-known_remaining
    by_pct=[k for k in range(0, e['table1_placebo_no_diabetes_n']-known_remaining+1)
          if [round(100*v/(k+known_remaining),1) for v in [k]+src_counts[1:]]==e['table1_placebo_no_diabetes_income_pct']]
    assert by_pct==[income_counts_from_missing]==[791]
    t2=e['table2_probable_dementia']
    trial_field_delta={}
    for window,tab in t2.items():
        summed=[u+v for u,v in zip(tab['ET'][0],tab['EPT'][0])]
        trial_field_delta[window]={'sum_arms':summed,'published_combined':tab['combined'][0],
            'combined_minus_arm_sum':[x-y for x,y in zip(tab['combined'][0],summed)]}
    nr=p['nerattini_2023']; raw=[(x[1],x[2]) for x in nr['fig2A']]
    f=pooling(raw)
    assert f['effect_lo_hi'][0].__round__(3)==1.381
    assert [round(x,1) for x in f['weight_pct']]==[x[3] for x in nr['fig2A']]
    correct_18=[logci(e['table2_probable_dementia']['18'][k][1]) for k in ('EPT','ET')]
    composite_18=[logci(e['table3_mci_or_probable_dementia']['18'][k][1]) for k in ('EPT','ET')]
    fix18=pooling(raw[:4]+correct_18)
    assert [round(x,3) for x in fix18['effect_lo_hi']]==nr['text_18y']
    wu=p['wu_2020_fig2b']; rows_w=[logci(x[1:4]) for x in wu['rows']]
    wd=pooling(rows_w,random=True)
    assert [round(x,2) for x in wd['effect_lo_hi']]==wu['reported_pool']
    nom_n=sum(x['N'] for x in rates.values())+sum(p['manson_2013']['mother_trial_n'])+e['analysis_n']
    return {
      'domestic_2015': {'BMI_exact_equal_printed_fields':eq,'group_moments':ind,'table6_logistic':wald},
      'original_whims_rates_and_risks':rates,'original_whims_two_independent_arms_event_totals':sh_counts,
      'thai_2021_prevalence_count_candidates':th_cells,
      'nerattini_espeland_endpoint_crosswalk':fen,
      'nerattini_espeland_count_cells_matching_composite':sum(comparisons),
      'espeland_internal_aggregation_three_windows':trial_field_delta,
      'espeland_table1_income':{'lowest_cell_n':src_counts[0],'subtotal':sum(src_counts),'max_denominator':e['table1_placebo_no_diabetes_n'],
         'other_three_subtotals':income_subtotals, 'inferred_fourth_income_denominator':inferred_denom, 'first_cell_from_overall_missing_count':income_counts_from_missing,'candidates_from_all_four_printed_percentages':by_pct},
      'nerattini_fig2A':{'replicated':f,'early_four_weight_pct':sum(x[3] for x in nr['fig2A'][:4]),'manson_two_weight_pct':sum(x[3] for x in nr['fig2A'][2:4]),'latest_nested_weight_pct':sum(x[3] for x in nr['fig2A'][4:]),
        'shorter_only_shumaker_disjoint':pooling(raw[:2]),'only_espeland12_disjoint':pooling(raw[4:]),'replace_espeland12_with_original_table2_18':fix18,
        'replace_espeland12_with_original_table3_composite_18':pooling(raw[:4]+composite_18),
        'only_espeland18_disjoint':pooling(correct_18),'nominal_table1_count_shumaker_manson_espeland':nom_n,
        'nominal_abstract_arm_sum':sum(nr['abstract_arm_ns']),'unique_whims_trial_N':e['whims_planned_n']},
      'wu_fig2b':{'rounded_CI_DL':wd,'espeland_two_printed_weight_pct':sum(x[4] for x in wu['rows'][:2]),
        'all_whims_printed_weight_pct':sum(x[4] for x in wu['rows'][:4]),
        'drop_only_nested_ET':pooling(rows_w[1:],random=True),
        'one_whims_combined_18_row_and_unchanged_nonWHIMS_rows':pooling([rows_w[1]]+rows_w[4:],random=True),
        'two_disjoint_whims_18_rows_and_unchanged_nonWHIMS_rows':pooling(correct_18+rows_w[4:],random=True)}
    }

def clean(o):
    if isinstance(o,float): return round(o,10)
    if isinstance(o,list): return [clean(x) for x in o]
    if isinstance(o,dict): return {k:clean(v) for k,v in o.items()}
    return o

if __name__=='__main__':
    data=loads(Path(__file__).with_name('inputs.json').read_text())
    print(dumps(clean(run(data)),indent=2,ensure_ascii=False,sort_keys=True))
