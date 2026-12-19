#!/usr/bin/env python3
"""Recompute only published aggregate comparisons; Python standard library."""
from decimal import Decimal as D, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_UP
from collections import defaultdict
from math import log
import argparse, json
from pathlib import Path

HERE = Path(__file__).parent

def rd(x, n=2):
    return str(x.quantize(D(1).scaleb(-n), rounding=ROUND_HALF_UP))

def count_interval(py, ir):
    # Positive counts; nearest 0.01 displayed, allow uncertainty in PY display too.
    return (py - D('.005')) * (ir - D('.005')) / 10000, (py + D('.005')) * (ir + D('.005')) / 10000

def invert_rate(py, ir):
    lo, hi = count_interval(py, ir)
    return list(range(int(lo.to_integral_value(rounding=ROUND_CEILING)), int(hi.to_integral_value(rounding=ROUND_FLOOR))+1))

def calculate(m):
    g=m['pm25_citation']; w=g['WHIMS']; cn=m['no2_citation']['Chen_2017_S2']
    assert g['rehabilitation_2025']['increase_pct'] == g['community_2025']['increase_pct'] == [15,25]
    assert g['rehabilitation_2025']['increment_ug_m3'] == g['community_2025']['increment_ug_m3'] == 10
    assert w['initial_genotyped'] - w['excluded_alleles'] - w['excluded_missing_pm25'] == sum(w['genotype_counts']) == w['n']
    fig=w['adjusted_Fig1']; s2=w['adjusted_S2_III']; prose=w['text_genotype_hr']
    hr_conflicts=[[a, i, v, fig[a][i][0], s2[a][i][0]] for a,row in prose.items() for i,v in enumerate(row) if v!=fig[a][i][0]]
    f_s2_diffs=[[a,i,j,v,s2[a][i][j]] for a,row in fig.items() for i,cell in enumerate(row) for j,v in enumerate(cell) if v!=s2[a][i][j]]
    wh={'comparison_outcome_order':['accelerated_3MS_decline','all_cause_dementia'],'cohort_flow_check':w['n'],'Fig1_all_cohort_hazard_change_percent':[rd((D(x[0])-1)*100,0) for x in fig['all']],'genotype_prose_vs_figure_and_S2_HR_mismatches':hr_conflicts,'matched_prose_genotype_HR_count':6-len(hr_conflicts),'figure_vs_S2_III_interval_endpoints_differences':f_s2_diffs}
    no2={'Chen_S2_hazard_change_pct_per_11_3ppb':rd((D(cn['HR_CI'][0])-1)*100,0)}
    dataset=m['jung']; totals=defaultdict(lambda:[0,0,D(0)]); rows=[]; mismatches=[]
    for g,s,c,q,py,ir in dataset['table1']:
        t=totals[g]; t[0]+=c; t[1]+=q; t[2]+=D(py)
        exact=10000*D(c)/D(py)
        expected=rd(exact)
        den_lo=10000*D(c)/(D(py)+D('.005'))
        den_hi=10000*D(c)/(D(py)-D('.005'))
        fits = den_lo <= D(ir)+D('.005') and den_hi >= D(ir)-D('.005')
        rows.append({'group':g,'status':s,'printed_IR':ir,'recomputed_IR':expected,'rounding_intervals_overlap':fits})
        if not fits:
            i,j=count_interval(D(py),D(ir))
            mismatches.append({'group':g,'status':s,'printed_cases':c,'integer_cases_compatible_with_printed_rate':invert_rate(D(py),D(ir)),'continuous_count_bounds_including_printed_person_year_rounding':[rd(i,6),rd(j,6)],'printed_minus_recomputed_IR_per_10000':rd(D(ir)-exact)})
    assert all(v==[dataset['cases'],dataset['controls'],D('942728.66')] for v in totals.values())
    assert [x['group'] for x in mismatches]==['Asthma','Asthma']
    assert [x['integer_cases_compatible_with_printed_rate'] for x in mismatches]==[[1284],[491]]
    ir_all=rd(D(dataset['cases'])*10000/totals['Asthma'][2])
    assert ir_all=='14.84' and dataset['overall_ir']=='14.83'
    jung={'rows':rows,'partitions_checked':len(totals),'matching_IR_rows':len(rows)-len(mismatches),'partition_event_totals':[dataset['cases'],dataset['controls']],'partition_person_years':str(totals['Asthma'][2]),'overall_IR_recomputed_nearest':ir_all,'overall_IR_printed':dataset['overall_ir'],'overall_IR_if_truncated':str((D(dataset['cases'])*10000/totals['Asthma'][2]).quantize(D('.01'),rounding=ROUND_FLOOR)),'mismatches':mismatches,'asthma_printed_rates_implied_case_sum':sum(t['integer_cases_compatible_with_printed_rate'][0] for t in mismatches)}
    d=m['deng']; t=d['tableS2']
    a,b=[[list(map(D,row)) for row in t[k]] for k in ('AIC','BIC')]
    gaps=[[bi-ai for ai,bi in zip(ar,br)] for ar,br in zip(a,b)]
    g_fit=D(str((log(d['n_records'])-2)*155))
    fit=[[abs(x-g_fit)<=D('.1') for x in row] for row in gaps]
    repeats=[t['columns'][i] for i in range(6) if b[2][i]==b[3][i]]
    assert len(repeats)==6 and all(a[2][i]!=a[3][i] for i in range(6))
    assert all(all(row) for row in fit[:3]) and not any(fit[3])
    intervals=[]
    for i in range(4):
        lo=max(gaps[i])-D('.1')
        hi=min(gaps[i])+D('.1')
        intervals.append([rd(lo,1),rd(hi,1)] if lo<=hi else [])
    assert intervals[-1]==[]
    income_counts=d['tableS4']['annual_income']
    chronic=d['tableS4']['chronic_disease']
    ns=d['tableS4']['cohort_sizes']; incomes=d['tableS4']['annual_income_percentage']; n=ns[0]
    last_percentage=D(incomes[0][-1])
    allowed=[k for k in range(n+1) if rd(100*D(k)/n,1)==str(last_percentage)]
    exact_if_sum_closes=n-sum(income_counts[0][:-1])
    assert exact_if_sum_closes==2178 and exact_if_sum_closes in allowed
    deng={'repeated_BIC_columns':repeats,'AIC_last_row_minus_previous':[rd(x-y,1) for x,y in zip(a[3],a[2])],'printed_BIC_minus_AIC':[[rd(x,1) for x in row] for row in gaps],'BIC_minus_AIC_gap_from_N_38950_and_k_155':rd(g_fit,6),'cells_compatible_with_gap_by_row':[sum(row) for row in fit],'common_gap_interval_by_row_allowing_printed_precision':intervals,'rounded_sums_compatible':{k:[abs(sum(row)-D(pub))<=D('.35') for row,pub in zip(arr,t[k+'_printed_sum'])] for k,arr in [('AIC',a),('BIC',b)]},'S4_annual_income_count_sums':[sum(x) for x in income_counts],'S4_chronic_count_sums':[sum(x) for x in chronic],'S4_expected_group_sizes':ns,'S4_last_income_cell_recalculated_pct_from_printed_count':rd(100*D(income_counts[0][-1])/n,1),'S4_last_income_cell_count_if_others_and_total_fixed':exact_if_sum_closes}
    bb=m['blue_book_refs']
    bb_result={'Jung_change_excess_hazard_pct':rd(100*(D(bb['Jung_end_minus_baseline']['hr'][0])-1),0),'Jung_baseline_excess_hazard_pct':rd(100*(D(bb['Jung_baseline']['hr'][0])-1),0),'Ma_HR_CI_at_two_decimal_places':[rd(D(x)) for x in bb['Ma_CLHLS']['hr']],'Yao_group_n_sum':bb['Yao_CCAA']['n_intervention']+bb['Yao_CCAA']['n_comparison']}
    return {'WHIMS':wh,'NO2':no2,'blue_book_controls':bb_result,'Jung':jung,'Deng':deng}

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--check', action='store_true')
    args=ap.parse_args()
    result=json.dumps(calculate(json.loads((HERE/'inputs.json').read_text())),ensure_ascii=False,indent=2,sort_keys=True)+'\n'
    if args.check:
        assert (HERE/'results.json').read_text()==result
        print('PASS: stored computational results match.')
    else:
        print(result,end='')
