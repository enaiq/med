#!/usr/bin/env python3
"""Recompute Figure 2 and translation checks from source-anchored tabulations."""
from pathlib import Path
import json
from math import erfc, exp, log, sqrt
from statistics import NormalDist

D=json.loads(Path(__file__).with_name('inputs.json').read_text())
F=D['yang_2020_figure_2']
T=D['lam_trial']
C=D['cai_2021_table_10']
Z975=NormalDist().inv_cdf(.975)

def close(a,b,tol):
    assert abs(a-b)<=tol, (a,b,tol)

def pooled(s1,s0,n1,n0):
    return sqrt(((n1-1)*s1*s1+(n0-1)*s0*s0)/(n1+n0-2))

def g_and_var(row):
    name,trial,m1,s1,n1,m0,s0,n0,w,printed,lo,hi=row
    n=n1+n0; J=1-3/(4*n-9)
    g=J*(m1-m0)/pooled(s1,s0,n1,n0)
    # RevMan-style Hedges' g: use total n in the SMD-squared term.
    v=n/(n1*n0)+g*g/(2*n)
    close(g,printed,.006)
    close(g-Z975*sqrt(v),lo,.007)
    close(g+Z975*sqrt(v),hi,.008)
    return [g,v]

def dl(data):
    inv=[1/v for g,v in data]
    fixed=sum(w*gv[0] for w,gv in zip(inv,data))/sum(inv)
    q=sum(w*(gv[0]-fixed)**2 for w,gv in zip(inv,data))
    df=len(data)-1
    c=sum(inv)-sum(w*w for w in inv)/sum(inv)
    t=max(0.,(q-df)/c) if c else 0.
    w=[1/(v+t) for g,v in data]
    p=sum(x*gv[0] for x,gv in zip(w,data))/sum(w)
    se=sqrt(1/sum(w))
    return dict(rows=len(data),smd=p,se=se,ci=[p-Z975*se,p+Z975*se],p=erfc(abs(p/se)/sqrt(2)),q=q,df=df,
        tau2=t,i2=max(0,100*(q-df)/q) if q else 0,relative_weights_percent=[x/sum(w)*100 for x in w])

rows=F['mmse_post_columns_mean_sd_n']
es={r[0]:g_and_var(r) for r in rows}
all_r=dl(list(es.values()))
printed=F['mmse_subtotal']
close(all_r['smd'],printed['smd'],.009)
close(all_r['ci'][0],printed['ci'][0],.008)
close(all_r['ci'][1],printed['ci'][1],.008)
close(all_r['q'],printed['q'],.35)
assert sum(r[4] for r in rows)==printed['exercise'] and sum(r[7] for r in rows)==printed['control']
# When all records are analysed as independent, the two visits contribute 54% of the MMSE subtotal.
printed_weight_share=(rows[1][8]+rows[2][8])/printed['total_weight']*100
rep_weight_share=sum(all_r['relative_weights_percent'][1:3])
# Exact analytic tails for df=4 and standard normal respectively, computed from printed statistics.
q_survival=exp(-printed['q']/2)*(1+printed['q']/2)
z_survival=erfc(printed['z']/sqrt(2))
assert round(q_survival,4)==printed['prose_p']
assert round(z_survival,2)==printed['effect_p']
by_time={}
for omit in ['Lam 2011','Lam 2012']:
    retained={k:v for k,v in es.items() if k!=omit}
    by_time[omit]=dl(list(retained.values()))
    by_time[omit]['endpoint_record_n']=sum(r[4]+r[7] for r in rows if r[0]!=omit)
# The displayed row weights use the across-outcome fit, not the separately fitted MMSE subgroup.
grand_rows=rows+F['other_scales_reverse_coded_tai_chi_vs_control_mean_sd_n']
grand=dl([g_and_var(r) for r in grand_rows])
grand_printed=F['grand_total_printed']
grand_n=sum(r[4]+r[7] for r in grand_rows)
assert grand_n==grand_printed['nominal_row_n']==2038
close(grand['smd'],grand_printed['smd'],.01)
close(grand['ci'][0],grand_printed['ci'][0],.015)
close(grand['ci'][1],grand_printed['ci'][1],.015)
grand_printed_lam_weight=sum(r[8] for r in grand_rows if r[1]=='Lam 05060501')
grand_recomputed_lam_weight=sum(w for r,w in zip(grand_rows,grand['relative_weights_percent']) if r[1]=='Lam 05060501')
close(grand_printed_lam_weight,grand_recomputed_lam_weight,.7)
earlier,later=T['figure_2_first_last_assessed']
join_bounds=[(max(0,a+b-n),min(a,b)) for a,b,n in zip(earlier,later,T['assigned_n'])]
overlap=[sum(x) for x in zip(*join_bounds)]
distinct_n_range=[printed['exercise']+printed['control']-o for o in reversed(overlap)]
assert overlap==[201,261] and distinct_n_range==[597,657]
for tag in ['adas_cog','cdr_sob']:
    assert sum(r[1]+r[2] for r in F[tag+'_rows'])==F[tag+'_subtotal'][0]==590

# Compare the Cai Cohen definition with the corresponding published HKMJ Table 2.
n=T['hkmj_table_2_printed_n']
(ti0,ti1),(ct0,ct1)=T['hkmj_table_2_mmse_arms_baseline_post']
numer=(ti1[0]-ct1[0])-(ti0[0]-ct0[0])
s_pre=pooled(ti0[1],ct0[1],*n)
s_post=pooled(ti1[1],ct1[1],*n)
r=T['hkmj_mmse_rounded_unit']/2
lower_sd=min(ti0[1],ti1[1],ct0[1],ct1[1])-r
upper_d=(numer+4*r)/lower_sd
narr=sum(r[1]+r[2] for r in C['rows'])
assert narr==C['displayed_participants']==835
assert upper_d < 0.55
cpl=[100*x/y for x,y in zip(T['primary_last_completers'],T['assigned_n'])]
# Only a positive control: reconstruct an unadjusted two-arm OR from the independently published LIFE event counts.
a,n1,c,n0=D['controls']['life_mci_or_dementia_counts']; odds=a*(n0-c)/(c*(n1-a))
se=sqrt(1/a+1/c+1/(n1-a)+1/(n0-c))
life_ci=[exp(log(odds)-Z975*se),exp(log(odds)+Z975*se)]
close(odds,D['controls']['life_published_or_ci'][0],.02)

mem=D['yang_2020_figure_3_memory']
m_lam=[sum(r[i] for r in mem['lam_rows']) for i in [1,2]]
m_tot=[m_lam[i]+sum(r[i] for r in mem['remaining_rows_n']) for i in [0,1]]
m_lam_share=sum(r[3] for r in mem['lam_rows'])
assert m_tot==mem['forest_arms_n']==[1050,1463]
assert sum(m_lam)==1770 and round(m_lam_share,1)==45.6
shao=D["shao_2024_figure_4"]
shao_share=sum(r[3] for r in shao["lam_rows_smd_ci_weight"])
assert round(shao_share,2)==42.15
out={
    "shao_figure_4_lam_printed_weight":shao_share,
    'yang_mmse_independent_rows_reconstruction':{'effects':es,'dl':all_r,'printed_lam_share_percent':printed_weight_share,'computed_lam_share_percent':rep_weight_share,'q_tail_from_19_06_df_4':q_survival,'effect_tail_from_z_2_42':z_survival,'two_lam_visit_rows_total_n':sum(r[4]+r[7] for r in rows if r[1]=='Lam 05060501'),'nominal_MMSE_total_n':sum(r[4]+r[7] for r in rows)},
    'yang_mmse_single_lam_visit_naive_sensitivity_omit_named_row':by_time,
    'yang_adas_and_cdr_number_of_distinct_trial_each':1,
    'yang_fig_2_combined_three_scales_independent_row_reproduction':{'dl':grand,'nominal_record_n':grand_n,'printed_lam_weight':grand_printed_lam_weight,'computed_lam_weight':grand_recomputed_lam_weight,'mmse_cross_visit_overlap_people_lower_upper':overlap,'mmse_distinct_people_lower_upper_if_other_trials_disjoint':distinct_n_range},

    'yang_figure_3_memory':{'lam_records':len(mem['lam_rows']),'lam_nominal_test_n':sum(m_lam),'all_nominal_test_n':sum(m_tot),'lam_weight_percent':m_lam_share,'prose_minus_figure_smd':mem['prose_smd_ci'][0]-mem['forest_smd_ci'][0]},
    'cai_lam':{'row_count':len(C['rows']),'row_n':narr,'upper_bound_distinct_trials_from_nine_rows':len(C['rows'])-1,'upper_bound_distinct_trials_from_four_3_to_4_session_rows':len(C['four_gc_effects_3_to_4_sessions'])-1,'mmse_numerator':numer,'using_baseline_sd':numer/s_pre,'using_followup_sd':numer/s_post,'worst_case_rounded_upper_d':upper_d,'main_trial_completion_pct':cpl,'main_trial_completion_gap_control_minus_tai_chi_pp':cpl[1]-cpl[0]},
    'fit_ad_raw_cycling_minus_stretching_change':{str(month):m1[0]-m0[0] for month,m1,m0,p in D['rehab_2025_fit_ad']['table_2_printed_change_and_dispersion']},
    'hunt_100_times_one_minus_aHR':{b:[100*(1-hi[0]) for hi in D['consensus_2026_tari'][b]] for b in ['persistent_fit_vs_unfit','improved_vs_unfit','per_met']},
    'life_crude_mci_or_dementia_or_and_wald_ci':[odds, *life_ci]
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
