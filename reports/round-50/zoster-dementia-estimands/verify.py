#!/usr/bin/env python3
"""Recalculate public table summaries; no individual-level data."""
import json, math
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
d=json.loads(Path(__file__).with_name('inputs.json').read_text())

def shown(x):
    return str(x.quantize(Decimal('0.0001'), rounding=ROUND_HALF_UP))
def calc(a,b,c,e):
    p=Decimal(a)/(a+b)
    q=Decimal(c)/(c+e)
    return p/q,q-p
def fmt(x):
    return round(float(x),9)

h={}
for label,a,b,c,e,prr,parr in d['harris_table_2_counts_and_table_3_rr_arr']:
    rr,arr=calc(a,b,c,e)
    h[label]={'vaccinated_n':a+b,'control_n':c+e,
       'point_rr_rebuilt':fmt(rr),'signed_arr_rebuilt':fmt(arr),
       'point_rr_printed':prr,'arr_printed':parr,
       'rr_exact_rounding':shown(rr)==prr,'signed_arr_exact_rounding':shown(arr)==parr,
       'unsigned_arr_exact_rounding':shown(abs(arr))==parr,
       'rr_delta_printed_minus_rebuilt':fmt(Decimal(prr)-rr),
       'arr_delta_printed_minus_rebuilt':fmt(Decimal(parr)-arr)}
assert {k:v['control_n']-v['vaccinated_n'] for k,v in h.items() if v['control_n']!=v['vaccinated_n']}=={'tdap_td_tt':180}
name,a,b,c,e,prr,parr=next(z for z in d['harris_table_2_counts_and_table_3_rr_arr'] if z[0]=='zvl_only')
alternatives=[j for j in range(1,c+e+1)
    if tuple(shown(s) for s in calc(a,b,j,c+e-j))==(prr,parr)]
assert alternatives==[16495,16496]
assert all(h['rzv_ge1'][k] for k in ('rr_exact_rounding','signed_arr_exact_rounding'))
assert {k for k,v in h.items() if abs(v['rr_delta_printed_minus_rebuilt'])>.001}=={
    'tdap_td_tt','tdap_only','zvl_only','pneum_any'}

def dl(rows):
    y=[math.log(t[1]) for t in rows]
    se=[math.log(t[3]/t[2])/3.92 for t in rows]
    w=[s**-2 for s in se]
    def wt(w):
        return sum(v*z for v,z in zip(y,w))/sum(w)
    b=wt(w)
    q=sum(z*(v-b)**2 for v,z in zip(y,w)); df=len(y)-1
    i2=max(0,1-df/q)
    tau2=max(0,(q-df)/(sum(w)-sum(i*i for i in w)/sum(w)))
    wr=[1/(s*s+tau2) for s in se]
    b=wt(wr); sigma=sum(wr)**-.5
    return dict(rows=len(y),q=fmt(q),df=df,I2=fmt(i2),tau2=fmt(tau2),
                rr_ci=[fmt(math.exp(b+t*sigma)) for t in (0,-1.96,1.96)])
m=d['marra_figure5_rr_lower_upper_weight_pct']
unover=[t for t in m if not t[0].startswith('Wiemken')]
single=[t for t in unover if not t[0].startswith('Harris')]+[
    ['Harris_combined',*d['harris_combined_rr_CI_once'],None]]
t=d['taquet']
q=t['control_km_6y_visual_conservative_upper']
rho=t['table1_RMTL'][0]
taquet={'relative_reduction_RMTL_pct':fmt((1-rho)*100),
    'relative_gain_RMST_bound_pct_with_rr_point_print_uncertainty':
        fmt((1-(rho-.005))*q/(1-q)*100),
    'cohort_mean_day_gain_bound_if_scaled_value_rounds_nearest_day':
        fmt((t['table1_scaled_days'][0]+.5)*q),
    'CI_lower_table_minus_prose':fmt(t['table1_RMTL'][1]-t['results_RMTL'][1]),
    'scaled_CI_upper_days_table_minus_prose':t['table1_scaled_days'][2]-t['results_scaled_days'][2]}
osf=t['osf_primary']
L0,L1=osf['integral_time_lost_control'],osf['integral_time_lost_later']
start,end=osf['km_t']
day_gain=L0-L1
assert abs(day_gain-osf['difference_days'][0])<1e-8
assert abs(L1/L0-osf['rr'][0])<1e-8
scaled=[fmt(v/osf['km_control_end']) for v in osf['difference_days']]
assert [round(v) for v in scaled]==t['table1_scaled_days']
m_osf={'KM_control_end_pct':fmt(osf['km_control_end']*100),
    'KM_later_end_pct':fmt(osf['km_later_end']*100),
    'control_RMST_on_PDF_plot_window_days':fmt(end-start-L0),
    'later_RMST_on_PDF_plot_window_days':fmt(end-start-L1),
    'relative_RMST_gain_on_PDF_plot_window_pct':fmt(day_gain/(end-start-L0)*100),
    'scaled_difference_and_CI_days':scaled,
    'published_RMTL_ratio_size_and_CI_calibrated_from_OSF':[round(v,2) for v in osf['rr']]}
assert m_osf['published_RMTL_ratio_size_and_CI_calibrated_from_OSF']==t['table1_RMTL']
n=t['CEM_pairs_table1']
hdraw=[1,1,4,4]
uniq_expected=-math.expm1(n*math.log1p(-1/n))
taquet['OSF_main_PSM']=m_osf
taquet['separate_OSF_CEM_script']={
    'CEM_pairs_as_printed':n,'retained_distinct_fraction_expected_under_membership':fmt(uniq_expected),
    'retained_distinct_pairs_expected_under_membership':fmt(n*uniq_expected),
    'toy_draw':hdraw,'toy_membership_result':[i for i in range(1,5) if i in hdraw],
    'toy_standard_bootstrap_multiplicity':[hdraw.count(i) for i in range(1,5)]}
p=d['pomirchy']
assert fmt(p['predicted_eligible_ineligible_pct'][0]-p['predicted_eligible_ineligible_pct'][1])==p['rd_eligible_risk_pp'][0]
out=dict(harris=h,zvl_hypothetical_control_case_count_keep_both_N_and_vaccinated_cases=alternatives,
    marra=dict(rows=len(m),displayed_row_weight_sum_pct=fmt(sum(t[4] for t in m)),
      harris_weight_sum_pct=fmt(sum(t[4] for t in m if t[0].startswith('Harris'))),
      dl_illustrative_from_rounded_all=dl(m),
      dl_illustrative_drop_Wiemken=dl(unover),
      dl_illustrative_drop_Wiemken_use_Harris_once=dl(single)),
    taquet=taquet,pomirchy=p,eyting=d['eyting'])
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
