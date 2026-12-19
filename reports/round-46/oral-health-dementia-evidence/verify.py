#!/usr/bin/env python3
import argparse
import json
import math
from decimal import Decimal as D, ROUND_HALF_UP, ROUND_CEILING
from pathlib import Path

HOME=Path(__file__).resolve().parent
Z=1.95996398454

def rounded(x,p=2):
    return float(D(str(x)).quantize(D(10)**-p,rounding=ROUND_HALF_UP))

def ci(mu,se):
    return [math.exp(mu+k*Z*se) for k in (0,-1,1)]

def guo(rows):
    st=[]
    for _,a,n,c,m in rows:
        b=n-a
        d=m-c
        if min(a,b,c,d)==0: a,b,c,d=[x+.5 for x in (a,b,c,d)]
        total=a+b+c+d
        st.append((math.log(a*d/(b*c)),1/a+1/b+1/c+1/d,a*d/total,b*c/total))
    mh_log=math.log(sum(x[2] for x in st)/sum(x[3] for x in st))
    iv=[1/s[1] for s in st]
    Q=sum((s[0]-mh_log)**2*w for s,w in zip(st,iv))
    df=len(rows)-1
    tau=max(0,(Q-df)/(sum(iv)-sum(x*x for x in iv)/sum(iv)))
    w=[1/(s[1]+tau) for s in st]
    mu=sum(s[0]*wi for s,wi in zip(st,w))/sum(w)
    return {'pooled_OR_Wald95CI':ci(mu,math.sqrt(1/sum(w))), 'Q_MH':Q,'df':df,'I2_percent':100*max(0,(Q-df)/Q),'DL_tau2':tau,'domains':len(rows),'dementia_N':sum(r[2] for r in rows),'comparison_N':sum(r[4] for r in rows),'weights_percent':{r[0]:100*wi/sum(w) for r,wi in zip(rows,w)}}

def inverse_variance_meta(downstream, replacement=None):
    rows=[]
    for l,o,u in downstream:
        if replacement and l==replacement[0]:
            o,u=replacement[1:]
        lo,hi=u
        rows.append((math.log(o),(math.log(hi)-math.log(lo))/(2*Z)))
    w=[1/s**2 for _,s in rows]
    mu=sum(m*wi for (m,_),wi in zip(rows,w))/sum(w)
    q=sum((m-mu)**2*wi for (m,_),wi in zip(rows,w))
    df=len(rows)-1
    tau2=max(0,(q-df)/(sum(w)-sum(x*x for x in w)/sum(w)))
    ww=[1/(s**2+tau2) for _,s in rows]
    r_mu=sum(m*wi for (m,_),wi in zip(rows,ww))/sum(ww)
    return {'pooled_OR_Wald95CI':ci(r_mu,math.sqrt(1/sum(ww))),'Q':q,'I2_percent':100*max(0,(q-df)/q),'DL_tau2':tau2}

def luo(m):
    counts=m['table2_normal_mci_dementia']
    normal,mci,dementia=map(sum,zip(*counts))
    known=(normal,mci,dementia)
    out={'table2_group_totals':known,'N':sum(known)}
    for z in ['dementia','mci']:
        j=2 if z=='dementia' else 1
        ref_controls,a0=counts[0][0],counts[0][j]
        these=[]
        for g,ct,triple in zip(m['tooth_loss_group'][1:],counts[1:],m[f'table3_model1_{z}_OR_CI']):
            controls,cases=ct[0],ct[j]
            orr=cases*ref_controls/(a0*controls)
            res=ci(math.log(orr),math.sqrt(1/cases+1/controls+1/a0+1/ref_controls))
            o,l,u=triple
            implicit=(cases/controls/o)
            implicit_lo=(cases/controls/(o+0.005))
            implicit_hi=(cases/controls/(o-0.005))
            b=(math.log(u)-math.log(l))/(2*Z)
            b_upper=(math.log(u+0.005)-math.log(l-0.005))/(2*Z)
            floor=math.sqrt(1/cases+1/controls)
            floor_for_any_other_ref=math.sqrt(1/cases+1/controls+1/(known[j]-cases)+1/(known[0]-controls))
            these.append({'tooth_loss':g,'table2_crude':res,'table3_printed':triple,'SE_from_print':b,'adverse_print_rounding_max_SE':b_upper,'SE_floor_without_ref':floor,'SE_floor_any_other_raw_ref':floor_for_any_other_ref,'implicit_reference_odds':implicit,'implicit_reference_odds_rounding_interval':[implicit_lo,implicit_hi]})
        out[z]={'table2_reference_odds':a0/ref_controls,'table2_prevalence_in_highest_vs_lowest_all_subjects':[counts[-1][j]/sum(counts[-1]),counts[0][j]/sum(counts[0])], 'model1_audit':these,'intersection_implicit_reference_odds':[max(i['implicit_reference_odds_rounding_interval'][0] for i in these),min(i['implicit_reference_odds_rounding_interval'][1] for i in these)]}
    return out

def transpose_add(a,b):
    return [x+y for x,y in zip(a,b)]

def main(d):
    l=luo(d['Luo_Shanghai_Aging_2015'])
    x=d['Xu_CLHLS_2021']
    entries=sum(x['figure1_entry_waves'])
    ex1=sum(x['figure1_early_exclusion'])
    ex2=sum(x['figure1_later_exclusion'])
    n=entries-ex1-ex2
    j=sum(x['figure1_2_through_7_visits'])
    result={'Luo':l,'Xu':{
        'figure1_initial_total':entries,'exclusions_early':ex1,'exclusions_late':ex2,
        'flow_final':n,'table1_exposure_group_total':sum(x['table1_exposure_groups']),
        'sum_exclusive_as_2_to_7_visits':j,'exclusive_excess':j-n,
        'if_second_visit_is_cumulative_number_baseline_without_second':n-x['figure1_2_through_7_visits'][0],
        'mci_fraction_at_any_followup':x['cases']/n,
        'single_value_fix_candidates_subject_counts_only':[[k+2,x['figure1_2_through_7_visits'][k]-(j-n)] for k,v in enumerate(x['figure1_2_through_7_visits']) if v>=j-n]}}
    y=d['Yoo_NHIS_2023']; yn=y['n']; 
    margins={k:list(map(sum, zip(*v))) for k,v in y['table2_cause_events_rows'].items()}
    c=[sum(r[i] for r in y['table3_joint_states_N_allcause_AD_VaD']) for i in range(4)]
    p=[100*v/yn for v in c[1:]]
    plow,phigh=(D(str(y['article_text_event_percentages'][1]))+v for v in (D("-.005"),D(".005")))
    f=lambda q:int((q*yn/100).to_integral_value(rounding=ROUND_CEILING))
    m1=[t-(n0+n1) for t,n0,n1 in y['table1_missing_teeth_whole_PDno_PDyes']]
    m3=[t-(n0+n1) for t,n0,n1 in y['table3_missing_teeth_whole_PDno_PDyes']]
    jc=y['table3_joint_states_N_allcause_AD_VaD']
    result['Yoo']={'Table2_margins':margins,'Table3_hygiene_margins':c,'event_percentages':p,
     'table3_reproduces_table2_cleaning': [transpose_add(jc[0],jc[1]),transpose_add(jc[2],jc[3])]==y['table2_cause_events_rows']['cleaning_no_yes_marginal'],
     'table3_reproduces_table2_brushing': [transpose_add(jc[0],jc[2]),transpose_add(jc[1],jc[3])]==y['table2_cause_events_rows']['brush_0to1_2plus_marginal'],
     'body_ad_percent_compatible_with_full_N_event_counts':[f(plow),f(phigh)-1],
     'Table1_total_minus_stratified_margins':m1,'Table3_total_minus_stratified_margins':m3,
     'table2_single_mix_decreases_percent':[100*(1-v[0]) for v in y['table2_single_terms_allcause_clean_brush']],
     'table3_joint_vs_both_low_decreases_percent':[100*(1-v[0]) for v in y['table3_joint_state_allcause_HR']]}
    rows=d['Guo_2021_fig4']
    result['Guo']={'all':guo(rows),'moderate_severe_only':guo(rows[3:]),'without_Lee':guo(rows[1:]),'without_Zhu_conference_abstract':guo([r for r in rows if r[0]!='Zhu']),'without_Lee_and_de_Oliveira':guo([r for r in rows if r[0] not in {'Lee','de Oliveira'}])}
    cognitive=d['Guo_2021_fig3']
    result['Guo_fig3']={'broad_cognitive_impairment':guo(cognitive),'MCI_only':guo(cognitive[2:]),'broad_without_Zhu':guo(cognitive[:-1]),'MCI_without_Zhu':guo(cognitive[2:-1])}
    t=d['Tao_WCJS_2022']; a=t['severity_groups_cases_controls']
    col=list(map(sum,zip(*a))); row=list(map(sum,a)); N=sum(row)
    chi=sum((v-ni*nj/N)**2/(ni*nj/N) for rr,ni in zip(a,row) for v,nj in zip(rr,col))
    result['Tao']={'pearson_chi_squared':chi,'p_two_degrees_df':math.exp(-chi/2),
     'sum_PD_bands':list(map(sum,t['table2_PD_bands_CI_HC'])),'sum_AL_bands':list(map(sum,t['table2_AL_bands_CI_HC'])),
     'three_rounded_percentages_sum_max_if_partition':100+3*.005}
    if 'Fang_2018_fig2_cross_sectional' in d:
        rr=d['Fang_2018_fig2_cross_sectional']; est=l['dementia']['model1_audit'][-1]['table2_crude']
        result['Fang']={'cross_sectional_as_printed':inverse_variance_meta(rr),'cross_sectional_sensitivity_replacing_only_Luo':inverse_variance_meta(rr,('Luo',est[0],est[1:]))}
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--check',action='store_true')
    a=p.parse_args(); r=main(json.loads((HOME/'inputs.json').read_text()))
    assert r['Luo']['table2_group_totals']==(2389,554,120)
    assert r['Luo']['N']==3063
    for label,vals in [('dementia',[1.17,1.65,7]),('mci',[1.40,1.63,2.09])]:
        assert [rounded(x['table2_crude'][0]) for x in r['Luo'][label]['model1_audit']]==vals
        assert all(x['SE_floor_any_other_raw_ref']>x['adverse_print_rounding_max_SE'] for x in r['Luo'][label]['model1_audit'])
    assert r['Xu']['flow_final']==r['Xu']['table1_exposure_group_total']==11862
    assert r['Xu']['exclusive_excess']==809
    assert r['Xu']['if_second_visit_is_cumulative_number_baseline_without_second']==4976
    assert all(x==[2555618,48231,22802,4166] for x in r['Yoo']['Table2_margins'].values())
    assert [rounded(x) for x in r['Yoo']['event_percentages']]==[1.89,.89,.16]
    assert r['Yoo']['table3_reproduces_table2_brushing'] and r['Yoo']['table3_reproduces_table2_cleaning']
    assert r['Yoo']['Table1_total_minus_stratified_margins']==[0,0,8638,-8638]
    assert r['Yoo']['Table3_total_minus_stratified_margins']==[0]*4
    for g,x in [('all',[1.59,.92,2.76]),('moderate_severe_only',[2.13,1.25,3.64]),('without_Lee_and_de_Oliveira',[1.48,1.13,1.94])]:
        assert [rounded(v) for v in r['Guo'][g]['pooled_OR_Wald95CI']]==x
    assert [rounded(v) for v in r['Guo_fig3']['broad_cognitive_impairment']['pooled_OR_Wald95CI']]==[1.77,1.31,2.38]
    assert [rounded(v) for v in r['Guo_fig3']['MCI_only']['pooled_OR_Wald95CI']]==[1.69,1.20,2.40]
    assert [rounded(v) for v in r['Fang']['cross_sectional_as_printed']['pooled_OR_Wald95CI']]==[3.76,2.37,5.98]
    assert [rounded(v) for v in r['Fang']['cross_sectional_sensitivity_replacing_only_Luo']['pooled_OR_Wald95CI']]==[4.19,2.44,7.21]
    assert rounded(r['Tao']['pearson_chi_squared'],3)==13.309
    assert all(x>r['Tao']['three_rounded_percentages_sum_max_if_partition'] for x in r['Tao']['sum_PD_bands'])
    dump=json.dumps(r,ensure_ascii=False,indent=2,sort_keys=True)+'\n'
    if a.check:
        assert (HOME/'results.json').read_text()==dump
        print('PASS: raw cell reconstruction, claimed rounding limits, cohort margins and three meta-analysis fixtures')
    else: print(dump,end='')
