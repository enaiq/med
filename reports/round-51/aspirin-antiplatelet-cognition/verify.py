#!/usr/bin/env python3
"""Recompute published clinical aggregates and deterministic consistency bounds."""
from pathlib import Path
from json import loads, dumps
from math import sqrt, exp, erfc, comb, log, prod
from decimal import Decimal, ROUND_HALF_UP
from itertools import product
D=loads(Path(__file__).with_name('inputs.json').read_text())
M=D['guo']; C,T=M['group_counts_case_control']
case=M['case_margins']; cl=M['control_margins_lower']; ch=M['control_margins_upper']
missing=T-(cl[3]+M['aspirin_control_observed_no'])
def f(v): return round(float(v),9)
def pearson(a,b,c,d):
    return (a+b+c+d)*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
def fisher(a,b,c,d):
    n=a+b+c+d
    m=a+b; k=a+c; den=comb(n,m)
    w=lambda z:comb(k,z)*comb(n-k,m-z)
    vals=[w(z) for z in range(max(0,m-(n-k)),min(k,m)+1)]
    return sum(v for v in vals if v<=w(a))/den
def una(i,a,c,control_missing=0):
    b=C-a; d=T-control_missing-c
    p=pearson(a,b,c,d)
    return dict(group_observed=[a+b,c+d],case_exposed=a,control_exposed=c,
     unpaired_OR=f(a*d/(b*c)),pearson=f(p),pearson_p=f(erfc(sqrt(p/2))),
     Fisher_exact_two_sided=f(fisher(a,b,c,d)),published_chisq=M['reported_chisq'][i])
univ=dict()
for i,a,b in zip(['M','B','H','S'],case,cl):
    univ[i]=una(i,a,b,missing if i=='S' else 0)
assert round(univ['S']['pearson'],3)==14.974
all_complete=[una('S',case[3],t) for t in range(cl[3],ch[3]+1)]
assert all(round(t['pearson'],3)!=14.974 for t in all_complete)
def bound(groups):
    a,b=groups; return sqrt(4*(a+b)/(a*b))
se_cap={k:f(bound([p+q,C+T-p-q])) for k,p,q in zip(['M','B','H','S_lower_margin_full_population'],case,cl)}
se_cap['S_complete_case']=f(bound([104,43]))
logit={}
for k,(b,se,w,p,OR,ci) in M['regression_rows_beta_se_wald_p_or_ci'].items():
    logit[k]=dict(beta=b,se=se,Wald_printed=w,Wald_recomputed=f((b/se)**2),
        Wald_P_from_printed=f(erfc(sqrt(w/2))),Wald_P_from_coeff_and_SE=f(erfc(abs(b/se)/sqrt(2))),
        OR_printed=OR,exp_beta=float(f"{exp(b):.9g}"),CI_printed=ci,
        std_Wald_CI_from_coeff_and_SE=[float(f"{exp(b+t*se):.9g}") for t in [-1.96,1.96]],
        wald_q_range_allowing_coeff_and_SE_rounding=[f(((abs(b)-.0005)/(se+.0005))**2),f(((abs(b)+.0005)/(se-.0005))**2)])
assert M['regression_rows_beta_se_wald_p_or_ci']['M'][1]+.0005<se_cap['M']
def integer_rates(target,limit,only=None):
    r=Decimal(str(target))
    return [[k,n] for n in ([only] if only else range(1,limit+1)) for k in range(n+1)
      if (Decimal(100*k)/n).quantize(Decimal('.01'),rounding=ROUND_HALF_UP)==r]
sens,spec=M['reported_threshold_balanced_metrics_pct']
rates=dict(sensitivity_exact_denominator=integer_rates(sens,C,C),
     specificity_exact_denominator=integer_rates(spec,T,T),
     sensitivity_any_positive_denominator_in_small_sample=integer_rates(sens,C),
     specificity_any_denominator_up_to_full_N=integer_rates(spec,C+T))
assert rates==dict(sensitivity_exact_denominator=[],specificity_exact_denominator=[],
     sensitivity_any_positive_denominator_in_small_sample=[[77,81]],specificity_any_denominator_up_to_full_N=[])
W=M['roc_coefficients_scaled_1000']; cutoff=M['proof_threshold_scaled_1000']
score=lambda x:sum(a*b for a,b in zip(W,x))
rows=[]
for x in product([0,1],repeat=4):
    m,b,h,s=x; u=score(x); lb=b+h+s-m-1
    g=int(u>=cutoff)
    assert 2*g>=lb
    if u>cutoff: assert h==1
    for direction in product([-1,1],repeat=4):
        # All 16 score ranks remain fixed when every beta varies by up to 0.0005.
        def pert(z): return 2*score(z)+sum(d*v for d,v in zip(direction,z))
        rank_ref=sorted(product([0,1],repeat=4),key=score)
        assert rank_ref==sorted(rank_ref,key=pert)
    rows.append(dict(M=m,B=b,H=h,S=s,score_x1000=u,at_or_above_proof_cutoff=g,two_times_pointwise_FPR_certificate=lb))
full_fp=-(T+cl[0])+sum(cl[1:])
fp_all=(full_fp+1)//2
nc=T-missing
fp_complete=(nc*-1-cl[0]+(cl[1]-missing)+(cl[2]-missing)+cl[3]+1)//2
top_case=case[1]+case[2]+case[3]+(C-case[0])-3*C
roc=dict(certificate_rows=sorted(rows,key=lambda z:z['score_x1000']),
    unweighted_case_high_score_max_TP=case[2], max_sensitivity_at_high_score_cutoff_pct=f(100*case[2]/C),
    all_50_control_low_cutoff_min_FP=fp_all,max_specificity_at_low_cutoff_full_controls_pct=f(100*(T-fp_all)/T),
    observed_45_control_low_cutoff_min_FP=fp_complete,max_specificity_at_low_cutoff_45_controls_pct=f(100*(nc-fp_complete)/nc),
    highest_score_cell_minimum_case_count=top_case,
    low_score_is_positive_max_sensitivity_unless_everyone_positive_pct=f(100*(C-top_case)/C),
    rates=rates)
assert (fp_all,fp_complete,top_case)==(6,4,33)
def t_tail_even_df(tv,df):
    # Student T: two-sided tail I_{df/(df+t^2)}(df/2, 1/2), even df.
    z=abs(tv)/sqrt(df+tv*tv)
    # equivalent recurrence for the cosine power integral
    # ∫cos^mθ dθ over [θ,π/2], m=df-1; normalized by integral over [0,π/2].
    u=1-z*z
    tail=1-z; whole=1.
    for k in range(3,df,2):
        tail=(k-1)/k*tail-z*u**((k-1)/2)/k
        whole=(k-1)/k*whole
    return tail/whole
rehab={}
for k,(m1,s1,m2,s2,tp,pp) in M['rehab_score_means_and_sds'].items():
    n=51
    t=abs(m2-m1)/sqrt((s1*s1+s2*s2)/n)
    pool_t=f(t)
    rehab[k]=dict(t_reported=tp,t_rebuilt_equal_n=pool_t,reported_P=pp,
       standard_two_sided_p_given_reported_t_df100=f(t_tail_even_df(tp,100)),
       asymptotic_two_sided_p_from_reported_t=f(erfc(tp/sqrt(2))))
assert abs(rehab['moca_after']['standard_two_sided_p_given_reported_t_df100']-0.013568826)<1e-8
P=D['pan']
PAN=dict(chd_count=sum(P['baseline_CAD_cases_controls']),chd_pct=f(100*sum(P['baseline_CAD_cases_controls'])/sum(P['cases_controls'])),
    clopidogrel_unpaired_marginal_OR_only=f(63*53/(68*78)),
    matched_display_comparison={k:dict(results_text=a,figure2=b,same=(a==b),supplement=c,figure_matches_supplement=(b==c if c else None))
      for k,a,b,c in P['main_and_sensitivity_or_ci_p']},subtypes=P['clopidogrel_subtype_supplement_or_ci_p'])
AS=D['aspree']; AC=AS['counts_aspirin_placebo']; ARM=AS['randomized_arms']
AT=[[AC[key][j] for key in ('adjudicated_dementia','protocol_MCI','dementia_triggers')] for j in range(2)]
assert all(a+b==t for a,b,t in AT)
assert [sum(AC[k][j] for k in ['primary_first_death','primary_first_dementia','primary_first_disability']) for j in range(2)]==AC['primary_composite']

asp=dict(arm_totals=ARM,N_difference=sum(ARM)-AS['rehab_published_N'],
  omitted_scheduled_visits=sorted(set(AS['visits_trial'])-set(AS['visits_published'])),
  trial_and_translated_N=[sum(ARM),AS['rehab_published_N']],
  arithmetic_positive_controls=AT,counts=AC)
A=D['adapt']; ad=A['table2_2011_AD']; de=A['table2_2011_death']; co=A['table2_2011_AD_or_death_printed']; Y=A['table2_2011_person_years']
maximum=[a+b for a,b in zip(ad,de)]
imposs=[t-s for t,s in zip(co,maximum)]
assert imposs==[8,5,9]
assert [sum(v) for v in zip(*A['table2_2011_incident_after_exclusions_AD_phases'])]==A['table2_2011_incident_after_exclusions_total']
assert [a+b for a,b in zip(ad,A['table2_2013_adaptfs_additional_AD'])]==A['table2_2013_total_AD']
ad2013=A['table2_2013_ADAPT_death']
adapt=dict(AD_deaths_sum_maximum=maximum,excess_of_printed_union=imposs,
  implicit_impossible_intersection=[-x for x in imposs],
  crude_cumulative_printed_composite_rate_if_same_person_years=[f(a/b) for a,b in zip(co,Y)],
  AD_plus_death_component_rate_max_if_same_person_years=[f(a/b) for a,b in zip(maximum,Y)],
  later_ADAPT_death_counts=ad2013,
  hypothetical_intersection_if_mix_2013_deaths_with_2011_composite=[a+b-u for a,b,u in zip(ad,ad2013,co)],
  registry_entry_minus_randomized_count=A['trial_record_enrollment_printed']-sum(A['randomized_2007_nap_cele_placebo']),
  extended_total_AD_positive_control=sum(A['table2_2013_total_AD']))
L=D['li']
def DL(rows):
    a=[log(z[2]) for z in rows]
    s=[log(z[4]/z[3])/3.92 for z in rows]
    w=[1/(v*v) for v in s]
    mean=lambda ww:sum(y*v for y,v in zip(a,ww))/sum(ww)
    q=sum(v*(y-mean(w))**2 for y,v in zip(a,w))
    df=len(rows)-1
    tau2=max(0,(q-df)/(sum(w)-sum(v*v for v in w)/sum(w)))
    ww=[1/(u*u+tau2) for u in s]
    mu=mean(ww); sem=sqrt(1/sum(ww))
    return dict(es_CI=[f(exp(mu+t*sem)) for t in (0,-1.96,1.96)],Q=f(q),df=df,
       tau2=f(tau2),I2=f(max(0,1-df/q)))

allrows=L['figure3_rows_name_endpoint_es_lower_upper_weight_pct']
perstudy={k for k,*v in allrows}
es=[z for z in allrows if z[0]=='Chang' and z[1]=='Dementia'][0]
z=L['chang_table2_event_counts_no_aspirin_regular_aspirin']
assert [a+b for a,b in zip(z['AD'],z['non_AD'])]==z['Dementia']
bydose=L['chang_table2_event_counts_by_group_all_AD_nonAD']
assert all(a==b+c for _,a,b,c in bydose)
assert [sum(t[j] for t in bydose[2:]) for j in (1,2,3)]==bydose[1][1:]
assert L['figure2_chang_any_dose']==L['chang_table2_adjusted_hr_CIs_by_dose_all_dementia'][0][1:]
assert all(es[2:5]!=t[1:] for t in L['chang_table2_adjusted_hr_CIs_by_dose_all_dementia'])
li=dict(paper_count=len(perstudy),forest_rows=len(allrows),
     source_case_counts=z,source_nested_case_counts_by_dose=bydose,
     repeated_source_weight_pct=f(sum(z[-1] for z in allrows if z[0] in ('Chang','Nilsson'))),
     secondary_rows_weight_pct=f(sum(z[-1] for z in allrows if z[1]=='AD')),
     Chang_dementia_ci_inferred_log_SE=f(log(es[4]/es[3])/3.92),
     Chang_dementia_ci_log_SE_at_favorable_rounding=f(log((es[4]+.005)/(es[3]-.005))/3.92),
     Chang_standard_unweighted_binary_Cox_log_SE_information_lower_bound=f(2/sqrt(sum(z['Dementia']))),
     displayed_all_rows_DL=DL(allrows),
     one_estimate_per_paper_dementia_priority_keep_ambiguous_Chang=DL([z for z in allrows if z[1]!='AD']),
     omit_Chang_and_drop_nested_Nilsson_AD=DL([z for z in allrows if z[1]!='AD' and z[0]!='Chang']),
     separate_allcause_only_keep_ambiguous_Chang=DL([z for z in allrows if z[1]=='Dementia']))
print(dumps(dict(guo=dict(logit=logit,logit_lower_bound_SE=se_cap,roc=roc,
       univariate=univ,missing_aspirin_controls=missing,
       unimputed_vs_all_50_scenarios=all_complete,rehab_t=rehab),
    pan=PAN,aspree=asp,adapt=adapt,li_systematic_review=li),ensure_ascii=False,indent=2,sort_keys=True))
