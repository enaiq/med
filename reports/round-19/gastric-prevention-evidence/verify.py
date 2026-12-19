#!/usr/bin/env python3
import argparse
import hashlib
import json,math,re,subprocess
from pathlib import Path

HERE=Path(__file__).resolve().parent
J=json.loads((HERE/'source-values.json').read_text())
p=argparse.ArgumentParser()
p.add_argument('--raw-dir',type=Path)
arg=p.parse_args()

def verify_native(b):
    s=json.loads((HERE/'sources.json').read_text())
    for item in s:
        if 'file' in item:
            source=(b/item['file']).read_bytes()
            assert len(source)==item['bytes'] and hashlib.sha256(source).hexdigest()==item['sha256'],item['file']
    def pdft(f,p1,p2):
        return subprocess.check_output(['pdftotext','-layout','-f',str(p1),'-l',str(p2),str(b/f),'-']).decode()
    def kws(terms,text):
        assert all(k in text for k in terms),[k for k in terms if k not in text]
    pan=pdft('pan_supp.pdf',4,11)
    kws(['52,026','50,304','77,954','354','399','282','349','390','279','0.73 (0.55-0.98)','0.65 (0.46-0.93)','0.72 (0.47-1.10)','0.57 (0.33-0.98)','0.92 (0.78-1.08)','0.96 (0.75-1.23)','44,231','43,594'],pan)
    ford=pdft('ford_main.pdf',3,11)
    kws(['58,628','102,330 (52,026)','cluster size','assumed control risk','effective sample size'],ford.replace('\n',' '))
    wu=pdft('wu.pdf',7,11)
    kws(['(354)47,601','(399)47,647','95,248'],wu)
    h=(b/'zh-interp-alt.html').read_text()
    c=(b/'caca.html').read_text()
    kws(['58 628','0.64','56 606','228'],h)
    kws(['180284','35%','43%'],c)
    guide=pdft('cz-2022.pdf',11,11)
    kws(['2.6 万元','21 万元','42 例','77 岁'],guide)

if arg.raw_dir:verify_native(arg.raw_dir)
t=J['main_trial'];h=J['domestic_hong'];w=J['wu'];ca=J['caca'];a=t['young']
def div(at,nt,ac,nc):
    rr=(at/nt)/(ac/nc); se=math.sqrt(1/at-1/nt+1/ac-1/nc)
    return rr,[math.exp(math.log(rr)+z*se) for z in (-1.959963984540054,1.959963984540054)]
def dl(seq):
    vals=[(math.log((at/nt)/(ac/nc)),1/at-1/nt+1/ac-1/nc) for at,nt,ac,nc in seq]
    iv=[1/v for x,v in vals]; total=sum(iv)
    fe=sum(x*w for (x,v),w in zip(vals,iv))/total
    Q=sum(w*(x-fe)**2 for (x,v),w in zip(vals,iv))
    df=len(seq)-1
    tau2=max(0,(Q-df)/(total-sum(w*w for w in iv)/total))
    rw=[1/(v+tau2) for x,v in vals]
    rp=sum(x*w for (x,v),w in zip(vals,rw))/sum(rw)
    return {'rr_CI':[math.exp(rp)]+[math.exp(rp+z/math.sqrt(sum(rw))) for z in (-1.959963984540054,1.959963984540054)],'Q':Q,'tau_squared':tau2,'I2_pct':100*max(0,(Q-df)/Q)}
def nnt(rr, p0): return 1/((1-rr)*p0)

rN=t['assigned_positive_and_observed_negative'][:2]
n_c=t['completed_treatment']; ct=t['final_cases'][:2]
ne=[h['pan_forest_PDF_Ford'][i] for i in (1,3)]
assert t['initial_enrolled']-t['excluded_before_testing']-t['test_missing']==t['eligible']==sum(t['assigned_positive_and_observed_negative'])
assert sum(t['final_cases'])==1035 and sum(t['initial_cases'])==1018
assert n_c==[n-d-o for n,d,o in zip(rN,t['left_due_adverse_effect'],t['out_of_town'])]
assert n_c==[sum(x) for x in zip(t['negative_after_treatment'],t['positive_after_treatment'],t['no_second_test_among_completers'])]
assert n_c==h['pan_bracket_group_sizes'] and ct==h['pan_bracket_case_counts']
assert sum(w['pan_raw_arm_sizes'])==w['pan_raw_combined']
wu_rr,wu_ci=div(w['pan_events'][0],w['pan_raw_arm_sizes'][0],w['pan_events'][1],w['pan_raw_arm_sizes'][1])
assert [round(k,2) for k in [wu_rr]+wu_ci]==[0.89,0.77,1.02]
assert w['pan_raw_arm_sizes'][0]==n_c[0] and w['pan_raw_arm_sizes'][1]-n_c[1]==1173
rows=[tuple(r[1:5]) for r in h['table1']]
assert [sum(row[i] for row in rows) for i in range(4)]==h['meta_total']
assert rows[-1]==tuple(h['pan_forest_PDF_Ford'])
for name,ev,n,cv,m,r,nn in h['table1']:
    if nn is not None:
        assert round(nnt(r,cv/m))==nn, name
cv,m=h['meta_total'][2:]
nb=[nnt(r,cv/m) for r in h['pooled_RR_CI']]
assert [round(x) for x in nb]==h['primary_NNT_CI']
de=(sum(rN)/sum(t['village_counts'])-1)*.01+1
assert [round(n/de) for n in rN]==ne
expected_death=[round(k/de) for k in t['final_randomised_deaths']]
assert expected_death==h['pan_ford_death_effective']
Q=dl(rows)
assert [round(x,2) for x in Q['rr_CI']]==h['pooled_RR_CI'] and round(Q['I2_pct'])==35
assert [100-int(round(x[0]*100)) for x in [a['incidence_HR_CI'][1],a['mortality_HR_CI'][1]]]==ca['incidence_and_mortality_pct_reductions']
inc_rate=[x/y for x,y in zip(a['incidence_events'],a['incidence_person_years'])]
mor_rate=[x/y for x,y in zip(a['mortality_events'],a['mortality_person_years'])]
out={
  'trial':{
    'randomized_positive_n':sum(rN),'eligible_including_test_negative':t['eligible'],
    'incidence_total_initial_then_final':[sum(t['initial_cases']),sum(t['final_cases'])],
    'incident_case_post_lock_additions':[d-c for c,d in zip(t['initial_cases'],t['final_cases'])],
    'randomized_arm_cases_total':sum(ct),'completed_treatment_n':sum(n_c),
    'complete_without_missed_dose_n':sum(t['no_missed_doses']),
    'young_incidence_crude_rate_ratios_assignment_and_success':[k/inc_rate[0] for k in inc_rate[1:]],
    'young_mortality_crude_rate_ratios_assignment_and_success':[k/mor_rate[0] for k in mor_rate[1:]]
  },
  'meta':{
    'original_candidate_design_effect_icc_0_01':de,
    'randomized_group_implied_design_effects':[v/b for v,b in zip(rN,ne)],
    'complete_group_implied_design_effects':[v/b for v,b in zip(n_c,ne)],
    'randomized_N_divided_by_DE':[n/de for n in rN],
    'complete_N_divided_by_same_DE':[n/de for n in n_c],
    'randomized_events_divided_by_same_DE':[n/de for n in ct],
    'death_events_divided_by_same_DE':[n/de for n in t['final_randomised_deaths']],
    'other_seven_nominal_n':sum(h['meta_total'][1::2])-sum(ne),
    'n_total_effective':sum(h['meta_total'][1::2]),
    'n_total_nominal_if_full_itt':sum(h['meta_total'][1::2])-sum(ne)+sum(rN),
    'nnt_using_printed_rr_and_control_risk':nb,
    'pan_NNT_using_printed_RR_and_control_risk':nnt(h['table1'][-1][-2],rows[-1][2]/rows[-1][3]),
    'pan_NNT_using_direct_effective_counts':1/(rows[-1][2]/rows[-1][3]-rows[-1][0]/rows[-1][1]),
    'independent_inverse_variance_DL_crosscheck_effective_counts':Q,
    'sensitivity_naive_randomized_counts_without_cluster_adjustment':dl(rows[:-1]+[(ct[0],rN[0],ct[1],rN[1])]),
    'sensitivity_naive_completed_N_with_unfiltered_events_not_an_analysis_set':dl(rows[:-1]+[(ct[0],n_c[0],ct[1],n_c[1])])
  },
  'different_denominator_fingerprint':{
    'published_effective_counts_unadjusted_rr':div(*rows[-1]),
    'trial_randomized_counts_and_conventional_individual_count_CI':div(ct[0],rN[0],ct[1],rN[1]),
    'hong_brackets_counts_RR_not_coherent_set':div(ct[0],n_c[0],ct[1],n_c[1]),
    'wu_table_counts_RR_not_coherent_set':div(w['pan_events'][0],w['pan_raw_arm_sizes'][0],w['pan_events'][1],w['pan_raw_arm_sizes'][1])
  }
}
print(json.dumps(out,ensure_ascii=False,indent=2))
