#!/usr/bin/env python3
"""Recompute fixed count, rounding and Cox information constraints from primary sources."""
import argparse
from decimal import Decimal
from itertools import product
from math import ceil, erfc, exp, log, sqrt
import hashlib
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET

HERE=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('--raw-dir',type=Path,help='Optional original file hashes and primary HTML/XML anchors (requires lxml for HTML)')
args=p.parse_args()
d=json.loads((HERE/'source-values.json').read_text())
s=d['you2025']
k=d['miyauchi2023']

def get_stat(a,b,c,d):
    rs=[a+b,c+d];cs=[a+c,b+d];n=sum(rs);mat=[[a,b],[c,d]]
    expc={(i,j):rs[i]*cs[j]/n for i,j in product(range(2),repeat=2)}
    chi2=sum((mat[i][j]-e)**2/e for (i,j),e in expc.items())
    return chi2,erfc(sqrt(chi2/2))

def moment_pool(n1,n2,x,y,a,b):
    n=n1+n2
    m=(n1*x+n2*y)/n
    ss=(n1-1)*a*a+(n2-1)*b*b
    sd=sqrt((ss+n1*(x-m)**2+n2*(y-m)**2)/(n-1))
    pooled=(x-y)/sqrt(ss/(n-2)*(1/n1+1/n2))
    welch=(x-y)/sqrt(a*a/n1+b*b/n2)
    return [m,sd,pooled,welch]

means=[g[0] for g in s['age_table1_group_mean_sd']]
sds=[g[1] for g in s['age_table1_group_mean_sd']]
ng=(s['n']-s['events'],s['events'])
inp=means+sds
data_obs={}
for tag,ns in [('printed_group_sizes_for_age_rows',ng),('age_moments_assigned_to_opposite_size',ng[::-1])]:
    base=moment_pool(*ns,*inp)
    extrema=[moment_pool(*ns,*z) for z in product(*[(v-.005,v+.005) for v in inp])]
    data_obs[tag]={'n_for_the_printed_age_columns':ns,'point_mean_sd_pooled_t_welch_t':base,
        'rounding_extrema_mean_sd_pooled_t_welch_t':[[min(v),max(v)] for v in zip(*extrema)]}
age_res=data_obs['printed_group_sizes_for_age_rows']['rounding_extrema_mean_sd_pooled_t_welch_t']
assert age_res[0][0] > s['age_summary_text_mean_sd'][0]+.005
assert age_res[1][0] > s['age_summary_text_mean_sd'][1]+.005
assert age_res[2][1] < s['age_table1_t']-.0005 and age_res[3][1] < s['age_table1_t']-.0005
demo=[56.572,45.099,14.95,12.08]
demo_result=moment_pool(*ng[::-1],*demo)
assert [round(x,2) for x in demo]==inp
assert [round(x,2) for x in demo_result[:2]]==s['age_summary_text_mean_sd']
assert round(demo_result[2],3)==s['age_table1_t']
data_obs['example_within_display_rounding_not_observed_data']={
   'age_means_then_sds':demo,'calculated_mean_sd_pooled_t_welch_t':demo_result}

n=s['n'];e=s['events'];m=(n+1)//2
assert n%2==1 and s['median_age']>s['age_cut']
young,old=[sum(x) for x in s['table1_age_groups']]
assert (s['age_below_or_at_cut_text'],s['age_above_cut_text'])==(old,young)
assert young>=m and s['age_below_or_at_cut_text']<m
assert young+old==n
v=s['table2_age']
se_max=Decimal(str(v['se']))+Decimal('0.0005')
beta_max=v['beta']+.0005
# Breslow or Efron, ordinary unweighted Cox: the log-likelihood Hessian adds at most 1/4 per event
# for a unit-gap binary column. Schur complementation for other covariates can only reduce information.
binary_se_min=2/sqrt(e)
assert binary_se_min>float(se_max)
binary_se_min_if_all_people_events=2/sqrt(n)
dmin=ceil(Decimal(4)/(se_max*se_max))
adj_zmax=beta_max/binary_se_min
pmin=erfc(adj_zmax/sqrt(2))
assert s['table2_microcalcification']['se']>binary_se_min
group1_n=n-e;group2_n=e
r=s['table1_tgab_negative_by_group_printed'];q=s['table1_tgab_positive_by_group_printed']
study_complete=group2_n-q[1]
z0,p0=get_stat(r[0],q[0],r[1],q[1])
z1,p1=get_stat(r[0],q[0],study_complete,q[1])
assert f'{z1:.3f}'==f"{s['table1_tgab_chi2_printed']:.3f}"
assert f'{p1:.3f}'==f"{s['table1_tgab_p_printed']:.3f}"
assert f'{100*study_complete/group2_n:.2f}'==f"{s['table1_tgab_percent_negative_progression_printed']:.2f}"
assert (group1_n,group2_n)==(r[0]+q[0],study_complete+q[1])

ncs=k['table3_n']
allops=[sum(i*c for i,c in enumerate(arr,1)) for arr in k['table3_1_2_3_surgeries_patients']]
anyops=[sum(arr) for arr in k['table3_1_2_3_surgeries_patients']]
assert allops==k['table3_operation_totals']
assert allops[1]-k['prose_operation_totals'][1]==2
surgeries_per_patient=[x/y for x,y in zip(allops,ncs)]
text_surgeries_per_patient=[x/y for x,y in zip(k['prose_operation_totals'],ncs)]
assert [float(f'{x:.3f}') for x in surgeries_per_patient]==k['table3_displayed_surgeries_per_patient']
assert f'{text_surgeries_per_patient[1]:.3f}'=='1.011'
as_pct=100*anyops[0]/ncs[0]
assert f'{as_pct:.1f}'=='12.2'
assert f'{100*surgeries_per_patient[0]:.1f}'=='12.3'

if args.raw_dir:
    records=json.loads((HERE/'sources.json').read_text())['frozen_downloads']
    for f,x in records.items():
        b=(args.raw_dir/f).read_bytes()
        assert len(b)==x['bytes'] and hashlib.sha256(b).hexdigest()==x['sha256'],f
    from lxml import html
    h=html.parse(str(args.raw_dir/'domestic2025-html.html'))
    tabletexts=[' '.join(''.join(t.itertext()).split()) for t in h.xpath('//table') if '变量' in ''.join(t.itertext())]
    for anchor in ('30(48.39) 17(73.91)','32(51.61) 6(26.09)','9(82.61)','0.051 0.017 8.973','1.212 0.455 7.109'):
        assert any(anchor in txt for txt in tabletexts),anchor
    xml=ET.parse(args.raw_dir/'PMC10354707.1.xml')
    orig=' '.join(''.join(xml.find('body').itertext()).split())
    for anchor in ('2450 (1.012 per patient)','p = 0.009: at 10 years, 0.4% vs. 1.1%','0.42 [confidence interval 0.20–0.87]'):
        assert anchor in orig,anchor
    tb=xml.find('.//table-wrap[@id="tb3"]')
    s0=''.join(tb.itertext())
    for anchor in ('2398','2452','397'):
        assert anchor in s0,anchor

out={
'you2025_age_pooled_moment_check':data_obs,
'you2025_age_partition': {
 'median_rank':m,'median_age':s['median_age'],'maximum_people_age_at_or_below_45_given_median':m-1,
 'text_counts_age_at_or_below_45_then_above':[s['age_below_or_at_cut_text'],s['age_above_cut_text']],
 'table1_counts_age_at_or_below_45_then_above':[young,old],
 'progression_fractions_if_table1_printed_labels_used':[s['table1_age_groups'][0][1]/young,s['table1_age_groups'][1][1]/old],
 'progression_fractions_if_only_group_names_swapped':[s['table1_age_groups'][1][1]/old,s['table1_age_groups'][0][1]/young],
},
'binary_cox_information_bound': {
 'observed_first_events':e,'people':n,'max_unadjusted_observed_information_with_events':e/4,
 'min_binary_se_given_events':binary_se_min,
 'min_binary_se_if_everybody_had_event':binary_se_min_if_all_people_events,
 'printed_age_se_vs_upper_rounding_edge':[v['se'],float(se_max)],
 'smallest_event_count_compatible_using_most_lenient_rounding':dmin,
 'max_age_wald_Z_if_printed_beta_and_0_1_cox':adj_zmax,'min_p_for_printed_beta_if_0_1_cox':pmin,
 'exp_printed_beta':exp(v['beta']),'microcalcification_se_control':s['table2_microcalcification']['se']
},
'tgab_table1_fingerprint': {
 'negative_in_progression_printed':r[1],
 'negative_in_progression_from_complement':study_complete,
 'pearson_chi2_p_if_printed_cells':[z0,p0],
 'pearson_chi2_p_if_progression_group_completes':[z1,p1]
},
'miyauchi2023_surgery_count_and_endpoint': {
 'operation_totals_from_each_patient_count_group':allops,
 'operation_totals_printed_in_prose':k['prose_operation_totals'],
 'surgeries_per_patient_using_table':surgeries_per_patient,
 'surgeries_per_patient_using_prose':text_surgeries_per_patient,
 'patients_undergoing_at_least_one':anyops,
 'AS_people_at_least_one_pct':as_pct,'AS_operations_per_100_people':100*surgeries_per_patient[0],
 'figure5_logrank_p':k['fig5_logrank_p'],'figure5_HR_and_CI':[k['fig5_hazard_ratio'],*k['fig5_hazard_ratio_CI']],
 'absolute_10y_pct_point_gap':round(k['fig5_AS_then_IS_10y_pct'][0]-k['fig5_AS_then_IS_10y_pct'][1],3)
},
'recommendation_14_explanatory_boolean': [
 {'progression_or_biopsy_criterion':a,'patient_preference_or_followup_criterion':b,
  'separate_triggers_reading':a or b,'literal_AND_reading_of_CJS':a and b}
 for a,b in product([False,True],repeat=2)]
}
print(json.dumps(out,ensure_ascii=False,indent=2))
