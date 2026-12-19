#!/usr/bin/env python3
"""Reproduce arithmetic on public report aggregates."""
import json
import math
from pathlib import Path
d=json.loads(Path(__file__).with_name('inputs.json').read_text())
lu=d['lu_2019']
c=d['xiao_2022']
n=lu['assigned']
x=lu['dropouts']
assert sum(n)==201 and sum(x)==28
comp=[a-b for a,b in zip(n,x)]
selected=[lu['arm_order'].index(k) for k in c['table1_lu_reported_comparison']]
assert selected==[0,1]
assert [list(reversed(lu['table_1_female_male'][i])) for i in selected]==c['table1_lu_reported_male_female']
assert sum(x)==c['table1_lu_reported_dropout'] and sum(x[i] for i in selected)!=sum(x)
sums=[sum(e) for e in lu['table_1_female_male']]
z={
    'trial_flow':dict(
        arm_order=lu['arm_order'], random_assigned=n, total_randomized=sum(n), dropouts=x,
        dropout_rate_pct=round(100*sum(x)/sum(n),8),
        arithmetic_remaining_by_arm=comp,
        table1_reported_sex_row_totals=sums,
        assigned_minus_sex_row_n=[a-b for a,b in zip(n,sums)],
        sex_row_minus_arithmetic_remaining_n=[a-b for a,b in zip(sums,comp)]),
    'xiao_2022_lu_comparison':dict(
        selected_arms=c['table1_lu_reported_comparison'], original_assigned_for_comparison=[n[i] for i in selected],
        actual_dropouts_in_selected_arms=sum(x[i] for i in selected),
        table1_dropouts_printed=c['table1_lu_reported_dropout'],
        difference_count= sum(x[i] for i in range(3) if i not in selected),
        original_selected_arms_smaller_denominator_pct=round(100*sum(x[i] for i in selected)/sum(n[i] for i in selected),8)),
    'xiao_2022_MCI':dict(
        primary_all_group_published=c['MCI_all_table2'], abstract_published=c['MCI_abstract'],
        sensitivity_as_labeled=c['MCI_sensitivity_table2'],
        abstract_p_matches_sensitivity_p= c['MCI_abstract']['p']==c['MCI_sensitivity_table2']['p'],
        retained_data_groups= c['MCI_all_table2']['data_groups']-len(c['MCI_sensitivity_table2']['removed'])),
}
assert c['MCI_abstract']['p']==c['MCI_sensitivity_table2']['p']!=c['MCI_all_table2']['p']
planned=d['lu_2015_trial_protocol']
need=planned['target_evaluable_per_arm']
a=planned['planned_to_recruit_per_arm']
p=planned['planned_dropout_fraction']
z['sample_size_arithmetic']={'required_randomized_per_arm_if_dropout_fraction_apply_to_enrollment':math.ceil(need/(1-p)),
  'expected_retained_per_arm_under_published_plan': a*(1-p),
  'planned_enrollment_for_three_arms':3*a,
  'corrected_arithmetic_enrollment_for_three_arms':3*math.ceil(need/(1-p)),
  'fraction_enrollment_can_lose_and_still_retain_51':1-need/a}
z['reported_skin_lesions_comparison']={'in_active_exposure_only_pct': round(100*(2+1)/(n[0]+n[2]),8),
  'in_full_randomized_trial_pct':round(100*sum(lu['skin_lesions'])/sum(n),8)}
assert round(z['reported_skin_lesions_comparison']['in_active_exposure_only_pct'],1)==lu['abstract_skin_lesions_pct']
z['descriptive_post_means_only_not_randomized_model']={}
for label,key in [('ADAS_Cog','primary_ADAS_Cog_means'),('reaction_time_ms','primary_reaction_time_means')]:
    rows=lu[key]
    z['descriptive_post_means_only_not_randomized_model'][label] = {
       str(w):[round(r[0]-r[j],2) for j in (1,2)] for w,r in zip(lu['week_order'],rows)}
dr=lu['discussion_delayed_recall_reported_improvements']
z['delayed_recall_raw_discussion_differences_vs_each_control']=[round(dr[0]-x,8) for x in dr[1:]]
z['example_multiplicity_if_only_three_nominated_secondary_results_form_same_family']={
    k:round(3*v[0],9) for k,v in lu['abstract_and_secondary_results'].items()}
z['consensus_2025_bilingual_HTML_number_differences']={
    author:{'PDF':i,'HEP_HTML':j,'difference':j-i,'literal_HTML_wrong_ref':wrong}
    for author,i,j,wrong,_ in d['consensus_2025_numbering']['records']}
g=d['gomes_2019']
ex=g['rows_literal']['executive']
tot=g['rows_literal']['total']
assert [r[0::2] for r in ex]==[r[0::2] for r in tot]
# Retain the printed strings. This additional test compares digit fingerprints
# and deliberately ignores printed separators rather than reinterpreting values.
assert [[q.translate(str.maketrans('','','.,')) for q in r] for r in ex]==[[q.translate(str.maketrans('','','.,')) for q in r] for r in tot]
pct=g['table2_p_time_group_interaction']
assert all(a!=b for a,b in zip(pct['executive'],pct['total']))
f=sum(g['table1_women_sham_active'])
a=sum(g['table1_n_sham_active'])
assert a==sum(g['paper_participants_paragraph_58_completers_male_female'])
z['gomes_2019_duplicate_CAMCOG_rows']={
   'literal_rows':g['rows_literal'],
   'precisely_equal_mean_fields':4,
   'SE_fields_with_same_digit_sequence_disregarding_separators':4,
   'same_difference_of_pre_post_changes_as_printed':round(
       (float(ex[1][-2])-float(ex[1][0]))-(float(ex[0][-2])-float(ex[0][0])),9),
   'GEE_tests_as_printed':pct,
   'males_females_from_table1':[a-f,f],
   'males_females_from_methods':g['paper_participants_paragraph_58_completers_male_female'],
}
print(json.dumps(z,indent=2,ensure_ascii=False))
