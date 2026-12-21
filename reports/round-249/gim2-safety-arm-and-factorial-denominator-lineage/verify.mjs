import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const sum=a=>a.reduce((x,y)=>x+y,0);
export function compute(v) {
  const e=v.original2015,t=v.original2022,q=v.domestic_institution_2023,m=v.china_team_meta2018;
  const total=sum(t.randomized_n_by_arm),dense=t.randomized_n_by_arm[2]+t.randomized_n_by_arm[3],
    rawStandard=t.randomized_n_by_arm[0]+t.randomized_n_by_arm[1],
    regimen=[t.randomized_n_by_arm[0]+t.randomized_n_by_arm[2],t.randomized_n_by_arm[1]+t.randomized_n_by_arm[3]],
    interval=[dense,rawStandard-t.n_standard_only],
    aggregate=sum(Object.values(m.table1_five_trial_enrollment));
  assert.deepEqual(regimen,t.regimen_itt_n);
  assert.deepEqual(interval,t.interval_itt_n);
  assert.equal(aggregate,m.abstract_total);
  const indices=t.published_arm_order.map((x,i)=>x===q.published_sae_arm_order[i]?null:i).filter(x=>x!==null);
  assert.deepEqual(indices,[1]);
  const round=t.treatment_related_sae_n.map((x,i)=>Math.round(100*x/t.treated_safety_n[i]));
  assert.deepEqual(round,t.treatment_related_sae_printed_pct);
  return {
    original_itt:{all_randomized:total,regimen_n:regimen,regimen_total:sum(regimen),raw_standard_arms:rawStandard,standard_only_removed_from_interval:t.n_standard_only,interval_n:interval,interval_total:sum(interval),first_and_final_report_standard_only_agree:e.n_standard_only===t.n_standard_only},
    domestic_2023:{one_based_mismatched_arm_rows:indices.map(i=>i+1),labeled_q3ec_occurrences:q.published_sae_arm_order.filter(x=>x==="q3EC-P").length,second_arm_chinese_and_original:[q.published_sae_arm_order[1],t.published_arm_order[1]],same_event_count_vector:same(q.treatment_related_sae_n,t.treatment_related_sae_n),same_printed_percent_vector:same(q.treatment_related_sae_printed_pct,t.treatment_related_sae_printed_pct),original_four_sae_pct_recomputed:round,rounded_second_event_using_either_standard_denom:[0,1].map(i=>Math.round(100*t.treatment_related_sae_n[1]/t.treated_safety_n[i])),itt_and_mature_dfs_statistics_match:same(t.randomized_n_by_arm,q.randomized_n_by_arm)&&same(regimen,q.regimen_itt_n)&&same(interval,q.interval_itt_n)&&same(t.interval_dfs_hr_ci,q.interval_dfs_hr_ci)&&t.interval_dfs_p===q.interval_dfs_p},
    china_team_2018:{sum_of_five_trial_level_reported_enrollments:aggregate,gim2_trial_level_n:m.table1_five_trial_enrollment.GIM2,gim2_interval_itt_n:sum(interval),gim2_n_difference:m.table1_five_trial_enrollment.GIM2-sum(interval),arithmetic_total_holding_other_trial_entries_fixed:aggregate-m.table1_five_trial_enrollment.GIM2+sum(interval),arithmetic_total_is_not_meta_analysis_population_or_weight_reestimate:true,first_report_interval_effects_match:same(e.reported_interval_dfs_hr_ci,m.gim2_interval_dfs_hr_ci)&&same(e.reported_interval_os_hr_ci,m.gim2_interval_os_hr_ci)}
  };
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url){
  const v=JSON.parse(readFileSync(new URL('./source-values.json',import.meta.url),'utf8'));
  const expect=JSON.parse(readFileSync(new URL('./results.json',import.meta.url),'utf8'));
  const got=compute(v);
  assert.deepEqual(got,expect);
  process.stdout.write(JSON.stringify(got,null,2)+'\n');
}
