import { readFileSync } from 'node:fs';
const v=JSON.parse(readFileSync(new URL('./source-values.json', import.meta.url), 'utf8'));
const a=v.author, c=v.csco, f=v.fda2005, l=v.ruhstaller, n=v.pk2018;
const sum=x=>x.reduce((s,t)=>s+t,0);
const fmt=(x,d=6)=>Number(x.toFixed(d));
function require(ok, key){if(!ok)throw new Error(key);}
const randomized=sum(a.assignment_options), itt=randomized-a.withdrawals_before_core;
const sumCore=sum(a.core_arm_by_initial_assignment), sumC=sum(c.four_labels_n);
require(randomized===a.randomized&&itt===a.itt&&sumCore===itt,'Early population roles');
require(sumC===itt&&sumC===c.count_all_analysis,'CSCO counts');
require(c.four_labels_n[0]+c.four_labels_n[1]===a.update2009_single_agent_n,'Updated monotherapy count');
require(v.jebm.randomized_print!==randomized&&v.jebm.randomized_print!==itt,'Early count difference');
require(v.jebm.five_year_dfs_pct.join(',')===a.core_five_year_dfs_pct.join(',')&&v.jebm.dfs_p===a.core_dfs_p&&c.five_year_dfs_pct.join(',')===a.core_five_year_dfs_pct.join(',')&&c.dfs_p===a.core_dfs_p,'Published five-year DFS fingerprint');
const [d1,d2]=f.deaths.map((d,i)=>d/a.core_arm_by_initial_assignment[i]);
const earlyComplement=[a.core_dfs_hr,a.core_distant_hr,f.os_hr].map(x=>fmt(100*(1-x)));
require(earlyComplement.join(',')===[c.printed_recurrence_reduction_pct,c.printed_distant_reduction_pct,c.printed_mortality_reduction_pct].join(','),'HR complements');
require(f.os_ci[0]<1&&1<f.os_ci[1]&&f.os_p>.05,'OS uncertainty in historical FDA record');
require(f.itt_age_ranges.every(x=>x[0]>=18),'Core adult age');
require(l.itt===n.reported_8010&&l.itt>l.trial_closed_alive_no_withdrawal&&l.trial_closed_alive_no_withdrawal>l.participating_centre_alive_no_withdrawal&&l.participating_centre_alive_no_withdrawal>l.at_least_one_report,'Late nested roles');
require(n.reported_alive===l.participating_centre_alive_no_withdrawal&&n.reported_long_term_contacts===l.at_least_one_report,'Chinese late fingerprint');
const lrate=100*l.at_least_one_report/l.participating_centre_alive_no_withdrawal;
require(Math.round(lrate)===l.report_rate_reported_whole_percent,'Late coverage rounding');
require(n.contra_hr.join(',')===l.contra_hr.join(',')&&n.long_term_median_years===l.long_term_median_years&&n.dfs_hr===l.reported_dfs_hr,'Chinese long-term positive controls');
require(l.dfs_ci[0]<1&&1<l.dfs_ci[1]&&l.dfs_p>.05,'Late DFS uncertainty');
const report={
 status:'PASS',
 randomization:{
  randomized_options_total:randomized, 
  core_itt:itt,
  core_initial_assignment_total:sumCore,
  published_8023_minus_randomized:v.jebm.randomized_print-randomized,
  published_8023_minus_itt:v.jebm.randomized_print-itt,
  csco_four_labels_sum:sumC,
  author_2009_monotherapy_n:a.update2009_single_agent_n,
  author_2009_sequence_n:a.update2009_sequence_n,
  five_year_dfs_point_difference:fmt(a.core_five_year_dfs_pct[0]-a.core_five_year_dfs_pct[1])
 },
 early_outcomes:{
  hr_complements_pct:earlyComplement,
  fda_os:f.os_hr,
  fda_os_ci:f.os_ci,
  fda_os_p:f.os_p,
  crude_death_percentages:[fmt(100*d1),fmt(100*d2)],
  crude_death_point_difference_control_minus_experiment:fmt(100*(d2-d1)),
  crude_death_relative_reduction_pct:fmt(100*(1-d1/d2))
 },
 late_followup:{
  alive_and_not_withdrawn_at_close:l.trial_closed_alive_no_withdrawal,
  participating_centre_subset:l.participating_centre_alive_no_withdrawal,
  subset_difference:l.trial_closed_alive_no_withdrawal-l.participating_centre_alive_no_withdrawal,
  at_least_one_report:l.at_least_one_report,
  report_percent_in_participating_centre_subset:fmt(lrate),
  dfs_ci:l.dfs_ci,
  dfs_p:l.dfs_p
 }
};
console.log(JSON.stringify(report,null,2));
