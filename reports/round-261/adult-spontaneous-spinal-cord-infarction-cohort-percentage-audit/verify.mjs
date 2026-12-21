const percent=(k,n,d=8)=>Number((100*k/n).toFixed(d));
const entries=[
 [2,74,5],[1,21,5],[3,7,43],[12,18,67],[13,13,100]
 ];
const follow=[63,13,20,34,3];
const math=(a)=>a.map(([k,n,printed])=>({k,n,printed,computed_percent:percent(k,n),integer_percent:percent(k,n,0)}));
const out={
 table1_time_to_nadir:{
  study_total:133,parent_groups:[74,21,7,18,13],
  parent_groups_sum:[74,21,7,18,13].reduce((a,b)=>a+b,0),
  stepwise:math(entries)
 },
 table1_examination:{
  sensory_bilateral_explicit:math([[104,126,78]])[0],
  sensory_bilateral_entire_cohort_comparator:math([[104,133,78]])[0],
  other_sections:math([[97,118,82],[49,126,39],[93,126,74]])
 },
 followup:{
  median_months:1,iqr_months:[1,19],groups:follow,n:follow.reduce((a,b)=>a+b,0),
  published_integers:[47,10,15,26,2],recomputed_integer_percent:follow.map(k=>percent(k,133,0))
 }
};
if(out.table1_time_to_nadir.parent_groups_sum!==133 || out.table1_time_to_nadir.stepwise[0].integer_percent!==3
 ||out.table1_time_to_nadir.stepwise.slice(1).some(x=>x.printed!==x.integer_percent)
 ||out.table1_examination.sensory_bilateral_explicit.integer_percent!==83
 ||out.table1_examination.sensory_bilateral_entire_cohort_comparator.integer_percent!==78
 ||out.table1_examination.other_sections.some(x=>x.printed!==x.integer_percent)
 ||out.followup.n!==133 ||out.followup.published_integers.join()!==out.followup.recomputed_integer_percent.join())
 throw new Error("paper publication check failed");
console.log(JSON.stringify(out,null,2));
