import fs from 'node:fs';
function verify(e){
 const a=e.author,b=e.beijing,c=e.csco;
 const same=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
 const per=n=>Number((100*n/a.evaluable).toFixed(6));
 const denom=[a.enrolled-a.ineligible,a.arms.reduce((s,n)=>s+n,0),b.evaluable,c.evaluable];
 const stage_pct=[a.t3_t4_n,b.t3_t4_n].map(per);
 const controls=[per(a.n1_n),per(a.celiac_nodal_n)];
 const outcomes=['local_failure','os'].map(k=>({endpoint:k,csco_print_years:c[k].time_label_years,source_months:a[k].time_months,
  same_printed_values:same(c[k].values_percent_by_arm,a[k].values_percent_by_arm)&&same(b[k].values_percent_by_arm,a[k].values_percent_by_arm),same_beijing_months:same(b[k].time_months,a[k].time_months),
  second_time_matches:c[k].time_label_years[1]*12===a[k].time_months[1]}));
 if(!denom.every(n=>n===328)||!same(a.arms,b.arms)||!same(b.arms,c.arms)||
   !same(stage_pct.map(Math.round),[80,82])||!same(controls.map(Math.round),[66,19])||
   outcomes.some(o=>!o.same_printed_values||!o.same_beijing_months||!o.second_time_matches||o.csco_print_years[0]*12===o.source_months[0])||
   !same(a.grade5,b.grade5)||c.last_printed_percentages[0]!==a.grade5.counts[0]||
   c.last_printed_percentages[0]===a.grade5.percentages[0])throw Error('Unexpected printed fields');
 return {matching_evaluable_checks:denom,t3_t4_n_author_then_beijing:[a.t3_t4_n,b.t3_t4_n],t3_t4_calculated_percent_author_then_beijing:stage_pct,
    n1_celiac_percent_controls:controls,aligned_time_label_checks:outcomes,author_grade5:a.grade5,csco_last_level_print_percent:c.last_printed_percentages};
}
const d=JSON.parse(fs.readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
console.log(JSON.stringify(verify(d),null,2));
