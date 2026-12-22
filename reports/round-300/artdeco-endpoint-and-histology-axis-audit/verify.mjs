import fs from 'node:fs';
function verify(e){
 const a=e.author,b=e.domestic,c=e.earlier;
 const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
 const numerical=a.outcome_rows.map((x,i)=>same(x.pct,b.outcome_rows[i].pct)&&x.p===b.outcome_rows[i].p&&x.time_years===b.outcome_rows[i].time_years);
 const groups=a.histology_rows.map((x,i)=>({histology:x.histology,official_group_columns:x.group_columns,domestic_printed_axes:b.grouping_clauses[i].printed_axes,pct:x.pct,retained_numbers:same(x.pct,b.grouping_clauses[i].pct)}));
 if(a.doi!==b.reference_doi||a.n!==b.n||a.followup_median_months!==b.followup_median_months||
   numerical.some(x=>!x)||a.outcome_rows[0].label!==b.outcome_rows[0].label||a.outcome_rows[1].label===b.outcome_rows[1].label||
   groups.some(g=>!g.retained_numbers||!same(g.official_group_columns,e.arm_order))||
   same(a.outcome_rows[0].pct,c.local_3yr_pct)||c.followup_median_months===a.followup_median_months)throw Error('Unexpected printed roles');
 return {official_reference_match:true,matched_n:a.n,matched_median_followup_months:a.followup_median_months,
  second_endpoint:{numbers:a.outcome_rows[1].pct,p:a.outcome_rows[1].p,domestic_label:b.outcome_rows[1].label,official_label:a.outcome_rows[1].label},
  grouping_rows:groups,early_version:{median_followup_months:c.followup_median_months,local_3yr_pct:c.local_3yr_pct}};
}
const d=JSON.parse(fs.readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
console.log(JSON.stringify(verify(d),null,2));
